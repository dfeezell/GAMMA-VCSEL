"""Phase 2, Stage A: lateral aperture model (effective-index / effective-frequency method + step-index LP modes).

Self-contained and optional: nothing here changes the 1D analysis. It reads Structure.aperture and the
Layer.aperture entries, builds two 1D stacks (the CORE inside the aperture and the CLADDING outside it), solves
each with the existing 1D engine, and turns the difference of their resonances into a lateral (transverse)
waveguide whose modes are the LP modes of a step-index cylinder.

Structure.aperture = {"enabled": bool, "diameter_um": float,
                      "dispersion": "dispersive" (default) | "hadley",
                      "clad_well_alpha": float (cm^-1, absorption of the unpumped wells outside the aperture; 0)}
Layer.aperture     = {"kind": "oxide" | "air_gap" | "tj_etched" | "tj_regrown" | "dielectric" | "custom",
                      "core": "keep"|"remove"|"replace", "clad": "keep"|"remove"|"replace",
                      "core_material": {...}, "clad_material": {...},      # used where "replace"
                      "clad_thickness_nm": float | None,                   # e.g. oxide shrinkage; None = same
                      "taper": {"length_um": float, "profile": "linear" | "parabolic"}}   # optional, see taper_of
A material spec is {"material", "x", "y"} (database model) or {"index_mode": "fixed", "n_real", "n_imag"}.

Physics (references are cited in the Help tab and the manual):
* Effective index method for VCSELs: G. R. Hadley, Opt. Lett. 20, 1483 (1995). The field is separated as
  E = Phi(r, phi) psi(z; r); psi is the 1D standing wave of the local stack. Each region resonates at its own
  wavelength lambda_i (cold-cavity quasi-normal mode, existing solver).
* Effective frequency method: H. Wenzel and H.-J. Wuensche, IEEE J. Quantum Electron. 33, 1156 (1997). Linearizing
  k^2 eps(z, k) about each local resonance gives the lateral equation
      laplacian_t Phi + k0^2 nu(r) Phi = 0,   nu_i(lambda) = N_i (1 - lambda^2 / lambda_i^2),
  with N_i = <n n_g>_i the |psi|^2-weighted value of n n_g in region i (d(k^2 eps)/d(k^2) = n n_g). This is the
  fiber equation with n^2(r) - n_eff^2 -> nu(r). Dispersion option "hadley" uses N = <n^2> (no material dispersion),
  which reproduces Hadley's Delta n_eff / n_eff = Delta lambda / lambda.
  Reported: n_eff,core = sqrt(<n^2>_core) (field-weighted index of the core stack) and n_eff,clad from
  n_eff,core^2 - n_eff,clad^2 = nu_core(lambda_core) - nu_clad(lambda_core).
  Delta lambda = lambda_core - lambda_clad > 0 (core resonates at the LONGER wavelength) -> index guiding;
  < 0 -> anti-guiding (no bound modes; the leaky-mode / diffraction loss is Stage B).
* LP modes of a step-index cylinder in the weak-guidance limit: D. Gloge, Appl. Opt. 10, 2252 (1971);
  A. W. Snyder and J. D. Love, Optical Waveguide Theory (Chapman & Hall, 1983), ch. 14. With
  u = k0 a sqrt(nu_core), w = k0 a sqrt(-nu_clad):  u J_{l+1}(u) / J_l(u) = w K_{l+1}(w) / K_l(w).
  The mode wavelength lambda_lm is solved exactly from that relation with nu_i(lambda) above (it lies between
  lambda_clad and lambda_core). Lateral confinement Gamma_lat = power inside r < a (closed-form integrals).
* Per-mode threshold (first-order perturbation of the effective frequency): the mode decays at the
  N|Phi|^2-weighted mean of the local decay rates, so it lases when
      Gamma_w Im w_core(g) + (1 - Gamma_w) Im w_clad = 0,   Gamma_w = N_c P_c / (N_c P_c + N_cl P_cl),
  with gain only in the core wells and the cladding wells unpumped (transparent unless clad_well_alpha is set).
  Not included yet (Stage B): diffraction / scattering loss at the aperture edge, which raises every threshold.
"""
from __future__ import annotations

import copy

import numpy as np

from . import laser, tmm
from .bessel import jn, kn_scaled
from .structure import Layer, Group, Structure

KINDS = {
    #             core      clad       default replacement in the cladding
    "oxide":      ("keep", "replace", {"material": "AlOx"}),
    "air_gap":    ("keep", "replace", {"material": "Air"}),
    "tj_etched":  ("keep", "remove", None),
    "tj_regrown": ("keep", "replace", {"material": "InP"}),
    "dielectric": ("remove", "keep", None),
    "custom":     ("keep", "keep", None),
}
KIND_LABELS = {
    "oxide": "Oxide aperture (cladding: oxidized to AlOx)",
    "air_gap": "Air-gap aperture (cladding: etched away, air)",
    "tj_etched": "Buried tunnel junction, regrowth follows the etch step (cladding: layer absent)",
    "tj_regrown": "Buried tunnel junction, planarized regrowth (cladding: regrowth material)",
    "dielectric": "Dielectric aperture (layer only outside the opening; layers above follow it)",
    "custom": "Custom (choose core and cladding separately)",
}


def layer_rule(L: Layer):
    """The resolved rule of an aperture layer: (core, clad, core_material, clad_material, clad_thickness_nm)."""
    a = L.aperture or {}
    kind = a.get("kind", "custom")
    core0, clad0, rep = KINDS.get(kind, KINDS["custom"])
    core = a.get("core") or core0
    clad = a.get("clad") or clad0
    cm = a.get("core_material")
    km = a.get("clad_material") or (rep if clad == "replace" else None)
    if core == "replace" and not cm:
        raise ValueError(f"Aperture layer '{L.name}': choose the material that replaces it inside the aperture.")
    if clad == "replace" and not km:
        raise ValueError(f"Aperture layer '{L.name}': choose the material that replaces it outside the aperture.")
    tcl = a.get("clad_thickness_nm")
    return core, clad, cm, km, (None if tcl in (None, "") else float(tcl))


def _replaced(L: Layer, spec: dict, thickness_nm: float) -> Layer:
    R = copy.deepcopy(L)
    R.aperture = None
    R.grade = None
    R.thickness, R.thickness_unit = float(thickness_nm), "nm"
    if spec.get("index_mode") == "fixed":
        R.index_mode = "fixed"
        R.n_real = float(spec.get("n_real", 1.0))
        R.n_imag = float(spec.get("n_imag", 0.0))
    else:
        R.index_mode = "model"
        R.material = spec.get("material", "Air")
        R.x = float(spec.get("x", 0.0) or 0.0)
        R.y = float(spec.get("y", 0.0) or 0.0)
        R.n_imag = 0.0
        R.real_index_only = bool(spec.get("real_index_only", False))
    R.absorption = float(spec.get("absorption", 0.0) or 0.0)
    R.absorption_mode = "manual"
    R.doping = 0.0
    R.marked = False
    if R.layer_type == "active":
        R.layer_type = "other"
    R.name = f"{L.name} -> {spec.get('material', 'fixed n')}"
    return R


def region_structure(s: Structure, region: str) -> Structure:
    """The 1D stack seen inside ("core") or outside ("clad") the aperture."""
    if region not in ("core", "clad"):
        raise ValueError(region)
    out = s.copy()
    lam = s.design_wavelength

    def walk(items):
        new = []
        for it in items:
            if isinstance(it, Group):
                it.children = walk(it.children)
                new.append(it)
                continue
            if not it.aperture:
                new.append(it)
                continue
            core, clad, cm, km, tcl = layer_rule(it)
            act = core if region == "core" else clad
            if act == "remove":
                continue
            if act == "keep":
                if region == "clad" and tcl is not None:
                    K = copy.deepcopy(it)
                    K.aperture, K.grade = None, None
                    K.thickness, K.thickness_unit = tcl, "nm"
                    new.append(K)
                else:
                    it.aperture = None
                    new.append(it)
                continue
            t = it.physical_thickness(lam)          # keep the physical thickness, whatever the unit was
            if region == "clad" and tcl is not None:
                t = tcl
            new.append(_replaced(it, cm if region == "core" else km, t))
        return new

    out.stack = walk(out.stack)
    return out


def aperture_layers(s: Structure):
    """[(path, Layer)] of every stack item that carries an aperture rule."""
    res = []

    def walk(items, prefix):
        for it in items:
            if isinstance(it, Group):
                walk(it.children, f"{prefix}{it.name}/" + ("" if it.repeats == 1 else f"(x{it.repeats})/"))
            elif it.aperture:
                res.append((prefix + it.name, it))
    walk(s.stack, "")
    return res


# ---------------------------------------------------------------------------------------- tapered apertures
TAPER_PROFILES = ("linear", "parabolic")
TAPER_SAMPLES = 12            # local 1D solves across the taper (nu is piecewise constant over these sub-rings)


def taper_of(L: Layer):
    """(length_um, profile) of an aperture layer's taper, or None (abrupt). A taper needs the layer to be as
    entered inside the aperture; it then changes gradually into its outside form between r = D/2 (the tip) and
    r = D/2 + length."""
    t = (L.aperture or {}).get("taper") or {}
    try:
        Lt = float(t.get("length_um") or 0.0)
    except (TypeError, ValueError):
        Lt = 0.0
    if Lt <= 0:
        return None
    core = layer_rule(L)[0]
    if core != "keep":
        return None
    prof = t.get("profile", "linear")
    return Lt, (prof if prof in TAPER_PROFILES else "linear")


def taper_fraction(prof, s):
    """Converted fraction of the layer at normalized distance s = (r - D/2) / length from the tip (0 at the tip,
    1 at the full outside form). linear: a wedge; parabolic: a rounded tip whose distance from the tip grows as
    the square of the converted thickness (thickness ~ sqrt(distance))."""
    s = min(max(float(s), 0.0), 1.0)
    return s if prof == "linear" else float(np.sqrt(s))


def local_structure(s: Structure, g_of) -> Structure:
    """The 1D stack at a radius where aperture layer L is converted by the fraction g_of(L) in [0, 1]
    (0 = as inside, 1 = as outside). A partly converted layer is: the outside form (g * outside thickness) centered
    in the layer, with (1 - g) of the layer as entered split above and below it; for "remove" the layer is just
    thinner, (1 - g) of it; for "keep" with another outside thickness the thickness goes linearly between the two."""
    out = s.copy()
    lam = s.design_wavelength

    def plain(L, t):
        K = copy.deepcopy(L)
        K.aperture, K.grade = None, None
        K.thickness, K.thickness_unit = float(t), "nm"
        return K

    def walk(items):
        new = []
        for it in items:
            if isinstance(it, Group):
                it.children = walk(it.children)
                new.append(it)
                continue
            if not it.aperture:
                new.append(it)
                continue
            core, clad, cm, km, tcl = layer_rule(it)
            g = float(g_of(it))
            t = it.physical_thickness(lam)
            if core != "keep" or g >= 1.0:          # no taper on this layer here: the abrupt outside form
                g = 1.0 if g > 0 else 0.0
            if g <= 0.0:
                if core == "keep":
                    it.aperture = None
                    new.append(it)
                elif core == "replace":
                    new.append(_replaced(it, cm, t))
                continue
            if g >= 1.0:
                if clad == "remove":
                    continue
                tt = tcl if tcl is not None else t
                new.append(plain(it, tt) if clad == "keep" else _replaced(it, km, tt))
                continue
            if clad == "remove":
                new.append(plain(it, (1 - g) * t))
            elif clad == "keep":
                new.append(plain(it, t + g * ((tcl if tcl is not None else t) - t)))
            else:
                tt = tcl if tcl is not None else t
                half = 0.5 * (1 - g) * t
                new.extend([plain(it, half), _replaced(it, km, g * tt), plain(it, half)])
        return new

    out.stack = walk(out.stack)
    return out


def _taper_rings(s: Structure, a_um, Lt_um, alpha_w, lc, lcl, disp):
    """Local 1D solves across the taper: TAPER_SAMPLES rings between r = a and a + Lt, each solved at its
    midpoint radius. Returns [{r0_nm, r1_nm, lam, N, wim, tau_ps}]. The local stacks depend only on the distance
    from the tip, not on the diameter, so the solves are cached (the mode-versus-diameter call reuses them)."""
    import json as _json
    d = s.to_dict()
    d.pop("aperture", None)
    key = (_json.dumps(d, sort_keys=True, default=str), round(Lt_um, 12), alpha_w, disp, round(lc, 9))
    hit = _RING_CACHE.get(key)
    if hit is not None:
        return [dict(g, r0_nm=g["r0_nm"] - g["a_nm"] + a_um * 1e3, r1_nm=g["r1_nm"] - g["a_nm"] + a_um * 1e3,
                     a_nm=a_um * 1e3) for g in hit]
    out = []
    for k in range(TAPER_SAMPLES):
        r0 = a_um + Lt_um * k / TAPER_SAMPLES
        r1 = a_um + Lt_um * (k + 1) / TAPER_SAMPLES
        rm = 0.5 * (r0 + r1)

        def g_of(L, rm=rm):
            t = taper_of(L)
            return taper_fraction(t[1], (rm - a_um) / t[0]) if t else 1.0
        sk = local_structure(s, g_of)
        if alpha_w:
            for f in sk.flatten():
                if f.layer.is_active:
                    f.layer.absorption = float(f.layer.absorption or 0.0) + alpha_w
        mk = laser.Model(sk)
        guess = out[-1]["lamc"] if out else complex(lc)
        lk = _qnm(mk, guess)
        if not np.isfinite(lk.real):
            raise ValueError(f"Could not find the resonance of the local stack in the taper at r = {rm:.3g} µm.")
        wk = _weights(mk, lk.real)
        out.append({"r0_nm": r0 * 1e3, "r1_nm": r1 * 1e3, "a_nm": a_um * 1e3, "lam": float(lk.real), "lamc": lk,
                    "N": wk["nng"] if disp != "hadley" else wk["n2"], "wim": -float(np.imag(1 / lk)),
                    "tau_ps": _tau_ps(lk)})
    for g in out:
        g.pop("lamc")
    if len(_RING_CACHE) > 8:
        _RING_CACHE.clear()
    _RING_CACHE[key] = [dict(g) for g in out]
    return out


_RING_CACHE: dict = {}


def _graded_operator(a_nm, rings, lc, lcl, Nc, Ncl, l, h, M):
    """Finite-difference form of the lateral effective-frequency equation for azimuthal order l,
        (1/r)(r Phi')' - l^2 Phi / r^2 + k0^2 nu(r, lambda) Phi = 0,   nu = N(r) (1 - lambda^2 / lambda(r)^2),
    which is LINEAR in mu = (2 pi / lambda)^2:  -(1/r)(r Phi')' + l^2 Phi / r^2 + (2 pi)^2 N / lambda(r)^2 Phi
    = mu N Phi. Cell-centered grid r_j = (j + 1/2) h (regular at r = 0 for every l), Phi = 0 at r = M h.
    rings: [(r_out_nm, N, lambda_nm)] of the taper sub-rings beyond a. Returns the symmetric tridiagonal
    (diag, off) of B^-1/2 A B^-1/2 and B^-1/2 (to recover Phi)."""
    r = (np.arange(M) + 0.5) * h
    rm = r - 0.5 * h                         # r_{j-1/2}; 0 at j = 0
    rp = r + 0.5 * h                         # r_{j+1/2}
    # finite volumes: N and N / lambda^2 averaged over each cell (area-weighted), so a region boundary that
    # falls inside a cell is still placed exactly (second-order accurate across the steps of nu)
    regions = [(0.0, a_nm, Nc, lc)]
    r_in = a_nm
    for (r_out, Nk, lk) in rings:
        regions.append((r_in, r_out, Nk, lk))
        r_in = r_out
    regions.append((r_in, np.inf, Ncl, lcl))
    area = rp ** 2 - rm ** 2
    N = np.zeros(M)
    P = np.zeros(M)                          # N / lambda^2
    for (r0, r1, Nk, lk) in regions:
        lo, hi = np.maximum(rm, r0), np.minimum(rp, r1)
        f = np.where(hi > lo, (hi ** 2 - lo ** 2), 0.0) / area
        N += f * Nk
        P += f * Nk / lk ** 2
    inside = np.clip((np.minimum(rp, a_nm) ** 2 - np.minimum(rm, a_nm) ** 2) / area, 0.0, 1.0)   # area fraction r < a
    A_d = (rp + rm) / h ** 2 + l * l / r + r * (2 * np.pi) ** 2 * P
    A_o = -rp[:-1] / h ** 2
    Bm = 1 / np.sqrt(r * N)
    return A_d * Bm ** 2, A_o * Bm[:-1] * Bm[1:], Bm, r, N, inside


def _graded_grid(a_nm, Lt_nm, lc, lcl, Nc, Ncl, cap=1600, coarse=1.0):
    """Uniform grid (h, M). The domain reaches 10 decay lengths beyond the taper for the most weakly bound mode of
    the abrupt step with the same core and cladding (w from the exact step solver), so even a mode near cutoff
    is not squeezed by the outer boundary; the cells resolve the fastest lateral oscillation in the core."""
    k0 = 2 * np.pi / lcl
    kmax = k0 * np.sqrt(max(Nc * (1 - lcl ** 2 / lc ** 2), 1e-30))      # largest lateral wavenumber in the core
    # LP01 is the least confined mode only when it is the only one; higher modes near their cutoff are the
    # least confined otherwise, so all bound step modes are looked at (only LP_0m for the coarse curve grids)
    step = _lp_modes_region(a_nm, lc, lcl, Nc, Ncl, 16, l_max=199 if coarse == 1.0 else 0)
    w_min = min([t[4] for t in step if t[4] > 0], default=0.0)
    gam = (2 * np.pi / lc) * np.sqrt(max(Ncl * (lc ** 2 / lcl ** 2 - 1), 1e-30))   # decay, well-bound mode
    dec = max(8.0 / gam, (10.0 * a_nm / w_min) if w_min > 0 else 0.0, 1500.0)
    R = a_nm + Lt_nm + min(dec, 40 * (a_nm + Lt_nm) + 20000.0)
    h = min(0.08 * coarse / kmax, a_nm / (40.0 / coarse))
    M = int(min(max(np.ceil(R / h), 240), cap))
    return R / M, M


def _graded_modes(a_nm, Lt_nm, rings, lc, lcl, Nc, Ncl, max_modes=12, vectors=True):
    """LP modes of the graded profile: [(l, m, lambda, r_nm, Phi, N, inside)] longest wavelength first."""
    # the mode-versus-diameter curves (vectors=False) use a grid 3x coarser: about 1 pm in lambda, far below
    # the line width of those plots, at a tenth of the cost
    h, M = _graded_grid(a_nm, Lt_nm, lc, lcl, Nc, Ncl, cap=1600 if vectors else 520, coarse=1.0 if vectors else 3.0)
    mu_lo, mu_hi = (2 * np.pi / lc) ** 2, (2 * np.pi / lcl) ** 2
    found = []
    for l in range(0, 200):
        d, o, Bm, r, N, inside = _graded_operator(a_nm, rings, lc, lcl, Nc, Ncl, l, h, M)
        C = np.diag(d) + np.diag(o, 1) + np.diag(o, -1)
        if vectors:
            mu, Y = np.linalg.eigh(C)
        else:
            mu, Y = np.linalg.eigvalsh(C), None
        sel = np.where((mu < mu_hi) & (mu > mu_lo * (1 - 1e-12)))[0]
        if not len(sel):
            break
        if len(found) >= max_modes and 2 * np.pi / np.sqrt(mu[sel[0]]) < sorted((f[2] for f in found), reverse=True)[max_modes - 1]:
            break
        for m, i in enumerate(sel, 1):
            lam_m = 2 * np.pi / np.sqrt(mu[i])
            phi = (Bm * Y[:, i]) if vectors else None
            found.append((l, m, float(lam_m), r, phi, N, inside))
    found.sort(key=lambda t: -t[2])
    return found[:max_modes]


# ---------------------------------------------------------------------------------------- 1D region solves
def _weights(model: laser.Model, lam):
    """|E|^2-weighted <n^2>, <n n_g> and <n> over the stack layers at real wavelength lam (cold cavity).
    Active layers are taken as non-dispersive (n_g = n), as in the 1D analysis."""
    nn, A, B = laser.solve_field(model, lam, 0.0)
    L = len(model.d)
    I = np.array([float(tmm.layer_intensity_integral(A[j], B[j], nn[j], model.d[j - 1], lam))
                  for j in range(1, L + 1)])
    nl = nn[1:L + 1].real
    dl = 1e-3 * lam
    n_p = np.array([np.real(x[0]) for x in model.indices(lam + dl, 0.0)])[1:L + 1]
    n_m = np.array([np.real(x[0]) for x in model.indices(lam - dl, 0.0)])[1:L + 1]
    n_g = np.where(model.active, nl, nl - lam * (n_p - n_m) / (2 * dl))
    W = I / I.sum()
    act = model.active
    Wn2 = nl ** 2 * I
    gamma_z = float(Wn2[act].sum() / Wn2.sum()) if act.any() else 0.0
    return {"n2": float(np.sum(W * nl ** 2)), "nng": float(np.sum(W * nl * n_g)), "n": float(np.sum(W * nl)),
            "ng": float(np.sum(nl * n_g * I) / np.sum(nl * I)), "gamma_z": gamma_z}


def _qnm(model: laser.Model, lam_guess, gain=0.0):
    """Cold-cavity quasi-normal mode nearest lam_guess (complex wavelength, Im > 0 = decaying)."""
    lam0 = float(np.real(lam_guess))
    m = laser.cold_cavity_mode(model, lam0, gain=gain)
    if not (np.isfinite(m.real) and abs(m.real - lam0) < 0.05 * lam0 and m.imag > -1e-9):
        r = laser.find_resonance(model, center=lam0, span=0.08 * lam0, points=8001, gain=gain)
        m = laser.cold_cavity_mode(model, r, gain=gain)
    return laser._mode_at_gain(model, m, gain)


def _tau_ps(lamc):
    """Photon lifetime of a quasi-normal mode: |E|^2 decays as exp(-2 Im(w) t), w = 2 pi c / lambda."""
    w_im = -2 * np.pi * 2.99792458e5 * (-np.imag(1 / lamc))     # Im omega in 1/ps (c in nm/ps); <0 = decay
    return float(1 / (-2 * w_im)) if w_im < 0 else float("inf")


# ---------------------------------------------------------------------------------------- lateral LP modes
def _lp_F(l, u, w):
    """[u J_{l+1}(u) - w (K_{l+1}/K_l)(w) J_l(u)] / u^l: zero on an LP_lm mode. No poles, and dividing by u^l
    removes the trivial zero at u = 0 for l >= 1 (both terms vanish there like u^l)."""
    u = np.asarray(u, dtype=float)
    return (u * jn(l + 1, u) - w * (kn_scaled(l + 1, w) / kn_scaled(l, w)) * jn(l, u)) / u ** l


def _uw(lam, a_nm, lc, lcl, Nc, Ncl):
    k0 = 2 * np.pi / lam
    nuc = Nc * (1 - lam ** 2 / lc ** 2)
    nucl = Ncl * (1 - lam ** 2 / lcl ** 2)
    return k0 * a_nm * np.sqrt(np.maximum(nuc, 0)), k0 * a_nm * np.sqrt(np.maximum(-nucl, 0))


def lp_power(l, u, w):
    """(P_core, P_clad) of LP_lm per unit a^2 and angular factor: closed-form Bessel integrals
    (Snyder & Love Table 14-?; int_0^1 J_l(us)^2 s ds = [J_l^2 - J_{l-1} J_{l+1}]/2, and the K analogue)."""
    Jl, Jm, Jp = jn(l, u), jn(l - 1, u), jn(l + 1, u)
    Pc = 0.5 * (Jl ** 2 - Jm * Jp)
    Kl, Km, Kp = kn_scaled(l, w), kn_scaled(abs(l - 1), w), kn_scaled(l + 1, w)
    Pcl = 0.5 * (Jl / Kl) ** 2 * (Km * Kp - Kl ** 2)
    return float(Pc), float(Pcl)


def lp_modes_V(V, lmax=60):
    """LP modes of a step-index fiber at normalized frequency V (weak guidance): [(l, m, u, w)].
    Used by the tests (and handy for checking): b = w^2 / V^2."""
    out = []
    for l in range(lmax + 1):
        # for l >= 1 every root has u > j_{l-1,1} >= 2.405; skipping small u avoids round-off sign noise there
        s0 = 1e-6 if l == 0 else min(2.0 / V, 0.999)
        s = np.linspace(s0, 1 - 1e-9, 4000 + int(200 * V))
        u = V * s
        w = V * np.sqrt(1 - s ** 2)
        F = _lp_F(l, u, w)
        roots = []
        for i in np.where(np.sign(F[:-1]) * np.sign(F[1:]) < 0)[0]:
            lo, hi = s[i], s[i + 1]
            flo = F[i]
            for _ in range(100):
                mid = 0.5 * (lo + hi)
                fm = _lp_F(l, V * mid, V * np.sqrt(1 - mid ** 2))
                if np.sign(fm) == np.sign(flo):
                    lo, flo = mid, fm
                else:
                    hi = mid
            roots.append(0.5 * (lo + hi))
        if not roots:
            break
        for m, r in enumerate(roots, 1):
            out.append((l, m, V * r, V * np.sqrt(1 - r ** 2)))
    return out


def _lp_modes_region(a_nm, lc, lcl, Nc, Ncl, max_modes=40, l_max=199):
    """Exact LP mode wavelengths with nu_i(lambda): [(l, m, lambda, u, w)], sorted by wavelength (longest first)."""
    modes = []
    # lambda = lc - (lc - lcl) s^2 maps s in (0, 1) to u from 0 to about V, nearly linearly; consecutive roots of
    # one l are ~pi apart in u, so 30 grid points per unit of V brackets every root with a wide margin
    V0 = float(_uw(lcl, a_nm, lc, lcl, Nc, Ncl)[0])
    npts = 600 + int(30 * V0)
    for l in range(0, l_max + 1):
        s = np.linspace(1e-3, 1 - 1e-9, npts)
        lam = lc - (lc - lcl) * s ** 2
        u, w = _uw(lam, a_nm, lc, lcl, Nc, Ncl)
        if l >= 1:                       # roots have u > j_{l-1,1} >= 2.405 (see lp_modes_V)
            keep = u > max(2.0, float(l))   # and j_{l-1,1} > l for every l >= 1: no root below u = l
            if not keep.any():
                break
            s, lam, u, w = s[keep], lam[keep], u[keep], w[keep]
        ok = (w > 0) & (u > 1e-9)
        F = np.where(ok, _lp_F(l, np.where(ok, u, 1.0), np.where(ok, w, 1.0)), np.nan)
        found = []
        idx = np.where(np.sign(F[:-1]) * np.sign(F[1:]) < 0)[0]
        if len(modes) >= max_modes and len(idx):
            # the lowest-order mode of this l is already beyond the max_modes longest-wavelength modes found,
            # and every higher l starts higher still: stop
            if lc - (lc - lcl) * s[idx[0]] ** 2 < sorted((t[2] for t in modes), reverse=True)[max_modes - 1]:
                break
        idx = idx[:max_modes]
        if len(idx):
            # all bracketed roots of this l refined together: vectorized Illinois (modified regula falsi),
            # superlinear and always bracketed
            lo, hi, flo, fhi = s[idx].copy(), s[idx + 1].copy(), F[idx].copy(), F[idx + 1].copy()
            side = np.zeros(len(idx))
            prev = np.full(len(idx), np.nan)
            for _ in range(40):
                mid = (lo * fhi - hi * flo) / (fhi - flo)
                mid = np.where(np.isfinite(mid) & (mid > lo) & (mid < hi), mid, 0.5 * (lo + hi))
                # converged: the secant point no longer moves (it can sit at one end of a bracket that never
                # collapses to zero width, so the width test below alone can run all 40 steps)
                if np.all(np.abs(mid - prev) < 1e-14):
                    lo = hi = mid
                    break
                prev = mid
                uu, ww = _uw(lc - (lc - lcl) * mid ** 2, a_nm, lc, lcl, Nc, Ncl)
                fm = _lp_F(l, uu, ww)
                left = np.sign(fm) == np.sign(flo)         # root lies in [mid, hi]
                flo_new = np.where(left, fm, flo)
                fhi_new = np.where(left, np.where(side > 0, 0.5 * fhi, fhi), fm)
                flo_new = np.where(~left & (side < 0), 0.5 * flo_new, flo_new)
                side = np.where(left, 1.0, -1.0)
                lo, hi, flo, fhi = np.where(left, mid, lo), np.where(left, hi, mid), flo_new, fhi_new
                if np.all(hi - lo < 1e-15):
                    break
            mid = 0.5 * (lo + hi)
            lm = lc - (lc - lcl) * mid ** 2
            uu, ww = _uw(lm, a_nm, lc, lcl, Nc, Ncl)
            found = [(float(a), float(b), float(c)) for a, b, c in zip(lm, uu, ww)]
        if not found:
            break
        for m, (lm, uu, ww) in enumerate(found, 1):
            modes.append((l, m, float(lm), uu, ww))
    modes.sort(key=lambda t: -t[2])
    return modes[:max_modes]


def radial_profile(l, u, w, a_um, r_max_um, points=241):
    r = np.linspace(0, r_max_um, points)
    s = r / a_um
    f = np.empty_like(r)
    inn = s <= 1
    f[inn] = jn(l, u * s[inn])
    so = s[~inn]
    if so.size:
        f[~inn] = jn(l, u) * kn_scaled(l, w * so) / kn_scaled(l, w) * np.exp(-w * (so - 1))
    I = f ** 2
    return r, I / I.max()


# ---------------------------------------------------------------------------------------- cross-section
def cross_section(s: Structure) -> dict:
    """Data for the schematic r-z cross-section: the expanded stack top to bottom (a graded layer's sub-layers
    merged back into one row), each row with its thickness, material and, for an aperture layer, the resolved
    rule (what it is inside and outside). Drawing only: nothing here is used by the solver."""
    lam = s.design_wavelength
    rows, z = [], 0.0
    for f in s.flatten():
        src = f.src
        if rows and f.source is not None and rows[-1].get("_src") == id(f.source):     # graded layer: one row
            rows[-1]["t"] += f.thickness_nm
            z += f.thickness_nm
            continue
        r = {"node": f.node, "path": f.path, "name": src.name, "material": src.material, "x": src.x, "y": src.y,
             "layer_type": src.layer_type, "color": src.color, "index_mode": src.index_mode,
             "top_group": f.top_group, "t": f.thickness_nm, "z0": z}
        if f.source is not None:
            r["_src"], r["graded"] = id(f.source), True
        if src.aperture:
            core, clad, cm, km, tcl = layer_rule(src)
            r["ap"] = {"kind": src.aperture.get("kind", "custom"), "core": core, "clad": clad,
                       "core_material": cm, "clad_material": km,
                       "t_clad": (0.0 if clad == "remove" else (tcl if tcl is not None else f.thickness_nm)),
                       "t_core": (0.0 if core == "remove" else f.thickness_nm)}
            tp = taper_of(src)
            if tp:
                r["ap"]["taper"] = {"length_um": tp[0], "profile": tp[1]}
        rows.append(r)
        z += f.thickness_nm
    del lam
    for r in rows:
        r.pop("_src", None)
    return {"rows": rows, "top": {"name": s.top.name, "material": s.top.material},
            "substrate": {"name": s.substrate.name, "material": s.substrate.material,
                          "x": s.substrate.x, "y": s.substrate.y, "color": s.substrate.color,
                          "layer_type": s.substrate.layer_type}}


# ---------------------------------------------------------------------------------------- main entry
def analyze(s: Structure, max_modes=12, with_threshold=True, diameters=None, curve_names=None) -> dict:
    """Full Stage A report. diameters: optional list (µm) for the mode-wavelength-versus-diameter curves
    (lateral solve only: the two 1D resonances do not depend on the diameter)."""
    ap = s.aperture or {}
    D = float(ap.get("diameter_um") or 0)
    if not D > 0:
        raise ValueError("Enter the aperture diameter (µm).")
    marked = aperture_layers(s)
    if not marked:
        raise ValueError("No aperture layer: pick at least one layer and its aperture type on the Aperture tab.")
    disp = ap.get("dispersion", "dispersive")
    a_nm = D * 1e3 / 2
    warns = []

    core_s, clad_s = region_structure(s, "core"), region_structure(s, "clad")
    alpha_w = float(ap.get("clad_well_alpha") or 0.0)
    if alpha_w:
        for f in clad_s.flatten():
            if f.layer.is_active:
                f.layer.absorption = float(f.layer.absorption or 0.0) + alpha_w
    mc, mcl = laser.Model(core_s), laser.Model(clad_s)
    lc0 = _qnm(mc, s.design_wavelength)
    lcl0 = _qnm(mcl, lc0.real)
    if not (np.isfinite(lc0.real) and np.isfinite(lcl0.real)):
        raise ValueError("Could not find the cavity resonance of the core or cladding stack.")
    lc, lcl = float(lc0.real), float(lcl0.real)
    wc, wcl = _weights(mc, lc), _weights(mcl, lcl)
    Nc, Ncl = (wc["nng"], wcl["nng"]) if disp != "hadley" else (wc["n2"], wcl["n2"])
    dlam = lc - lcl
    d_n2 = -Ncl * (1 - lc ** 2 / lcl ** 2)            # nu_core(lc) - nu_clad(lc), nu_core(lc) = 0
    n_core = np.sqrt(wc["n2"])
    n_clad = float(np.sqrt(n_core ** 2 - d_n2)) if n_core ** 2 - d_n2 > 0 else float("nan")
    dn = float(n_core - n_clad)
    k0 = 2 * np.pi / lc
    V = float(k0 * a_nm * np.sqrt(d_n2)) if d_n2 > 0 else 0.0
    if abs(dlam) < 1e-6 * lc:
        guide = "none"
    else:
        guide = "guiding" if dlam > 0 else "anti-guiding"
    hadley_dn = float(np.sqrt(wc["n2"]) * dlam / lc)

    if abs(lcl - s.design_wavelength) > 0.04 * s.design_wavelength:
        warns.append(f"The cladding resonance ({lcl:.1f} nm) is far from the design wavelength; check that it is "
                     "the same longitudinal mode (it may have left the stopband).")
    if guide != "none" and abs(dn) / n_core > 0.05:
        warns.append(f"|Δn_eff|/n_eff = {abs(dn) / n_core:.3f} is large: the effective-index separation is "
                     "only qualitative this far from weak guidance (Hadley 1995; Wenzel & Wünsche 1997).")
    if D < 2.0:
        warns.append("Apertures below ~2 µm are close to the wavelength in the material: the effective-index "
                     "method loses accuracy (vectorial and diffraction effects).")

    res = {"diameter_um": D, "dispersion": disp, "lambda_core": lc, "lambda_clad": lcl, "dlambda": dlam,
           "lambda_core_complex": [lc0.real, lc0.imag], "lambda_clad_complex": [lcl0.real, lcl0.imag],
           "tau_core_ps": _tau_ps(lc0), "tau_clad_ps": _tau_ps(lcl0),
           "Q_core": float(lc0.real / (2 * lc0.imag)) if lc0.imag > 0 else float("inf"),
           "Q_clad": float(lcl0.real / (2 * lcl0.imag)) if lcl0.imag > 0 else float("inf"),
           "n_core": float(n_core), "n_clad": n_clad, "dn_eff": dn, "dn_rel": float(dn / n_core),
           "dn_hadley": hadley_dn, "d_n2": float(d_n2), "N_core": Nc, "N_clad": Ncl,
           "ng_core": wc["ng"], "ng_clad": wcl["ng"], "gamma_z_core": wc["gamma_z"], "V": V, "guiding": guide,
           "clad_well_alpha": alpha_w,
           "layers": [{"path": p, "rule": dict(zip(("core", "clad", "core_material", "clad_material",
                                                    "clad_thickness_nm"), layer_rule(L))),
                       "kind": (L.aperture or {}).get("kind", "custom")} for p, L in marked],
           "modes": [], "warnings": warns}
    if guide == "guiding" and V > 0:
        res["d_single_mode_um"] = float(2 * 2.404825557695773 / (k0 * np.sqrt(d_n2)) * 1e-3)
    if guide != "guiding":
        res["note"] = ("No bound lateral modes: the aperture is anti-guiding (the core resonates at a shorter "
                       "wavelength than the cladding)." if guide == "anti-guiding" else
                       "The core and cladding resonate at the same wavelength: no lateral index step.")
        return res

    # 1D threshold of the core (plane wave, gain in the core wells only)
    th = None
    if with_threshold and mc.active.any():
        try:
            th = laser.solve_threshold(mc, lam_guess=lc)
            res["gth_core"] = float(th.gain)
        except Exception as e:                                    # modes still stand without thresholds
            warns.append(f"Core threshold not found: {e}")
    wim_cl = -float(np.imag(1 / lcl0))                            # proportional to Im(omega_clad) (<0 = decay)
    rc, rcl = 1 / res["tau_core_ps"], 1 / res["tau_clad_ps"]      # 1/inf = 0 for a lossless stack
    tapered = [(p, L, taper_of(L)) for p, L in marked if taper_of(L)]
    for p, L in marked:
        t = (L.aperture or {}).get("taper") or {}
        if float(t.get("length_um") or 0) > 0 and not taper_of(L):
            warns.append(f"The taper of '{p}' is ignored: a taper needs the layer as entered inside the aperture.")
    if tapered:
        Lt_um = max(t[0] for _, _, t in tapered)
        rings = _taper_rings(s, D / 2, Lt_um, alpha_w, lc, lcl, disp)
        res["taper"] = {"length_um": Lt_um, "layers": [{"path": p, "length_um": t[0], "profile": t[1]} for p, L, t in tapered],
                        "r_um": [0.5 * (g["r0_nm"] + g["r1_nm"]) * 1e-3 for g in rings],
                        "lambda": [g["lam"] for g in rings], "N": [g["N"] for g in rings],
                        "dn_eff": [float(n_core - np.sqrt(max(n_core ** 2 + g["N"] * (1 - lc ** 2 / g["lam"] ** 2), 0.0)))
                                   for g in rings]}
        r_max = max(D, D / 2 + Lt_um + 3.0)
        gm = _graded_modes(a_nm, Lt_um * 1e3, [(g["r1_nm"], g["N"], g["lam"]) for g in rings], lc, lcl, Nc, Ncl,
                           max_modes=max_modes)
        edges = np.array([g["r1_nm"] for g in rings])
        wim_reg = np.array([-float(np.imag(1 / lc0))] + [g["wim"] for g in rings] + [wim_cl])
        rate_reg = np.array([rc] + [1 / g["tau_ps"] for g in rings] + [rcl])
        for (l, m, lam_m, r, phi, N, inside) in gm:
            # cells are split at r = a by area fraction (inside); the outside part of each cell is assigned to
            # the taper ring (or the far cladding) that holds its outer half
            reg = 1 + np.searchsorted(edges, np.maximum(r, a_nm + 1e-9), side="right")
            w2 = phi ** 2 * r                                       # power per cell (uniform grid)
            win = w2 * inside * Nc
            wout = w2 * np.maximum(N - inside * Nc, 0.0)
            gl = float((w2 * inside).sum() / w2.sum())
            gw = float(win.sum() / (win.sum() + wout.sum()))
            wim_out = float((wout * wim_reg[reg]).sum() / wout.sum()) if wout.sum() > 0 else wim_cl
            rate = float((win.sum() * rate_reg[0] + (wout * rate_reg[reg]).sum()) / (win.sum() + wout.sum()))
            rr = np.linspace(0, r_max, 241)
            I = np.interp(rr * 1e3, r, phi ** 2, right=0.0)
            I = I / I.max()
            mode = {"l": l, "m": m, "name": f"LP{l}{m}", "lambda": lam_m, "u": None, "w": None, "b": None,
                    "gamma_lat": gl, "degeneracy": 2 if l == 0 else 4, "r_um": rr, "I": I,
                    "gamma_w": gw, "tau_ps": float(1 / rate) if rate > 0 else float("inf")}
            if th is not None:
                mode["gth"] = _mode_threshold(mc, th, gw, wim_out)
            res["modes"].append(mode)
    else:
        modes = _lp_modes_region(a_nm, lc, lcl, Nc, Ncl, max_modes=max_modes)
        r_max = max(2.0 * D / 2, D / 2 + 3.0)
        for (l, m, lam_m, u, w) in modes:
            Pc, Pcl = lp_power(l, u, w)
            gl = Pc / (Pc + Pcl)
            gw = Nc * Pc / (Nc * Pc + Ncl * Pcl)
            r, I = radial_profile(l, u, w, D / 2, r_max)
            mode = {"l": l, "m": m, "name": f"LP{l}{m}", "lambda": lam_m, "u": u, "w": w, "b": w ** 2 / (u ** 2 + w ** 2),
                    "gamma_lat": gl, "degeneracy": 2 if l == 0 else 4, "r_um": r, "I": I}
            # cold-cavity lifetime of this lateral mode: its decay rate is the field-weighted mean of the core and
            # cladding stack rates (same first-order effective-frequency weighting as the threshold condition)
            rate = gw * rc + (1 - gw) * rcl
            mode["gamma_w"] = gw
            mode["tau_ps"] = float(1 / rate) if rate > 0 else float("inf")
            if th is not None:
                mode["gth"] = _mode_threshold(mc, th, gw, wim_cl)
            res["modes"].append(mode)
    if not res["modes"]:
        # LP01 has no cutoff, but for small V its decay constant w ~ 1.12 exp(-2/V^2) underflows: the mode is
        # spread over a region far larger than the aperture, i.e. no useful lateral confinement
        d_need = 2 * 1.0 / (k0 * np.sqrt(d_n2)) * 1e-3 * 2.0      # D at V = 2 (LP01 well confined)
        res["note"] = (f"The lateral index step is too weak to confine a mode at this diameter: V = {V:.3g}. "
                       "LP<sub>01</sub> has no cutoff in principle, but for V this small its field decays so slowly "
                       "outside the aperture that it spreads far beyond it, so no bound mode is shown. "
                       f"A well-confined LP<sub>01</sub> (V ≈ 2) needs D ≈ {d_need:.3g} µm with this Δn<sub>eff</sub>, "
                       "or a stronger index step (for example a thicker aperture layer or one nearer a field peak).")
    if res["modes"]:
        l01 = res["modes"][0]["lambda"]
        for md in res["modes"]:
            md["dlambda_01"] = l01 - md["lambda"]
    if diameters:
        names = list(curve_names or []) or [m["name"] for m in res["modes"][:8]] or ["LP01"]
        curves = {n: [] for n in names}
        for Dk in diameters:
            if tapered:                  # the taper keeps its length; its rings move out with the aperture edge
                ak = float(Dk) * 1e3 / 2
                rk = [(g["r1_nm"] - a_nm + ak, g["N"], g["lam"]) for g in rings]
                got = {f"LP{l}{m}": lm for (l, m, lm, *_) in _graded_modes(ak, Lt_um * 1e3, rk, lc, lcl, Nc, Ncl,
                                                                         len(names) + 4, vectors=False)}
            else:
                got = {f"LP{l}{m}": lm for (l, m, lm, u, w) in _lp_modes_region(float(Dk) * 1e3 / 2, lc, lcl, Nc, Ncl, len(names) + 4)}
            for n in names:
                curves[n].append(got.get(n))
        res["vs_diameter"] = {"D_um": [float(x) for x in diameters], "lambda": curves}
    return res


def _mode_threshold(mc, th, gw, wim_cl):
    """Gain g in the core wells at which Gamma_w Im w_core(g) + (1 - Gamma_w) Im w_clad = 0 (secant)."""
    if gw >= 1 - 1e-15:
        return float(th.gain)

    def f(g, start):
        m = laser._mode_at_gain(mc, start, g)
        return gw * (-np.imag(1 / m)) + (1 - gw) * wim_cl, m

    g0 = float(th.gain)
    f0, m0 = f(g0, complex(th.wavelength, 0))
    g1 = g0 * 1.05 + 10.0
    f1, m1 = f(g1, m0)
    for _ in range(40):
        if f1 == f0:
            break
        g2 = g1 - f1 * (g1 - g0) / (f1 - f0)
        g0, f0 = g1, f1
        g1 = g2
        f1, m1 = f(g1, m1)
        if abs(g1 - g0) < 1e-10 * max(abs(g1), 1.0):
            break
    return float(g1)
