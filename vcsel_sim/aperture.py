"""Phase 2, Stage A: lateral aperture model (effective-index / effective-frequency method + step-index LP modes).

Self-contained and optional: nothing here changes the 1D analysis. It reads Structure.aperture and the
Layer.aperture entries, builds two 1D stacks (the CORE inside the aperture and the CLADDING outside it), solves
each with the existing 1D engine, and turns the difference of their resonances into a lateral (transverse)
waveguide whose modes are the LP modes of a step-index cylinder.

Structure.aperture = {"enabled": bool, "diameter_um": float,
                      "dispersion": "dispersive" (default) | "hadley",
                      "clad_well_alpha": float (cm^-1, absorption of the unpumped wells outside the aperture; 0),
                      "mesa": {"enabled": bool, "diameter_um": float, "etch_depth_um": float,
                               "fill": material spec (default Air)}}                    # optional, see mesa_of
Layer.aperture     = {"kind": "oxide" | "air_gap" | "tj_etched" | "tj_regrown" | "dielectric" | "custom",
                      "core": "keep"|"remove"|"replace", "clad": "keep"|"remove"|"replace",
                      "core_material": {...}, "clad_material": {...},      # used where "replace"
                      "clad_thickness_nm": float | None,                   # e.g. oxide shrinkage; None = same
                      "taper": {"length_um": float, "profile": "linear" | "parabolic",
                                "separate": bool}}                         # optional, see taper_of / joint_key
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
* Mesa (optional): the pillar is etched from the top surface down to etch_depth_um at r = D_mesa / 2 and the
  etched part is filled (air, a polymer or a dielectric). Outside the mesa the local stack has no cavity of its
  own, so it is treated as a perturbation of the cladding stack just inside the wall (first-order effective
  index, the standard treatment of etched-pillar VCSELs): nu_mesa(lambda) = nu_clad(lambda) + <eps_fill - eps>,
  the average taken with the cladding stack's |E|^2 over the etched-off part. Three (or, with a taper, more)
  lateral regions are then solved together by the finite-volume radial solver; reported per mode: the power
  beyond the wall and |E|^2 at the wall (what sidewall roughness scatters).
"""
from __future__ import annotations

import copy
import json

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


# ---------------------------------------------------------------------------------------- mesa (pillar) sidewall
def roughness_of(s: Structure):
    """(sigma_nm, lc_nm) of the sidewall roughness, or None (off) when the mesa is off or sigma is not set."""
    m = (s.aperture or {}).get("mesa") or {}
    r = m.get("roughness") or {}
    try:
        sg, lc = float(r.get("sigma_nm") or 0.0), float(r.get("lc_nm") or 0.0)
    except (TypeError, ValueError):
        return None
    if not (m.get("enabled") and sg > 0):
        return None
    if not lc > 0:
        raise ValueError("Sidewall roughness: enter a correlation length L_c (nm) as well as the RMS roughness σ.")
    return sg, lc


def _rough_F(nb, lc_nm, beta, lam, nth=96, nph=96):
    """Share of the Rayleigh-limit power that a rough sheet radiates when its roughness has a Gaussian correlation
    exp(-d^2/Lc^2) (spectrum ~ exp(-q^2 Lc^2/4)): average over the dipole pattern (1 - (e.k)^2) for a field along the
    wall normal and along the wall tangent, with the source carrying the cavity's vertical wave number beta (standing
    wave: +beta and -beta give the same). Returns (F_normal, F_tangent); both -> 1 for Lc -> 0."""
    kb = 2 * np.pi * nb / lam
    th = (np.arange(nth) + 0.5) * np.pi / nth
    ph = (np.arange(nph) + 0.5) * 2 * np.pi / nph
    T, P = np.meshgrid(th, ph, indexing="ij")
    kx, ky, kz = np.sin(T) * np.cos(P), np.sin(T) * np.sin(P), np.cos(T)      # x: wall normal, y: tangent, z: axis
    q2 = (kb * ky) ** 2 + (kb * kz - beta) ** 2
    filt = np.exp(-q2 * lc_nm ** 2 / 4)
    dO = np.sin(T) * (np.pi / nth) * (2 * np.pi / nph) * 3 / (8 * np.pi)
    return float(np.sum((1 - kx ** 2) * filt * dO)), float(np.sum((1 - ky ** 2) * filt * dO))


def sidewall_rate(sigma_nm, lc_nm, lam, R_nm, lat, rough_z, n_fill):
    """Scattering rate (1/ps) of a mode by a rough mesa sidewall, first-order volume-current method (Kuznetsov &
    Haus 1983, Little & Chu 1996, Borselli et al. 2005): the roughness is a sheet of polarization
    eps0 (eps - eps_fill) E dr at r = R over the etched layers, each patch radiating as a dipole into the fill medium:
        1/tau = w^4 n_b / (6 pi c^3) * sigma^2 pi Lc^2 * [R Phi(R)^2 / int Phi^2 r dr]
                * sum_etched W_j (eps_j - eps_f)^2 [F_t + (eps_j / eps_f) F_n] / 2 / sum_all W_j eps_j
    with W_j the cladding stack's |E|^2 share of layer j and F the correlation-length factors (_rough_F). Around the
    wall the transverse field is on average half tangential, half normal to it; the normal part is taken from the
    continuous D (Johnson et al. 2005: the naive eps E source misjudges high-contrast walls), i.e. its source power
    is the inside value times eps_j / eps_f (geometric mean of the fields on the two sides)."""
    w = 2 * np.pi * C_NM_PS / lam
    nb = max(float(n_fill), 1.0)
    acc = 0.0
    for Wj, ej in zip(rough_z["W"], rough_z["eps"]):
        if Wj <= 0:
            continue
        beta = 2 * np.pi * np.sqrt(max(ej, 1e-12)) / lam
        Fn, Ft = _rough_F(nb, lc_nm, beta, lam)
        acc += Wj * (ej - n_fill ** 2) ** 2 * 0.5 * (Ft + ej / n_fill ** 2 * Fn)
    return float(w ** 4 * nb / (6 * np.pi * C_NM_PS ** 3) * sigma_nm ** 2 * np.pi * lc_nm ** 2 * lat * acc / rough_z["norm"])


def mesa_of(s: Structure):
    """(diameter_um, etch_depth_um, fill spec) of the mesa, or None when there is no mesa."""
    m = (s.aperture or {}).get("mesa") or {}
    if not m.get("enabled"):
        return None
    try:
        Dm, dep = float(m.get("diameter_um") or 0.0), float(m.get("etch_depth_um") or 0.0)
    except (TypeError, ValueError):
        return None
    if not (Dm > 0 and dep > 0):
        return None
    return Dm, dep, (m.get("fill") or {"material": "Air"})


def _flat_split(s: Structure, depth_nm: float) -> tuple:
    """The stack as plain layers top to bottom, with the layer that holds depth_nm (from the top surface) split
    there. Returns (structure, number of layers above the depth)."""
    out = s.copy()
    flat = s.flatten()
    layers, z, n_above = [], 0.0, 0
    for f in flat:
        t = float(f.thickness_nm)
        parts = [t]
        if z < depth_nm < z + t and min(depth_nm - z, z + t - depth_nm) > 1e-6:
            parts = [depth_nm - z, z + t - depth_nm]
        for k, tp in enumerate(parts):
            K = copy.deepcopy(f.layer)
            K.aperture, K.grade = None, None
            K.thickness, K.thickness_unit = float(tp), "nm"
            K.roughness_nm = None
            layers.append(K)
            if z + 1e-9 < depth_nm:
                n_above += 1
            z += tp
    out.stack = layers
    out.roughness = {}
    return out, n_above


def mesa_region(clad_s: Structure, depth_nm: float, fill: dict, lam_clad: float) -> dict:
    """Index step of the etched-off region outside the mesa, relative to the cladding stack just inside the wall:
    d_eps = sum over the etched layers of W_j (eps_fill - eps_j), with W the cladding stack's normalized |E|^2
    per layer (the same weights as N). nu_mesa = nu_clad + d_eps. Also: the share of the cladding |E|^2 in the
    etched part and the layer the etch ends in."""
    split, n_above = _flat_split(clad_s, depth_nm)
    total = sum(float(L.thickness) for L in split.stack)
    m = laser.Model(split)
    nn, A, B = laser.solve_field(m, lam_clad, 0.0)
    Lc = len(m.d)
    I = np.array([float(tmm.layer_intensity_integral(A[j], B[j], nn[j], m.d[j - 1], lam_clad)) for j in range(1, Lc + 1)])
    W = I / I.sum()
    eps = np.array([np.real(x[0]) ** 2 - np.imag(x[0]) ** 2 for x in m.indices(lam_clad, 0.0)])[1:Lc + 1]
    tmpl = split.stack[0]
    fl = _replaced(tmpl, fill, 1.0)
    nf = complex(np.atleast_1d(fl.index(np.array([lam_clad]), 0.0))[0])
    eps_f = nf.real ** 2 - nf.imag ** 2
    d_eps = float(np.sum(W[:n_above] * (eps_f - eps[:n_above])))
    stop = split.stack[n_above].name if n_above < len(split.stack) else "(below the stack: into the substrate)"
    # for sidewall roughness: the etched layers' |E|^2 shares, permittivities and the stack's energy norm
    rough_z = {"W": W[:n_above].tolist(), "eps": eps[:n_above].tolist(), "norm": float(np.sum(W * eps))}
    return {"d_eps": d_eps, "eps_fill": float(eps_f), "n_fill": float(nf.real), "etched_share": float(W[:n_above].sum()),
            "_rough_z": rough_z,
            "stack_nm": float(total), "ends_in": stop, "through": depth_nm >= total - 1e-6}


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


def joint_key(L: Layer, lam: float):
    """Adjacent tapered aperture layers with the same key etch as one unit: one wedge through their combined
    thickness, its tip in the middle of the combined stack (e.g. the n++ and p++ halves of one tunnel junction).
    None = this layer tapers on its own: no taper, "separate" ticked, another outside thickness, or not replaced."""
    t = taper_of(L)
    if not t or ((L.aperture or {}).get("taper") or {}).get("separate"):
        return None
    core, clad, cm, km, tcl = layer_rule(L)
    if clad != "replace" or (tcl is not None and abs(tcl - L.physical_thickness(lam)) > 1e-9):
        return None
    return (t, json.dumps(km, sort_keys=True))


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

    def joint(run, g):
        """One wedge of outside material, g x the combined thickness, centered in the run; each layer keeps
        the parts of itself above and below it."""
        ts = [L.physical_thickness(lam) for L in run]
        T = sum(ts)
        s0, s1 = 0.5 * T * (1 - g), 0.5 * T * (1 + g)
        km = layer_rule(run[0])[3]
        out, z = [], 0.0
        for L, t in zip(run, ts):
            z0, z1 = z, z + t
            for a0, a1, rep in ((z0, min(z1, s0), False), (max(z0, s0), min(z1, s1), True), (max(z0, s1), z1, False)):
                if a1 - a0 > 1e-9:
                    out.append(_replaced(L, km, a1 - a0) if rep else plain(L, a1 - a0))
            z = z1
        return out

    def walk(items):
        new = []
        i = 0
        while i < len(items):
            it = items[i]
            i += 1
            if isinstance(it, Group):
                it.children = walk(it.children)
                new.append(it)
                continue
            if not it.aperture:
                new.append(it)
                continue
            key = joint_key(it, lam)
            if key is not None:
                run = [it]
                while i < len(items) and not isinstance(items[i], Group) and items[i].aperture \
                        and joint_key(items[i], lam) == key:
                    run.append(items[i])
                    i += 1
                if len(run) > 1:
                    g = float(g_of(it))
                    if g <= 0.0:
                        for L in run:
                            L.aperture = None
                        new.extend(run)
                    elif g >= 1.0:
                        new.extend(_replaced(L, layer_rule(L)[3], L.physical_thickness(lam)) for L in run)
                    else:
                        new.extend(joint(run, g))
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


def _add_well_alpha(st, alpha):
    """Add the unpumped-well absorption to every active layer of st once. A repeated group (wells x N) shares
    one Layer object among its flattened copies, so each layer object is changed only once."""
    seen = set()
    for f in st.flatten():
        if f.layer.is_active and id(f.layer) not in seen:
            seen.add(id(f.layer))
            f.layer.absorption = float(f.layer.absorption or 0.0) + alpha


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
            _add_well_alpha(sk, alpha_w)
        mk = laser.Model(sk)
        guess = out[-1]["lamc"] if out else complex(lc)
        lk = _qnm(mk, guess)
        if not np.isfinite(lk.real):
            raise ValueError(f"Could not find the resonance of the local stack in the taper at r = {rm:.3g} µm.")
        wk = _weights(mk, lk.real)
        out.append({"r0_nm": r0 * 1e3, "r1_nm": r1 * 1e3, "a_nm": a_um * 1e3, "lam": float(lk.real), "lamc": lk,
                    "N": wk["nng"] if disp != "hadley" else wk["n2"], "wim": -float(np.imag(1 / lk)),
                    "tau_ps": _tau_ps(lk) * wk["nng"] / wk["n2"]})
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


def _fv_operator(faces, regions, a_nm, l):
    """Finite-volume form of the same lateral equation on any radial grid (cell faces 0 = f_0 < ... < f_M,
    Phi = 0 beyond f_M). regions: [(r0, r1, mass, P)] with mass the coefficient of mu and P that of (2 pi)^2,
    i.e.  -(1/r)(r Phi')' + l^2 Phi / r^2 + (2 pi)^2 P Phi = mu mass Phi, both area-averaged over each cell.
    Returns (diag, off, Bm, r, mass, inside, vol) as _graded_operator, plus the cell volumes (r dr)."""
    f = np.asarray(faces, dtype=float)
    rm, rp = f[:-1], f[1:]
    r = 0.5 * (rm + rp)
    wdt = rp - rm
    vol = 0.5 * (rp ** 2 - rm ** 2)
    area = rp ** 2 - rm ** 2
    mass = np.zeros(len(r))
    P = np.zeros(len(r))
    for (r0, r1, Mk, Pk) in regions:
        lo, hi = np.maximum(rm, r0), np.minimum(rp, r1)
        frac = np.where(hi > lo, (hi ** 2 - lo ** 2), 0.0) / area
        mass += frac * Mk
        P += frac * Pk
    inside = np.clip((np.minimum(rp, a_nm) ** 2 - np.minimum(rm, a_nm) ** 2) / area, 0.0, 1.0)
    dc = np.empty(len(r))                     # distances between neighboring cell centers (last: to the wall)
    dc[:-1] = r[1:] - r[:-1]
    dc[-1] = wdt[-1]
    A_d = rp / dc + np.concatenate(([0.0], rm[1:] / dc[:-1])) + l * l * wdt / r + vol * (2 * np.pi) ** 2 * P
    A_o = -rp[:-1] / dc[:-1]
    Bm = 1 / np.sqrt(vol * mass)
    return A_d * Bm ** 2, A_o * Bm[:-1] * Bm[1:], Bm, r, mass, inside, vol


def _mesa_modes(a_nm, Lt_nm, rings, lc, lcl, Nc, Ncl, Rm_nm, d_eps, max_modes=12, vectors=True, coarse=1.0):
    """LP modes with the mesa wall at Rm_nm: core | taper rings | cladding | etched region (nu_clad + d_eps).
    Non-uniform grid: cells of about h up to the wall (a face exactly on it), then cells that start fine enough to
    resolve the fast decay in the etched region and grow outward. A mode is bound when it decays in the etched
    region, so an anti-guiding aperture inside a mesa still has (mesa-guided) modes.
    Returns [(l, m, lambda, r_nm, Phi, mass, inside, vol)] longest wavelength first."""
    regions = [(0.0, a_nm, Nc, Nc / lc ** 2)]
    r_in = a_nm
    for (r_out, Nk, lk) in rings:
        regions.append((r_in, r_out, Nk, Nk / lk ** 2))
        r_in = r_out
    regions.append((r_in, Rm_nm, Ncl, Ncl / lcl ** 2))
    m_out = Ncl + d_eps
    if m_out <= 0.02 * Ncl:
        raise ValueError("The etched region outside the mesa is too strong a perturbation for the effective-index "
                         "treatment (its effective permittivity is near zero).")
    regions.append((Rm_nm, np.inf, m_out, Ncl / lcl ** 2))
    mu_out = (2 * np.pi) ** 2 * (Ncl / lcl ** 2) / m_out                 # bound modes: mu < mu_out
    mu_min = min((2 * np.pi) ** 2 * Pk / Mk for (_, _, Mk, Pk) in regions)
    # resolve the modes down to the shortest local resonance (all aperture-guided modes); the cladding modes that
    # only the wall holds (shorter still) are resolved too when they are among the longest-wavelength modes
    mu_ref = min(mu_out, max((2 * np.pi) ** 2 * Pk / Mk for (_, _, Mk, Pk) in regions[:-1]))
    kmax = np.sqrt(max(max(mu_ref * Mk - (2 * np.pi) ** 2 * Pk for (_, _, Mk, Pk) in regions), 1e-30))
    h = min(0.08 * coarse / kmax, a_nm / (40.0 / coarse), Rm_nm / (60.0 / coarse))
    h = max(h, Rm_nm / (1600.0 if coarse == 1.0 else 520.0))
    n_in = int(np.ceil(Rm_nm / h))
    faces = list(np.linspace(0.0, Rm_nm, n_in + 1))
    hh = Rm_nm / n_in
    # decay in the etched region, for the least bound mode it can hold (mu near mu_min)
    g2 = (2 * np.pi) ** 2 * (Ncl / lcl ** 2) - mu_min * m_out
    if g2 > 0:
        gam = np.sqrt(g2)
        hf, span = min(hh, 0.1 / gam), max(12.0 / gam, 3 * hh)
    else:                                       # no evanescent etched region: a long region of ordinary cells
        hf, span = hh, max(20 * Rm_nm, 20000.0)
    x, dx = Rm_nm, hf
    while x < Rm_nm + span:
        x += dx
        faces.append(x)
        dx = min(dx * 1.15, hh)
    faces = np.array(faces)
    found = []
    for l in range(0, 200):
        d, o, Bm, r, mass, inside, vol = _fv_operator(faces, regions, a_nm, l)
        C = np.diag(d) + np.diag(o, 1) + np.diag(o, -1)
        if vectors:
            mu, Y = np.linalg.eigh(C)
        else:
            mu, Y = np.linalg.eigvalsh(C), None
        sel = np.where((mu < mu_out) & (mu > mu_min * (1 - 1e-12)))[0]
        if not len(sel):
            break
        if len(found) >= max_modes and 2 * np.pi / np.sqrt(mu[sel[0]]) < sorted((f[2] for f in found), reverse=True)[max_modes - 1]:
            break
        for m, i in enumerate(sel, 1):
            phi = (Bm * Y[:, i]) if vectors else None
            found.append((l, m, float(2 * np.pi / np.sqrt(mu[i])), r, phi, mass, inside, vol))
    found.sort(key=lambda t: -t[2])
    return found[:max_modes]


# ---------------------------------------------------------------------------------------- leaky modes
LEAKY_MIN_CORE = 0.2          # a leaky mode keeps at least this fraction of its (physical-domain) power in the core
LEAKY_SPAN = 1.04             # and its mu stays within 4% of the core's (2% in wavelength)


def _leaky_grid(a_nm, Lt_nm, lc, lcl, Ncl, coarse=1.0, a_max_nm=None):
    """Grid for the anti-guided (leaky) lateral problem: physical region, then a perfectly matched layer.
    q = lateral wave number of the radiation in the cladding at the core resonance (it leaves at that rate)."""
    q = 2 * np.pi * np.sqrt(max(Ncl * (1 / lc ** 2 - 1 / lcl ** 2), 1e-30))
    lq = 2 * np.pi / q
    a_ref = max(a_nm, a_max_nm or 0.0)
    Rp = a_ref + Lt_nm + max(3.0 * lq, 1500.0, 0.5 * a_ref)
    Lp = max(2.0 * lq, 1000.0)
    h = min(lq / 24.0, a_nm / 40.0, 60.0) * coarse
    n = int(min(max(np.ceil((Rp + Lp) / h), 200), 1600 if coarse == 1.0 else 700))
    faces = np.linspace(0.0, Rp + Lp, n + 1)
    t = np.clip((faces - Rp) / Lp, 0.0, None)
    sig = 14.0 / (q * Lp)                       # |field| falls by ~e^-14 across the layer (one way)
    fz = faces + 1j * sig * Lp * t ** 3
    return faces, fz, Rp, q


def _fv_operator_c(faces, fz, regions, a_nm, l):
    """_fv_operator with complex (PML-stretched) cell geometry fz; the materials are averaged over the physical
    cells. Complex-symmetric. Returns (C, Bm, r_phys, mass, inside, vol_phys)."""
    rm, rp = fz[:-1], fz[1:]
    r = 0.5 * (rm + rp)
    wdt = rp - rm
    vol = 0.5 * (rp ** 2 - rm ** 2)
    pm, pp = faces[:-1], faces[1:]
    area = pp ** 2 - pm ** 2
    mass = np.zeros(len(r))
    P = np.zeros(len(r))
    for (r0, r1, Mk, Pk) in regions:
        lo, hi = np.maximum(pm, r0), np.minimum(pp, r1)
        frac = np.where(hi > lo, (hi ** 2 - lo ** 2), 0.0) / area
        mass += frac * Mk
        P += frac * Pk
    inside = np.clip((np.minimum(pp, a_nm) ** 2 - np.minimum(pm, a_nm) ** 2) / area, 0.0, 1.0)
    dc = np.empty(len(r), dtype=complex)
    dc[:-1] = r[1:] - r[:-1]
    dc[-1] = wdt[-1]
    A_d = rp / dc + np.concatenate(([0.0], rm[1:] / dc[:-1])) + l * l * wdt / r + vol * (2 * np.pi) ** 2 * P
    A_o = -rp[:-1] / dc[:-1]
    Bm = 1 / np.sqrt(vol * mass)
    C = np.diag(A_d * Bm ** 2) + np.diag(A_o * Bm[:-1] * Bm[1:], 1) + np.diag(A_o * Bm[:-1] * Bm[1:], -1)
    return C, Bm, 0.5 * (pm + pp), mass, inside, 0.5 * area


def _leaky_modes(a_nm, Lt_nm, rings, lc, lcl, Nc, Ncl, max_modes=12, l_max=12, coarse=1.0, ls=None):
    """Leaky LP modes of an anti-guided aperture (the core resonates at a SHORTER wavelength than the cladding, so
    no mode is bound: radiation leaves through the cladding at the lateral wave number q). Same finite-volume
    effective-frequency equation as the bound modes, closed by a perfectly matched layer, so the eigenvalue
    mu = (2 pi / lambda)^2 is complex: Re -> wavelength, Im -> lateral leakage (Hadley, Opt. Lett. 20, 1483 (1995)).
    A leaky mode is told from the discretized radiation (PML) continuum by keeping most of its power in the core.
    Returns [(l, m, lambda_complex, r_nm, Phi, mass, inside, vol, f_core)] longest wavelength first, Phi only on
    the physical region (before the PML). coarse > 1 and ls (only these l) give a quick solve for the curves."""
    faces, fz, Rp, q = _leaky_grid(a_nm, Lt_nm, lc, lcl, Ncl, coarse=coarse)
    regions = [(0.0, a_nm, Nc, Nc / lc ** 2)]
    r_in = a_nm
    for (r_out, Nk, lk) in rings:
        regions.append((r_in, r_out, Nk, Nk / lk ** 2))
        r_in = r_out
    regions.append((r_in, np.inf, Ncl, Ncl / lcl ** 2))
    mu_core = (2 * np.pi / lc) ** 2
    found, empty = [], 0
    for l in range(0, l_max + 1):
        if ls is not None and l not in ls:
            if l > max(ls):
                break
            continue
        C, Bm, r, mass, inside, vol = _fv_operator_c(faces, fz, regions, a_nm, l)
        mu, Y = np.linalg.eig(C)
        phys = r < Rp
        Phi = Bm[:, None] * Y
        w = np.abs(Phi[phys]) ** 2 * vol[phys, None]
        fcore = (w * inside[phys, None]).sum(axis=0) / w.sum(axis=0)
        # leaky modes sit just on the short-wavelength side of the core resonance (lateral confinement raises their
        # frequency); the far-off eigenvalues are grid and PML modes
        sel = np.where((fcore > LEAKY_MIN_CORE) & (mu.real > mu_core * (1 - 1e-9)) & (mu.real < mu_core * LEAKY_SPAN))[0]
        if not len(sel):
            empty += 1
            if empty >= 2:
                break
            continue
        empty = 0
        sel = sel[np.argsort(mu[sel].real)]
        for m, i in enumerate(sel, 1):
            lam_c = 2 * np.pi / np.sqrt(mu[i])
            ph = Phi[phys, i]
            k = int(np.argmax(np.abs(ph)))
            ph = ph * (abs(ph[k]) / ph[k])                     # real and positive at its peak
            found.append((l, m, complex(lam_c), r[phys], ph, mass[phys], inside[phys], vol[phys], float(fcore[i])))
        if len(found) >= max_modes and min(f[2].real for f in found if f[0] == l) < sorted((f[2].real for f in found), reverse=True)[max_modes - 1]:
            break
    found.sort(key=lambda t: -t[2].real)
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
    """Decay time of a quasi-normal mode found with the indices held at their real-wavelength values:
    |E|^2 decays as exp(-2 Im(w) t), w = 2 pi c / lambda. With material dispersion this is the phase-velocity
    value; the photon lifetime (stored energy / power lost, energy density n n_g |E|^2, as on the Results tab)
    is this times <n n_g>/<n^2> (first order): use _tau_energy."""
    w_im = -2 * np.pi * 2.99792458e5 * (-np.imag(1 / lamc))     # Im omega in 1/ps (c in nm/ps); <0 = decay
    return float(1 / (-2 * w_im)) if w_im < 0 else float("inf")


def _tau_energy(lamc, w):
    """Photon lifetime of a 1D stack, consistent with the Results tab (dispersive stored energy n n_g |E|^2)."""
    return _tau_ps(lamc) * w["nng"] / w["n2"]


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
            jk = joint_key(src, lam)
            if jk is not None:
                r["_jk"] = json.dumps([list(jk[0]), jk[1]])
        rows.append(r)
        z += f.thickness_nm
    del lam
    # adjacent layers that taper as one wedge share a "joint" id (the solver's local_structure does the same)
    run = 0
    for i, r in enumerate(rows):
        jk = r.get("_jk")
        if jk is None:
            continue
        prev = rows[i - 1].get("_jk") if i else None
        nxt = rows[i + 1].get("_jk") if i + 1 < len(rows) else None
        if jk == prev:
            r["ap"]["joint"] = rows[i - 1]["ap"]["joint"]
        elif jk == nxt:
            run += 1
            r["ap"]["joint"] = run
    for r in rows:
        r.pop("_src", None)
        r.pop("_jk", None)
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
    if alpha_w < 0:
        raise ValueError("The absorption of the wells outside the aperture cannot be negative (that would be gain).")
    if alpha_w:
        _add_well_alpha(clad_s, alpha_w)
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
    if guide == "guiding" and abs(dlam) > 1.0 and D < 10.0:
        warns.append(f"This is a strong step (Δλ = {dlam:.2g} nm) in a small aperture. Stage A leaves out the "
                     "diffraction and scattering loss at the aperture edge, which can then raise the threshold by "
                     "tens of percent (abrupt steps near a field peak; Hegblom 1997). The full solver includes that "
                     "loss.")
    if D < 2.0:
        warns.append("Apertures below ~2 µm are close to the wavelength in the material: the effective-index "
                     "method loses accuracy (vectorial and diffraction effects).")

    res = {"diameter_um": D, "dispersion": disp, "lambda_core": lc, "lambda_clad": lcl, "dlambda": dlam,
           "lambda_core_complex": [lc0.real, lc0.imag], "lambda_clad_complex": [lcl0.real, lcl0.imag],
           "tau_core_ps": _tau_energy(lc0, wc), "tau_clad_ps": _tau_energy(lcl0, wcl),
           "Q_core": float(lc0.real / (2 * lc0.imag) * wc["nng"] / wc["n2"]) if lc0.imag > 0 else float("inf"),
           "Q_clad": float(lcl0.real / (2 * lcl0.imag) * wcl["nng"] / wcl["n2"]) if lcl0.imag > 0 else float("inf"),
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
    tapered = [(p, L, taper_of(L)) for p, L in marked if taper_of(L)]
    Lt_um = max([t[0] for _, _, t in tapered], default=0.0)
    mesa = mesa_of(s)
    deep_strong = False
    if not mesa and ((s.aperture or {}).get("mesa") or {}).get("enabled"):
        warns.append("Mesa sidewall is ticked but its diameter or etch depth is not set, so no mesa is included.")
    if mesa:
        Dm, dep_um, fill = mesa
        Rm_nm = Dm * 1e3 / 2
        if Rm_nm <= a_nm + Lt_um * 1e3 + 1e-6:
            raise ValueError(f"The mesa ({Dm:.4g} µm) must be wider than the aperture"
                             + (f" plus twice the taper ({D + 2 * Lt_um:.4g} µm)" if Lt_um else f" ({D:.4g} µm)") + ".")
        mr = mesa_region(clad_s, dep_um * 1e3, fill, lcl)
        res["mesa"] = {"diameter_um": Dm, "etch_depth_um": dep_um, "fill": fill, **mr,
                       "wall_gap_um": Dm / 2 - D / 2 - Lt_um}
        if mr["d_eps"] < -0.5:
            warns.append("The etched region outside the mesa is a strong index step (Δε = "
                         f"{mr['d_eps']:.3g}): the scalar effective-index result near the wall is approximate; the "
                         "mode wavelength and the power reaching the wall are the robust outputs.")
        if mr["through"]:
            warns.append("The etch depth reaches below the whole stack.")
        z, z_act = 0.0, None
        for f in core_s.flatten():
            if f.layer.is_active:
                z_act = z
                break
            z += f.thickness_nm
        deep_strong = z_act is not None and dep_um * 1e3 > z_act and mr["d_eps"] < -0.5
    leaky = guide == "anti-guiding" and not mesa
    if guide == "none" and not mesa:
        res["note"] = "The core and cladding resonate at the same wavelength: no lateral index step."
        return res
    if leaky:
        res["note"] = ("The aperture is anti-guiding (the core resonates at a shorter wavelength than the cladding), "
                       "so no mode is bound: the modes shown are leaky. Their central lobe sits in the aperture and "
                       "they lose power sideways into the cladding (lateral leakage). Stage A's leakage is the "
                       "effective-index estimate, which overstates it (Hashemi et al. 2014); the full solver gives "
                       "the lateral loss without that approximation.")
    elif guide != "guiding":
        res["note"] = ("The aperture alone is " + ("anti-guiding" if guide == "anti-guiding" else "not guiding")
                       + ": the modes shown are confined by the mesa sidewall.")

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
    for p, L in marked:
        t = (L.aperture or {}).get("taper") or {}
        if float(t.get("length_um") or 0) > 0 and not taper_of(L):
            warns.append(f"The taper of '{p}' is ignored: a taper needs the layer as entered inside the aperture.")
    rings = _taper_rings(s, D / 2, Lt_um, alpha_w, lc, lcl, disp) if tapered else []
    if tapered:
        res["taper"] = {"length_um": Lt_um, "layers": [{"path": p, "length_um": t[0], "profile": t[1]} for p, L, t in tapered],
                        "r_um": [0.5 * (g["r0_nm"] + g["r1_nm"]) * 1e-3 for g in rings],
                        "lambda": [g["lam"] for g in rings], "N": [g["N"] for g in rings],
                        "dn_eff": [float(n_core - np.sqrt(max(n_core ** 2 + g["N"] * (1 - lc ** 2 / g["lam"] ** 2), 0.0)))
                                   for g in rings]}
    if leaky:
        r_max = D / 2 + Lt_um + 3.0
        rg = [(g["r1_nm"], g["N"], g["lam"]) for g in rings]
        lm = _leaky_modes(a_nm, Lt_um * 1e3, rg, lc, lcl, Nc, Ncl, max_modes=max_modes)
        edges = np.array([g["r1_nm"] for g in rings])
        wim_reg = np.array([-float(np.imag(1 / lc0))] + [g["wim"] for g in rings] + [wim_cl])
        rate_reg = np.array([rc] + [1 / g["tau_ps"] for g in rings] + [rcl])
        ng = res.get("ng_core") or 3.5
        for (l, m, lam_c, r, phi, N, inside, vol, fcore) in lm:
            reg = 1 + np.searchsorted(edges, np.maximum(r, a_nm + 1e-9), side="right")
            w2 = np.abs(phi) ** 2 * vol
            win = w2 * inside * Nc
            wout = w2 * np.maximum(N - inside * Nc, 0.0)
            gw = float(win.sum() / (win.sum() + wout.sum()))
            wim_out = float((wout * wim_reg[reg]).sum() / wout.sum()) if wout.sum() > 0 else wim_cl
            rate = float((win.sum() * rate_reg[0] + (wout * rate_reg[reg]).sum()) / (win.sum() + wout.sum()))
            # lateral leakage: Im of the lateral eigenvalue (with the dispersive N = <n n_g> the effective-frequency
            # eigenvalue is already the true complex frequency; with Hadley's <n^2> it is a phase-velocity one)
            t_l = _tau_ps(lam_c)
            leak = (1 / t_l if np.isfinite(t_l) and t_l > 0 else 0.0) * (1.0 if disp != "hadley" else wc["n2"] / wc["nng"])
            rr = np.linspace(0, r_max, 241)
            I = np.interp(rr * 1e3, r, np.abs(phi) ** 2, right=0.0)
            I = I / I.max()
            mode = {"l": l, "m": m, "name": f"LP{l}{m}", "lambda": float(lam_c.real), "u": None, "w": None, "b": None,
                    "gamma_lat": float(fcore), "degeneracy": 2 if l == 0 else 4, "r_um": rr, "I": I,
                    "_phi": (r * 1e-3, phi), "gamma_w": gw, "leaky": True,
                    "alpha_leak": float(leak * ng / C_NM_PS * 1e7), "_leak_rate": leak,
                    "tau_ps": float(1 / rate) if rate > 0 else float("inf")}
            if th is not None:
                mode["gth"] = _mode_threshold(mc, th, gw, wim_out)
            res["modes"].append(mode)
    elif tapered or mesa:
        r_max = max(D, D / 2 + Lt_um + 3.0)
        rg = [(g["r1_nm"], g["N"], g["lam"]) for g in rings]
        if mesa:
            r_max = max(r_max, 1.06 * Dm / 2 + 0.5)
            gm = _mesa_modes(a_nm, Lt_um * 1e3, rg, lc, lcl, Nc, Ncl, Rm_nm, mr["d_eps"], max_modes=max_modes)
        else:
            gm = [g + (g[3] * (g[3][1] - g[3][0]),) for g in _graded_modes(a_nm, Lt_um * 1e3, rg, lc, lcl, Nc, Ncl,
                                                                         max_modes=max_modes)]
        edges = np.array([g["r1_nm"] for g in rings])
        wim_reg = np.array([-float(np.imag(1 / lc0))] + [g["wim"] for g in rings] + [wim_cl])
        rate_reg = np.array([rc] + [1 / g["tau_ps"] for g in rings] + [rcl])
        for (l, m, lam_m, r, phi, N, inside, vol) in gm:
            # cells are split at r = a by area fraction (inside); the outside part of each cell is assigned to
            # the taper ring (or the far cladding) that holds its outer half
            reg = 1 + np.searchsorted(edges, np.maximum(r, a_nm + 1e-9), side="right")
            w2 = phi ** 2 * vol                                     # power per cell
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
                    "gamma_lat": gl, "degeneracy": 2 if l == 0 else 4, "r_um": rr, "I": I, "_phi": (r * 1e-3, phi),
                    "gamma_w": gw, "tau_ps": float(1 / rate) if rate > 0 else float("inf")}
            if mesa:
                mode["p_wall"] = float(w2[r > Rm_nm].sum() / w2.sum())          # power beyond the sidewall
                mode["I_wall"] = float(np.interp(Rm_nm, r, phi ** 2) / np.max(phi ** 2))   # |E|^2 at the wall / peak
                mode["_lat_wall"] = float(Rm_nm * np.interp(Rm_nm, r, phi ** 2) / np.sum(phi ** 2 * vol))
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
                    "gamma_lat": gl, "degeneracy": 2 if l == 0 else 4, "r_um": r, "I": I,
                    "_phi": (r, np.sign(np.concatenate([jn(l, u * r[r <= D / 2] / (D / 2)), np.full(int((r > D / 2).sum()), np.sign(jn(l, u)) or 1.0)])) * np.sqrt(I))}
            # cold-cavity lifetime of this lateral mode: its decay rate is the field-weighted mean of the core and
            # cladding stack rates (same first-order effective-frequency weighting as the threshold condition)
            rate = gw * rc + (1 - gw) * rcl
            mode["gamma_w"] = gw
            mode["tau_ps"] = float(1 / rate) if rate > 0 else float("inf")
            if th is not None:
                mode["gth"] = _mode_threshold(mc, th, gw, wim_cl)
            res["modes"].append(mode)
    if not res["modes"] and leaky:
        # a leaky LP01 needs room for its central lobe: k0 a sqrt(|n_core^2 - n_clad^2|) of about 5 or more
        d_need = 2 * 5.0 / (k0 * np.sqrt(abs(d_n2))) * 1e-3
        res["note"] += (f" At this diameter not even a leaky mode is held: the light spreads out of the aperture. "
                        f"A leaky LP<sub>01</sub> needs D of about {d_need:.3g} µm or more with this "
                        "Δn<sub>eff</sub>, or a stronger index step.")
    elif not res["modes"]:
        # LP01 has no cutoff, but for small V its decay constant w ~ 1.12 exp(-2/V^2) underflows: the mode is
        # spread over a region far larger than the aperture, i.e. no useful lateral confinement
        d_need = 2 * 1.0 / (k0 * np.sqrt(d_n2)) * 1e-3 * 2.0      # D at V = 2 (LP01 well confined)
        res["note"] = (f"The lateral index step is too weak to confine a mode at this diameter: V = {V:.3g}. "
                       "LP<sub>01</sub> has no cutoff in principle, but for V this small its field decays so slowly "
                       "outside the aperture that it spreads far beyond it, so no bound mode is shown. "
                       f"A well-confined LP<sub>01</sub> (V ≈ 2) needs D ≈ {d_need:.3g} µm with this Δn<sub>eff</sub>, "
                       "or a stronger index step (for example a thicker aperture layer or one nearer a field peak).")
    if res["modes"]:
        # Stage A treats gain and loss as first-order perturbations of the passive modes. When a mode lies
        # largely outside the aperture, gain guiding (gain only inside) and loss guiding (absorbing outside wells)
        # reshape it, and the first-order threshold is no longer reliable (full solver: Manual 16.7)
        m0 = res["modes"][0]
        g0, gc = m0.get("gth"), res.get("gth_core")
        if g0 is not None and gc and not np.isfinite(g0) and m0["gamma_lat"] < 0.1:
            warns.append(f"Only {100 * m0['gamma_lat']:.1f}% of {m0['name']}'s power is inside the aperture, so the "
                         "gain there cannot bring it to threshold in Stage A. In a real device the gain step itself "
                         "would pull the mode inward (gain guiding), which Stage A does not model, and the full solver "
                         "needs a Stage A threshold to start from. Treat this as a too-weak index step: use a larger "
                         "aperture or a stronger step.")
        if g0 is not None and gc and np.isfinite(g0) and g0 > 1.5 * gc:
            warns.append(f"The {m0['name']} threshold is {g0 / gc:.1f}× the core stack's ({100 * m0['gamma_lat']:.0f}% of "
                         "its power is inside the aperture). Gain guiding (gain only inside) and loss guiding "
                         "(absorbing wells outside) reshape such a mode, which Stage A treats only to first order, so "
                         "this threshold can be off by tens of percent. Use the full solver to check it.")
        l01 = res["modes"][0]["lambda"]
        for md in res["modes"]:
            md["dlambda_01"] = l01 - md["lambda"]
    if ap.get("full_solver") and res["modes"] and mesa and deep_strong:
        n_chk = int(ap.get("full_modes") or 4)
        touch = [m["name"] for m in res["modes"][:n_chk] if m.get("I_wall", 0.0) > 1e-3]
        if touch:
            warns.append("The mesa is etched past the active layer into a strong index step, and "
                         + ", ".join(touch) + (" reaches" if len(touch) == 1 else " reach")
                         + " its sidewall (|E|² there above 0.1% of the peak). The full solver is scalar: for such "
                         "pillars (benchmarked against Lalanne et al. 2004) its mode wavelengths hold but its loss and "
                         "photon lifetime do not (Q too high, increasingly so below ~4 µm). A mesa well outside the "
                         "mode (an aperture guiding it, sidewall in the dark) is unaffected.")
    if ap.get("full_solver") and res["modes"]:
        try:
            _full_solve(s, res, core_s, clad_s, a_nm, rings if (tapered or mesa) else [], Lt_um,
                        (Rm_nm, mr) if mesa else None, int(ap.get("full_modes") or 4), alpha_w, mc, warns)
        except Exception as e:                                            # Stage A results still stand
            warns.append(f"Full (edge-loss) solver failed: {e}")
    for md in res["modes"]:
        rate = md.pop("_leak_rate", 0.0)
        t0 = md.get("tau_ps")
        if rate and t0 and np.isfinite(t0) and t0 > 0:
            if md.get("gth") is not None and np.isfinite(md["gth"]):
                md["gth"] = float(md["gth"] * (1 + rate * t0))             # threshold scales with the total loss rate
            md["tau_ps"] = float(1 / (1 / t0 + rate))
    rough = roughness_of(s) if mesa else None
    if rough:
        sg, lcr = rough
        for md in res["modes"]:
            if "_lat_wall" not in md:
                continue
            rate = sidewall_rate(sg, lcr, md["lambda"], Rm_nm, md["_lat_wall"], mr["_rough_z"], mr["n_fill"])
            ng = res.get("ng_core") or 3.5
            md["alpha_rough"] = float(rate * ng / C_NM_PS * 1e7)                       # 1/ps -> cm^-1
            for tk, gk in (("tau_ps", "gth"), ("tau_full_ps", "gth_full")):
                t0 = md.get(tk)
                if t0 and np.isfinite(t0) and t0 > 0:
                    if md.get(gk) is not None and np.isfinite(md[gk]):
                        md[gk] = float(md[gk] * (1 + rate * t0))       # threshold gain scales with the total loss rate
                    md[tk] = float(1 / (1 / t0 + rate))
        res["mesa"]["roughness"] = {"sigma_nm": sg, "lc_nm": lcr, "n_radiated": max(mr["n_fill"], 1.0)}
    if mesa:
        res["mesa"].pop("_rough_z", None)
    for md in res["modes"]:
        md.pop("_phi", None)
        md.pop("_lat_wall", None)
    if diameters and leaky and len(diameters) > 24:
        # leaky solves are dense complex eigenproblems: 24 diameters draw the smooth curves well enough
        diameters = [diameters[int(round(i))] for i in np.linspace(0, len(diameters) - 1, 24)]
    if diameters:
        names = list(curve_names or []) or [m["name"] for m in res["modes"][:8]] or ["LP01"]
        curves = {n: [] for n in names}
        for Dk in diameters:
            if mesa and float(Dk) * 1e3 / 2 + Lt_um * 1e3 >= Rm_nm - 1e-6:
                got = {}
            elif mesa:
                ak = float(Dk) * 1e3 / 2
                rk = [(g["r1_nm"] - a_nm + ak, g["N"], g["lam"]) for g in rings]
                got = {f"LP{l}{m}": lm for (l, m, lm, *_) in _mesa_modes(ak, Lt_um * 1e3, rk, lc, lcl, Nc, Ncl, Rm_nm,
                                                                       mr["d_eps"], len(names) + 4, vectors=False,
                                                                       coarse=3.0)}
            elif leaky:
                ak = float(Dk) * 1e3 / 2
                rk = [(g["r1_nm"] - a_nm + ak, g["N"], g["lam"]) for g in rings]
                need = {int(n[2:-1]) for n in names if n[:2] == "LP" and n[2:].isdigit()}
                got = {f"LP{l}{m}": lm.real for (l, m, lm, *_) in _leaky_modes(ak, Lt_um * 1e3, rk, lc, lcl, Nc, Ncl,
                                                                              200, coarse=3.0, ls=need)}
            elif tapered:                  # the taper keeps its length; its rings move out with the aperture edge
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


def _full_solve(s, res, core_s, clad_s, a_nm, rings, Lt_um, mesa, n_full, alpha_w, mc, warns):
    """Optional Stage B solve (eme.py) of the first n_full modes: wavelength, threshold and cold lifetime with the
    aperture's diffraction and scattering loss. Adds per mode lambda_full, gth_full, tau_full_ps, alpha_edge."""
    import time
    from . import eme
    t0 = time.time()
    a_um, lam = a_nm * 1e-3, s.design_wavelength
    zones = [(a_nm, laser.Model(core_s))]
    if rings:
        for k, g in enumerate(rings):
            rm = 0.5 * (g["r0_nm"] + g["r1_nm"]) * 1e-3

            def g_of(L, rm=rm):
                t = taper_of(L)
                return taper_fraction(t[1], (rm - a_um) / t[0]) if t else 1.0
            sk = local_structure(s, g_of)
            if alpha_w:
                _add_well_alpha(sk, alpha_w)
            zones.append((g["r1_nm"], laser.Model(sk)))
    if mesa:
        Rm_nm, mr = mesa
        zones.append((Rm_nm, laser.Model(clad_s)))
        ms = (s.aperture or {}).get("mesa") or {}
        split, n_above = _flat_split(clad_s, float(ms.get("etch_depth_um")) * 1e3)
        fill = ms.get("fill") or {"material": "Air"}
        split.stack = [_replaced(L, fill, float(L.thickness)) if i < n_above else L for i, L in enumerate(split.stack)]
        zones.append((np.inf, laser.Model(split)))
        r_out = Rm_nm
    else:
        zones.append((np.inf, laser.Model(clad_s)))
        r_out = a_nm + Lt_um * 1e3
    if s.roughness and s.roughness.get("enabled"):
        warns.append("The full solver does not include interface roughness (the 1D and Stage A results do).")
    # lateral domain and basis size (convergence studied in tests/test_aperture.py): the domain reaches 6 µm (or
    # 60%) beyond the outermost lateral feature; cells of 18 nm; basis up to kt = 1.5 k0 n_max (benchmark D = 2-8 µm: within 0.6% of 2.8 k0 n_max)
    nmax = max(float(np.max(np.real(np.concatenate([np.atleast_1d(x) for x in m.indices(lam)])))) for _, m in zones)
    # the weakest-guided of the solved modes must have decayed well before the absorbing layer
    r99 = 0.0
    for md in res["modes"][:n_full]:
        rr, I = np.asarray(md["r_um"]) * 1e3, np.asarray(md["I"])
        cum = np.cumsum(I * rr)
        if cum[-1] > 0:
            r99 = max(r99, float(rr[min(np.searchsorted(cum, 0.999 * cum[-1]), len(rr) - 1)]))
    R = max(r_out + 6000.0, 1.6 * r_out, 1.3 * r99 + 2000.0)
    cells = int(min(max(np.ceil(1.25 * R / 18.0), 300), 1400))
    nb = int(min(max(np.ceil(1.5 * (2 * np.pi / lam) * nmax * R / np.pi), 80), min(420, cells - 20)))
    th_ok = res.get("gth_core") is not None
    bases, cavs, out = {}, {}, []
    for md in res["modes"][:n_full]:
        l = md["l"]
        if l not in bases:
            bases[l] = eme.LateralBasis(l, R, cells=cells, n_modes=nb)
            cavs[l] = eme.Cavity(zones, l, bases[l]) if th_ok else None
        B, cav = bases[l], cavs[l]
        rr, ph = md["_phi"]
        tgt = B.coeffs(np.interp(B.r_phys * 1e-3, rr, ph, right=0.0).astype(complex))
        if cav is None:
            break
        g0 = md.get("gth") if md.get("gth") and np.isfinite(md["gth"]) else None
        seeds = [g0]
        if g0 is not None and md.get("_leak_rate") and md.get("tau_ps"):
            # a leaky mode: start from Stage A's leakage estimate (an overestimate), then from no leakage at all
            gl = g0 * (1 + md["_leak_rate"] * md["tau_ps"])
            seeds = [gl, float(np.sqrt(gl * g0)), g0]
        if g0 is None:                         # Stage A found no reachable threshold: nothing to start from
            warns.append(f"Full solver: {md['name']} skipped, because Stage A finds no reachable threshold for it "
                         "to start from (too little of the mode overlaps the gain inside the aperture).")
            continue
        mw = 0.5 if md.get("leaky") else 0.05
        err = None
        for gs in seeds:
            try:
                lam_f, g_f, it = eme.solve_mode(cav, md["lambda"], gs, tgt, mu_weight=mw)
                err = None
                break
            except ValueError as e:
                err = e
        if err is not None:
            warns.append(f"Full solver: {md['name']} {err}.")
            continue
        tau = eme.cold_lifetime(cav, lam_f, tgt, mu_weight=mw)
        md["lambda_full"], md["gth_full"], md["tau_full_ps"] = lam_f, g_f, tau
        if tau and md.get("tau_ps") and np.isfinite(md["tau_ps"]):
            ng = res.get("ng_core") or 3.5
            md["alpha_edge"] = float((1 / tau - 1 / md["tau_ps"]) * ng / C_NM_PS * 1e7)    # 1/ps -> cm^-1
        out.append(md["name"])
    res["full"] = {"modes": out, "R_um": R * 1e-3, "basis": nb, "cells": cells, "seconds": time.time() - t0}


C_NM_PS = 2.99792458e5


def _mode_threshold(mc, th, gw, wim_cl):
    """Gain g in the core wells at which Gamma_w Im w_core(g) + (1 - Gamma_w) Im w_clad = 0 (secant)."""
    if gw >= 1 - 1e-15:
        return float(th.gain)
    if gw < 0.05:          # a mode almost entirely outside the aperture (e.g. held only by a mesa wall): the
        return float("inf")  # pumped core cannot bring it to threshold within any useful gain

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
        if not np.isfinite(g1) or g1 > 50 * float(th.gain) + 1e5:
            return float("inf")
        if abs(g1 - g0) < 1e-10 * max(abs(g1), 1.0):
            break
    return float(g1)
