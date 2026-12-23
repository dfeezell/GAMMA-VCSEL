"""External-cavity surface-emitting lasers (VECSELs): chip optics, cavity and threshold.

Self-contained module. It uses the transfer-matrix functions in ``tmm.py``, the
material models and ``abcd.py`` as libraries and changes none of them; the 1D
VCSEL and aperture solvers never call it.

Design data (``Structure.vecsel``)
----------------------------------
::

    {"chip": {<a design: design_wavelength, temperature, top, substrate, stack>},
     "layout": "linear" | "v_end" | "v_fold" | "membrane",
     "cavity": {"L1_mm", "L2_mm", "angle_deg",
                "m1": {"R_mm", "R_pct"}, "m2": {"R_mm", "R_pct"}},
     "pump": {"shape": "tophat" | "gaussian", "radius_um", "outside_alpha_cm"},
     "loss_pct": single-pass intracavity loss (%),
     "spectrum": gain spectrum as in gain.spectral_factor (optional),
     "window_nm": half-width of the wavelength search (default 25)}

The chip is an ordinary layer stack written top (cavity side) to bottom: ``top``
is the medium the beam arrives from (air, or nothing when a spreader is the first
layer) and ``substrate`` is the back side (a heat sink or metal for a DBR chip,
air for a membrane).  Layers thicker than ``INCOHERENT_NM`` (heat spreaders) are
treated incoherently: their faces add Fresnel reflections and their bulk adds
absorption, but no thin-film fringes.

Mirrors by layout (the chip is always "chip"):
  linear   : chip | L1 | m1 (output coupler)
  v_end    : chip | L1 | m1 (fold, at angle) | L2 | m2 (end)
  v_fold   : m1 (end) | L1 | chip (fold, at angle) | L2 | m2 (end)
  membrane : m1 | L1 | chip (transmitted) | L2 | m2

Threshold
---------
External cavities are millimetres long, so a longitudinal mode lies within a few
GHz of any wavelength and only the amplitude condition matters:
``prod(R_mirror^passes) * chip^passes * (1 - loss)^2 = 1`` with chip = R_chip
(reflective chips) or T_chip (membrane).  The gain enters the wells of the chip
stack through the transfer matrix, so the standing wave and the microcavity are
included exactly.  The lateral overlap of each transverse mode with the pump spot,
Gamma_xy, sets the gain the mode sees: g_eff = Gamma_xy g - (1 - Gamma_xy) alpha_out.
Known simplifications: a fold chip is solved at normal incidence (the angle only
shortens the layers' phase by cos theta inside, a few-degree effect); a membrane's
own weak reflection does not feed back into the threshold (it is reported).
"""
from __future__ import annotations

import math

import numpy as np

from . import abcd, tmm, gain as _gain
from .structure import Structure

INCOHERENT_NM = 20000.0          # layers thicker than 20 um are treated incoherently
LAYOUTS = ("linear", "v_end", "v_fold", "membrane")
C_NM_PER_PS = 299792.458


# ----------------------------------------------------------------------------------------------- chip
def chip_structure(v):
    chip = (v or {}).get("chip") or {}
    if not chip.get("stack"):
        raise ValueError("The VECSEL chip has no layers yet.")
    d = {"name": chip.get("name", "VECSEL chip"), "design_wavelength": chip.get("design_wavelength", 1000.0),
         "temperature": chip.get("temperature", 23.0), "stack": chip["stack"],
         "top": chip.get("top") or {"name": "Air", "material": "Air", "thickness": 0, "thickness_unit": "nm"},
         "substrate": chip.get("substrate") or {"name": "Air", "material": "Air", "thickness": 0, "thickness_unit": "nm"}}
    st = Structure.from_dict(d)
    st.vecsel_coherent = bool((v or {}).get("coherent_spreaders"))     # option: thick layers coherent (fringes)
    return st


def _flat(st):
    fl = st.flatten()
    if not fl:
        raise ValueError("The VECSEL chip has no layers yet.")
    return fl


_CACHE = {}


def _indices(st, fl, lam, g_eff):
    """Complex index arrays of top medium, layers and back medium (gain in active layers).

    The zero-gain indices are cached per call site (threshold searches call this many times); gain is then
    added exactly as Layer.index does it: kappa -> kappa - g lambda / (4 pi)."""
    c = _CACHE.get("c")
    # the entry keeps references to st, fl and lam, so their ids cannot be reused while it is cached
    if c is None or c[0] is not st or c[1] is not fl or c[2].shape != lam.shape or not np.array_equal(c[2], lam):
        c = (st, fl, lam.copy(), st.top.index(lam), [f.layer.index(lam, 0.0) for f in fl], st.substrate.index(lam),
             [f.layer.is_active for f in fl])
        _CACHE["c"] = c
    top, n0, sub, act = c[3:]
    if np.all(np.asarray(g_eff) == 0):
        return top, list(n0), sub
    dk = 1j * np.asarray(g_eff, float) * 1e-7 * lam / (4 * np.pi)
    return top, [n - dk if a else n for n, a in zip(n0, act)], sub


def _blocks(fl, coherent=False):
    """Split the flat layer list at incoherent layers.  Returns a list of
    ("coh", [i...]) and ("inc", i) entries in top-to-bottom order.  coherent=True: one coherent block."""
    out, cur = [], []
    for i, f in enumerate(fl):
        if f.thickness_nm > INCOHERENT_NM and not coherent:
            out.append(("coh", cur)); cur = []
            out.append(("inc", i))
        else:
            cur.append(i)
    out.append(("coh", cur))
    return out


def _coh_powers(n_above, n_list, d_list, n_below, lam):
    """Power R, T from above and below of a coherent block between two media."""
    nl = [n_above] + n_list + [n_below]
    _, _, Rf, Tf = tmm.reflection_from_top(nl, d_list, lam)
    _, _, Rb, Tb = tmm.reflection_from_bottom(nl, d_list, lam)
    return Rf, Tf, Rb, Tb


def _power_matrix(Rf, Tf, Rb, Tb):
    """Incoherent intensity transfer matrix [I+, I-](above) = P [I+, I-](below)."""
    return [[1 / Tf, -Rb / Tf], [Rf / Tf, (Tf * Tb - Rf * Rb) / Tf]]


def _mul(A, B):
    return [[A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
            [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]]]


def chip_powers(st, lam, g_eff=0.0, fl=None, back=True):
    """Power reflectance from the cavity side (R_top), from the back (R_back) and transmission T
    of the whole chip, with material gain g_eff (cm^-1, may be an array like lam) in the active layers.
    back=False skips R_back (returned as None) when the chip has no thick incoherent layer."""
    lam = np.atleast_1d(np.asarray(lam, float))
    fl = fl or _flat(st)
    top, ns, sub = _indices(st, fl, lam, g_eff)
    blocks = _blocks(fl, getattr(st, "vecsel_coherent", False))
    if len(blocks) == 1 and not back:                # no thick layers: a single coherent stack
        nl = [top] + ns + [sub]
        _, _, Rf, Tf = tmm.reflection_from_top(nl, [f.thickness_nm for f in fl], lam)
        return np.real(Rf), np.real(Tf), None
    P = None
    above = top
    for k, (kind, item) in enumerate(blocks):
        if kind == "coh":
            # the medium below this block: next incoherent layer or the back medium
            below = ns[blocks[k + 1][1]] if k + 1 < len(blocks) else sub
            n_list = [ns[i] for i in item]
            d_list = [fl[i].thickness_nm for i in item]
            M = _power_matrix(*_coh_powers(above, n_list, d_list, below, lam))
        else:
            i = item
            a = 4 * np.pi * np.imag(ns[i]) / lam * fl[i].thickness_nm       # power attenuation exponent
            M = [[np.exp(a), 0 * lam], [0 * lam, np.exp(-a)]]
            above = ns[i]
        P = M if P is None else _mul(P, M)
    R_top = P[1][0] / P[0][0]
    T = 1 / P[0][0]
    R_back = -P[0][1] / P[0][0]
    return np.real(R_top), np.real(T), np.real(R_back)


def _active_block(fl, coherent=False):
    blocks = _blocks(fl, coherent)
    for k, (kind, item) in enumerate(blocks):
        if kind == "coh" and any(fl[i].layer.is_active for i in item):
            return k, item, blocks
    return None, [], blocks


def chip_field(st, lam_nm, g_eff=0.0, points=1600):
    """|E|^2 and real index across the coherent block that holds the wells, for light incident from the
    cavity side with unit intensity in the medium just above the block (standing wave included)."""
    fl = _flat(st)
    lam = np.array([float(lam_nm)])
    top, ns, sub = _indices(st, fl, lam, g_eff)
    k, item, blocks = _active_block(fl, getattr(st, "vecsel_coherent", False))
    if k is None:
        item = blocks[0][1] if blocks[0][0] == "coh" else []
        k = 0
    above = top if k == 0 else ns[blocks[k - 1][1]]
    below = ns[blocks[k + 1][1]] if k + 1 < len(blocks) else sub
    n_list = [above] + [ns[i] for i in item] + [below]
    d_list = [fl[i].thickness_nm for i in item]
    tops = tmm.fields_up(n_list, d_list, lam, (np.ones(1, complex), below * np.ones(1, complex)))
    A0, _ = tmm.amplitudes(*tops[0], n_list[0])
    scale = 1.0 / A0
    # thick layers (coherent heat spreaders) are solved but not drawn: thousands of fringes would alias the plot
    total = sum(d for d in d_list if d <= INCOHERENT_NM) or 1.0
    z_all, E2, nr = [], [], []
    z0 = 0.0
    for j, i in enumerate(item, start=1):
        if d_list[j - 1] > INCOHERENT_NM:
            continue
        E, H = tops[j]
        A, B = tmm.amplitudes(E, H, n_list[j])
        d = d_list[j - 1]
        m = max(12, int(points * d / total))
        u = np.linspace(0, d, m)
        kz = 2 * np.pi * n_list[j][0] / lam[0]
        Ez = (A[0] * np.exp(1j * kz * u) + B[0] * np.exp(-1j * kz * u)) * scale[0]
        z_all.append(z0 + u); E2.append(np.abs(Ez) ** 2); nr.append(np.full(m, np.real(n_list[j][0])))
        z0 += d
    if not item:
        return {"z_nm": [], "E2": [], "n": [], "layers": []}
    layers = [{"name": fl[i].path, "d_nm": fl[i].thickness_nm, "active": fl[i].layer.is_active,
               "shown": fl[i].thickness_nm <= INCOHERENT_NM} for i in item]
    return {"z_nm": np.concatenate(z_all), "E2": np.concatenate(E2), "n": np.concatenate(nr), "layers": layers}


def chip_phase_gdd(st, lam, fl=None):
    """Reflection phase and group-delay dispersion (fs^2) of the coherent block that holds the wells,
    seen from the medium above it, at zero gain.  Only meaningful for reflective chips."""
    fl = fl or _flat(st)
    lam = np.asarray(lam, float)
    top, ns, sub = _indices(st, fl, lam, 0.0)
    k, item, blocks = _active_block(fl, getattr(st, "vecsel_coherent", False))
    if k is None:
        return None
    above = top if k == 0 else ns[blocks[k - 1][1]]
    below = ns[blocks[k + 1][1]] if k + 1 < len(blocks) else sub
    nl = [above] + [ns[i] for i in item] + [below]
    r, _, _, _ = tmm.reflection_from_top(nl, [fl[i].thickness_nm for i in item], lam)
    phi = np.unwrap(np.angle(r))
    w = 2 * np.pi * C_NM_PER_PS / lam * 1e-3            # rad/fs
    o = np.argsort(w)
    ws, ps = w[o], phi[o]
    d1 = np.gradient(ps, ws)
    d2 = np.gradient(d1, ws)
    gdd = np.empty_like(d2); gdd[o] = d2                 # fs^2 (exp(-i w t): GDD = d^2 phi / d w^2)
    gd = np.empty_like(d1); gd[o] = d1
    return {"phase_rad": phi, "group_delay_fs": gd, "gdd_fs2": gdd}


def well_thickness_nm(fl):
    return float(sum(f.thickness_nm for f in fl if f.layer.is_active))


# --------------------------------------------------------------------------------------------- cavity
def _mirror(m, angle=0.0):
    m = m or {}
    R = m.get("R_mm")
    R = None if R in (None, "", 0) else float(R)
    return {"type": "mirror", "R_mm": R, "angle_deg": angle, "R_pct": float(m.get("R_pct", 99.0))}


def _chip_slab(st, lam_nm):
    """Thick element standing for a membrane chip in the beam (reduced length and group length)."""
    fl = _flat(st)
    lam = np.array([float(lam_nm)])
    L = sum(f.thickness_nm for f in fl) * 1e-6
    red = sum(f.thickness_nm * 1e-6 / max(np.real(f.layer.index(lam))[0], 1e-6) for f in fl)
    opt = sum(f.thickness_nm * 1e-6 * np.real(f.layer.index(lam))[0] for f in fl)
    n = L / red if red > 0 else 1.0
    return {"type": "slab", "L_mm": L, "n": n, "n_g": opt / L if L > 0 else 1.0, "chip": True}


def cavity_elements(v, st):
    lay = v.get("layout", "linear")
    if lay not in LAYOUTS:
        raise ValueError(f"Unknown VECSEL layout {lay!r}.")
    c = v.get("cavity") or {}
    L1 = float(c.get("L1_mm", 50.0))
    L2 = float(c.get("L2_mm", 50.0))
    th = float(c.get("angle_deg", 0.0) or 0.0)
    chip = {"type": "mirror", "R_mm": None, "chip": True}
    if lay == "linear":
        return [chip, {"type": "space", "L_mm": L1}, _mirror(c.get("m1"))]
    if lay == "v_end":
        return [chip, {"type": "space", "L_mm": L1}, _mirror(c.get("m1"), th),
                {"type": "space", "L_mm": L2}, _mirror(c.get("m2"))]
    if lay == "v_fold":
        return [_mirror(c.get("m1")), {"type": "space", "L_mm": L1}, dict(chip, angle_deg=th),
                {"type": "space", "L_mm": L2}, _mirror(c.get("m2"))]
    return [_mirror(c.get("m1")), {"type": "space", "L_mm": L1}, _chip_slab(st, st.design_wavelength),
            {"type": "space", "L_mm": L2}, _mirror(c.get("m2"))]


def _passes(elements):
    """How many times per round trip the beam meets each element (ends once, inner ones twice)."""
    n = len(elements)
    return [1 if i in (0, n - 1) else 2 for i in range(n)]


def _mirror_names(lay):
    return {"linear": ["chip", "", "output coupler"],
            "v_end": ["chip", "", "fold mirror", "", "end mirror"],
            "v_fold": ["end mirror 1", "", "chip", "", "end mirror 2"],
            "membrane": ["mirror 1", "", "chip", "", "mirror 2"]}[lay]


# ------------------------------------------------------------------------------------------ threshold
def _ln_chip(st, fl, lam, g_eff, transmissive):
    R, T, _ = chip_powers(st, lam, g_eff, fl, back=False)
    x = T if transmissive else R
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log(np.where(x > 0, x, np.nan))


def threshold_gain(st, lam, ln_ext, chip_passes, transmissive, g_hi=2e5, fl=None):
    """Smallest effective well gain g_eff (cm^-1) with round-trip power gain 1 at each wavelength:
    chip_passes * ln(chip(g)) + ln_ext = 0.  NaN where it is not reached below g_hi."""
    fl = fl or _flat(st)
    lam = np.atleast_1d(np.asarray(lam, float))
    f = lambda g: chip_passes * _ln_chip(st, fl, lam, g, transmissive) + ln_ext
    lo = np.full(lam.shape, -2e4)
    hi = np.full(lam.shape, g_hi)
    flo, fhi = f(lo), f(hi)
    ok = np.isfinite(flo) & np.isfinite(fhi) & (flo < 0) & (fhi > 0)
    for _ in range(46):                              # bracket 2.2e5 cm^-1 -> below 1e-8 cm^-1
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        up = np.isfinite(fm) & (fm > 0)
        hi = np.where(up, mid, hi)
        lo = np.where(up, lo, mid)
    g = 0.5 * (lo + hi)
    return np.where(ok, g, np.nan)


def _spectral(sp, lam):
    if not sp or sp.get("mode", "off") in ("off", "", None):
        return np.ones_like(lam)
    S = np.empty_like(lam)
    for i, l in enumerate(lam):
        try:
            S[i], _ = _gain.spectral_factor(sp, float(l))
        except ValueError:
            S[i] = np.nan
    return S


def analyze(design, options=None):
    """Everything the VECSEL tab shows, as a JSON-friendly dict."""
    options = options or {}
    v = design.get("vecsel") if isinstance(design, dict) else design.vecsel
    v = v or {}
    st = chip_structure(v)
    fl = _flat(st)
    lam0 = float(st.design_wavelength)
    lay = v.get("layout", "linear")
    transmissive = lay == "membrane"
    warnings = []
    d_w = well_thickness_nm(fl)
    if d_w <= 0:
        warnings.append("No layer of the chip is marked active, so there is no gain region.")

    # ---- chip spectra
    win = float(v.get("window_nm", 25.0) or 25.0)
    npts = int(options.get("points", 801))
    if st.vecsel_coherent:                   # resolve the fringes of thick coherent layers (>= 10 points per fringe)
        nd = max([np.real(f.layer.index(np.array([lam0])))[0] * f.thickness_nm for f in fl if f.thickness_nm > INCOHERENT_NM] or [0])
        if nd > 0:
            npts = max(npts, min(20001, int(np.ceil(2 * win / (lam0 ** 2 / (2 * nd) / 10))) + 1))
    lam = np.linspace(lam0 - win, lam0 + win, npts)
    R0, T0, Rb0 = chip_powers(st, lam, 0.0, fl)
    dg = 10.0
    Rp, Tp, _ = chip_powers(st, lam, dg, fl, back=False)
    Rm, Tm, _ = chip_powers(st, lam, -dg, fl, back=False)
    with np.errstate(divide="ignore", invalid="ignore"):
        if transmissive:
            l_eff = (np.log(Tp) - np.log(Tm)) / (2 * dg)            # cm, single pass
            passes_chip = 1
        else:
            l_eff = (np.log(Rp) - np.log(Rm)) / (2 * dg)            # cm, double pass
            passes_chip = 2
        gam_z = l_eff / (passes_chip * d_w * 1e-7) if d_w > 0 else np.full_like(lam, np.nan)
    if transmissive and np.nanmax(T0) < 0.05:
        warnings.append(f"The chip transmits at most {100 * np.nanmax(T0):.2g} % unpumped: the membrane layout needs a chip "
                        "without a Bragg mirror and with a transparent back side (air or a heat spreader).")
    gdd = None if transmissive else chip_phase_gdd(st, lam, fl)
    i0 = int(np.argmin(abs(lam - lam0)))
    k_res = int(np.nanargmax(gam_z)) if np.any(np.isfinite(gam_z)) else i0
    chip = {"lam_nm": lam, "R": R0, "T": T0, "R_back": Rb0, "l_eff_um": l_eff * 1e4, "gamma_z": gam_z,
            "well_nm": d_w, "res_nm": float(lam[k_res]), "gamma_z_design": float(gam_z[i0]),
            "gamma_z_res": float(gam_z[k_res])}
    if gdd:
        chip.update({"gdd_fs2": gdd["gdd_fs2"], "group_delay_fs": gdd["group_delay_fs"],
                     "gdd_design_fs2": float(gdd["gdd_fs2"][i0])})

    # ---- cavity optics
    els = cavity_elements(v, st)
    names = _mirror_names(lay)
    cav = abcd.solve_cavity(els, lam0, transverse_orders=int(options.get("orders", 3)))
    ichip = next(i for i, e in enumerate(els) if e.get("chip"))
    cav["names"] = names
    cav["chip_index"] = ichip
    if not cav["stable"]:
        warnings.append("The cavity is not stable in "
                        + " and ".join(p for p in abcd.PLANES if not cav["planes"][p]["stable"])
                        + " plane; change a length or a radius of curvature.")

    # ---- external losses per round trip
    passes = _passes(els)
    ln_ext = 0.0
    mirrors = []
    for i, e in enumerate(els):
        if e["type"] == "mirror" and not e.get("chip"):
            Rm_ = e["R_pct"] / 100.0
            if not 0 < Rm_ <= 1:
                raise ValueError(f"The reflectance of the {names[i]} must be between 0 and 100 %.")
            ln_ext += passes[i] * math.log(Rm_)
            mirrors.append({"name": names[i], "index": i, "R_pct": e["R_pct"], "passes": passes[i],
                            "ln_loss": -passes[i] * math.log(Rm_)})
    loss = float(v.get("loss_pct", 0.0) or 0.0) / 100.0
    if not 0 <= loss < 1:
        raise ValueError("The intracavity loss must be between 0 and 100 %.")
    ln_int = 2 * math.log(1 - loss) if loss > 0 else 0.0
    ln_ext_tot = ln_ext + ln_int
    chip_passes = passes[ichip]          # reflections off a DBR chip, or transmissions through a membrane

    # ---- threshold vs wavelength (effective well gain, then per transverse mode)
    g_eff = threshold_gain(st, lam, ln_ext_tot, chip_passes, transmissive, fl=fl)
    S = _spectral(v.get("spectrum"), lam)
    with np.errstate(divide="ignore", invalid="ignore"):
        g_peak = np.where(S > 0, g_eff / S, np.nan)
    pump = v.get("pump") or {}
    a = float(pump.get("radius_um", 0) or 0)
    a_out = float(pump.get("outside_alpha_cm", 0) or 0)
    shape = pump.get("shape", "tophat")
    sp_t = cav["planes"]["tangential"]["spots"][ichip]["w_um"] if cav["stable"] else float("nan")
    sp_s = cav["planes"]["sagittal"]["spots"][ichip]["w_um"] if cav["stable"] else float("nan")
    th = {"lam_nm": lam, "g_eff_cm": g_eff, "g_peak_cm": g_peak}
    if np.any(np.isfinite(g_peak)):
        k = int(np.nanargmin(g_peak))
        th.update({"lasing_nm": float(lam[k]), "g_eff_th_cm": float(g_eff[k]), "g_peak_th_cm": float(g_peak[k]),
                   "S": float(S[k])})
        if k in (0, len(lam) - 1):
            warnings.append("The lowest threshold is at the edge of the wavelength window; widen the window.")
    else:
        warnings.append("No threshold is reached: the chip cannot overcome the cavity losses with any gain.")
    # round-trip time and cold-cavity photon lifetime (chip at zero gain)
    T_rt_ps = 2 * cav["L_opt_mm"] * 1e6 / C_NM_PER_PS
    ln_rt0 = chip_passes * _ln_chip(st, fl, np.array([lam0]), 0.0, transmissive)[0] + ln_ext_tot
    tau_ps = T_rt_ps / -ln_rt0 if ln_rt0 < 0 else float("nan")
    modes = []
    if cav["stable"] and a > 0 and "g_peak_th_cm" in th:
        for m in cav["modes"]:
            p, q = m["p"], m["q"]
            G = abcd.pump_overlap(sp_t, a, shape, p, q, w_y_um=sp_s)
            need = (th["g_peak_th_cm"] + (1 - G) * a_out) / G if G > 0 else float("nan")
            modes.append(dict(m, gamma_xy=G, g_th_cm=need))
        if a < sp_t or a < sp_s:
            warnings.append("The pump spot is smaller than the fundamental mode on the chip; the mode sees "
                            "unpumped wells.")
    elif a <= 0:
        warnings.append("Enter a pump-spot radius to get the threshold of each transverse mode.")
    out = {"layout": lay, "chip": chip, "cavity": cav, "mirrors": mirrors, "threshold": th, "modes": modes,
           "spot_chip_um": {"tangential": sp_t, "sagittal": sp_s}, "pump_radius_um": a,
           "ln_loss_rt": -ln_ext_tot, "round_trip_ps": T_rt_ps, "tau_p_ps": tau_ps, "warnings": warnings}
    return out
