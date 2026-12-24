"""Optional gain model: threshold current density/current and first-order modulation estimates.

Everything here is a post-processing step on a finished threshold analysis. The optical solver is unchanged:
it gives the threshold material gain g_th of the active layers (all wells equal), the longitudinal confinement
factor Gamma and the photon lifetime tau_p. A gain curve for ONE quantum well then converts g_th into carrier
density and current density.

Gain curves follow Coldren, Corzine & Masanovic, "Diode Lasers and Photonic Integrated Circuits", 2nd ed.
(Wiley 2012), Sec. 4.6, Tables 4.4 (gain vs carrier density) and 4.5 (gain vs current density):

    g(N) = g0N ln[(N + Ns)/(Ntr + Ns)]        N = (Ntr + Ns) exp(g/g0N) - Ns        dg/dN = g0N/(N + Ns)
    g(J) = g0J ln[(J + Js)/(Jtr + Js)]        J = (Jtr + Js) exp(g/g0J) - Js

The three-parameter fit is used where the book gives one; otherwise the two-parameter fit (Ns = 0 or Js = 0).
With Nw identical, equally pumped wells each well needs g_th and carries J_w. Following Coldren, J = eta_i I / A is
the current density reaching the active region, so J_th = Nw J_w and I_th = J_th A / eta_i.

Small-signal modulation follows Coldren Ch. 5 (Eqs. 5.51-5.53 and Fig. 5.4), with the photon density from the
above-threshold steady state, Np = eta_i (I - I_th)/(q v_g g_th V), and gain compression a = a0/(1 + eps Np):

    w_R^2 = v_g a Np / tau_p,     K = 4 pi^2 (tau_p + eps/(v_g a0)),     gamma = K f_R^2 + gamma_0
    w_P^2 = w_R^2 [1 - (gamma/w_R)^2 / 2],    w_3dB^2 = w_P^2 + sqrt(w_P^4 + w_R^4)

v_g is taken as 1/(Gamma g_th tau_p), the group velocity that makes the solver's own rate identity exact.
These are intrinsic, first-order numbers: no self-heating, transport, parasitics or spatial hole burning.
"""
import math

Q = 1.602176634e-19          # C

REF_COLDREN = ("L. A. Coldren, S. W. Corzine, M. L. Masanovic, Diode Lasers and Photonic Integrated Circuits, "
               "2nd ed., Wiley (2012), Sec. 4.6, Tables 4.4 and 4.5")

# Units: N in 1e18 cm^-3, J in A/cm^2, g0 in cm^-1. Each fit is (Ntr, Ns, g0) / (Jtr, Js, g0); Ns/Js = 0 for a
# two-parameter fit. "J" is the fit used by default, "J_alt" an alternative (radiative current only).
LIBRARY = {
    "ingaas_gaas_80A": dict(
        label="In0.2Ga0.8As/GaAs 80 Å QW (≈980 nm)", system="GaAs", well_nm=8.0, wavelength_nm=980,
        N=(1.8, -0.4, 1800), N2=(1.8, 2100),
        J=(50, -10, 1100), J_kind="radiative + barrier + Auger (C = 3.5e-30 cm^6/s, 100 Å barriers)",
        J_alt=(50, 0, 1440), J_alt_kind="radiative only",
        ref=REF_COLDREN, note="Coldren Table 5.1 uses this well for its worked VCSEL example."),
    "gaas_algaas_80A": dict(
        label="GaAs/Al0.2Ga0.8As 80 Å QW (≈850 nm)", system="GaAs", well_nm=8.0, wavelength_nm=850,
        N=(2.6, 1.1, 3000), N2=(2.6, 2400),
        J=(110, 50, 1600), J_kind="radiative + barrier + Auger (C = 3.5e-30 cm^6/s, 100 Å barriers)",
        J_alt=(105, 70, 2000), J_alt_kind="radiative only",
        ref=REF_COLDREN, note=""),
    "gaas_bulk": dict(
        label="Bulk GaAs (current per area for 80 Å)", system="GaAs", well_nm=8.0, wavelength_nm=870,
        N=(1.85, 6, 4200), N2=(1.85, 1500),
        J=(80, 140, 1400), J_kind="radiative + barrier + Auger (C = 3.5e-30 cm^6/s, 100 Å barriers)",
        J_alt=(75, 200, 1800), J_alt_kind="radiative only",
        ref=REF_COLDREN, note="Bulk active region; the current fit assumes an 80 Å thickness."),
    "ingaas_inp_30A_c1": dict(
        label="InGaAs 30 Å QW, +1% compressive (≈1550 nm, InP)", system="InP", well_nm=3.0, wavelength_nm=1550,
        N=(3.3, -0.8, 3400), N2=(3.3, 4000),
        J=(13, 2, 2800), J_kind="radiative only (add Auger with the N route and C)",
        ref=REF_COLDREN, note="Q1.08 barriers."),
    "ingaas_inp_60A_0": dict(
        label="InGaAs 60 Å QW, unstrained (≈1550 nm, InP)", system="InP", well_nm=6.0, wavelength_nm=1550,
        N=(2.2, 1.3, 2400), N2=(2.2, 1800),
        J=(17, 11, 1500), J_kind="radiative only (add Auger with the N route and C)",
        ref=REF_COLDREN, note="Q1.08 barriers."),
    "ingaas_inp_120A_t037": dict(
        label="InGaAs 120 Å QW, −0.37% tensile, TM gain (≈1550 nm, InP)", system="InP", well_nm=12.0, wavelength_nm=1550,
        N=(1.85, 0.6, 2100), N2=(1.85, 1800),
        J=(32, 18, 1400), J_kind="radiative only (add Auger with the N route and C)",
        ref=REF_COLDREN, tm=True,
        note="TM gain: light polarized normal to the well, which does not couple to a VCSEL's normal-incidence mode."),
    "ingaas_inp_150A_t1": dict(
        label="InGaAs 150 Å QW, −1% tensile, TM gain (≈1550 nm, InP)", system="InP", well_nm=15.0, wavelength_nm=1550,
        N=(1.7, 0.6, 2900), N2=(1.7, 2300),
        J=(35, 10, 1700), J_kind="radiative only (add Auger with the N route and C)",
        ref=REF_COLDREN, tm=True,
        note="TM gain: light polarized normal to the well, which does not couple to a VCSEL's normal-incidence mode."),
    "ingaas_bulk_inp": dict(
        label="Bulk In0.53Ga0.47As (current per area for 60 Å)", system="InP", well_nm=6.0, wavelength_nm=1650,
        N=(1.1, 5, 3000), N2=(1.1, 1000),
        J=(11, 30, 1000), J_kind="radiative only (add Auger with the N route and C)",
        ref=REF_COLDREN, note="Bulk active region; the current fit assumes a 60 Å thickness."),
    "ingaasp_65A": dict(
        label="InGaAsP/InGaAsP 65 Å QW (≈1550 nm, InP)", system="InP", well_nm=6.5, wavelength_nm=1550,
        N=None, N2=None,
        J=(44, 0, 1040), J_kind="measured fit (two-parameter)",
        ref=REF_COLDREN + "; data from J. W. Raring, PhD dissertation, UC Santa Barbara (2006)",
        note="No carrier-density fit, so no differential gain or modulation estimate."),
    "ingan_80A_farrell": dict(
        label="In0.10Ga0.90N 80 Å QW, m-plane (≈412 nm, GaN)", system="GaN", well_nm=8.0, wavelength_nm=412,
        N=None, N2=None,
        J=(200, 7033, 5400), J_kind="measured on ridge lasers (three-parameter), per well",
        ref="R. M. Farrell, D. A. Haeger, P. S. Hsu, K. Fujito, D. F. Feezell, S. P. DenBaars, "
            "J. S. Speck and S. Nakamura, Appl. Phys. Lett. 99, 171115 (2011), Eq. (2) and Fig. 2(b)",
        note="Nonpolar m-plane wells: do not use for c-plane InGaN wells, whose polarization fields give much less "
             "gain per unit current. Measured on AlGaN-cladding-free ridge lasers with three 8 nm In0.10Ga0.90N wells "
             "lasing at 410–415 nm. The paper's fit, Jtr = 600 A/cm², Js = 21 100 A/cm², g0 = 5400 cm⁻¹, is for the "
             "current reaching all three wells together (J = ηi I/A, ηi = 0.66); both current densities are divided "
             "by three here because this library stores J per well. No carrier-density fit, so no differential gain "
             "or modulation estimate."),
    "ingan_25A_farrell": dict(
        label="In0.15Ga0.85N 25 Å QW, m-plane (superseded, use the 80 Å entry)", system="GaN", well_nm=2.5, wavelength_nm=405,
        N=None, N2=(8.0, 2400),
        J=(900, 31000, 5403), J_kind="measured on ridge lasers (three-parameter)",
        ref=REF_COLDREN + "; current fit from R. M. Farrell, D. F. Feezell et al., m-plane InGaN/GaN laser diodes",
        superseded=("Superseded: this entry (copied from Coldren Table 4.5) does not match the original paper "
                    "(Farrell et al., Appl. Phys. Lett. 99, 171115, 2011): the device had three 80 Å In0.10Ga0.90N "
                    "wells, and the paper's current fit covers all three wells together. Used per well, it makes the "
                    "threshold of the paper's own laser about 4 times too high. Use 'In0.10Ga0.90N 80 Å QW, m-plane' "
                    "(ingan_80A_farrell) instead. Kept only so saved designs still open."),
        note="Superseded by ingan_80A_farrell; see the warning. Carrier-density fit two-parameter only."),
    "ingan_25A_ryu": dict(
        label="In0.15Ga0.85N 25 Å QW, c-plane (≈445 nm)", system="GaN", well_nm=2.5, wavelength_nm=445,
        N=None, N2=(8.0, 2400),
        J=(267, 0, 1200), J_kind="measured on ridge lasers (two-parameter)",
        ref=REF_COLDREN + "; current fit from H. Y. Ryu et al., Appl. Phys. Lett. 93, 011105 (2008)",
        note="Single In0.15Ga0.85N well, 445 nm. The paper's Jtr = 300 A/cm² is the current density at the contact "
             "(I/A) with ηi = 0.89; this library uses the current reaching the wells, so Jtr = 0.89 × 300 = 267 A/cm². "
             "Carrier-density fit two-parameter only."),
}


def catalog():
    out = []
    for k, e in LIBRARY.items():
        out.append({"key": k, **{kk: e.get(kk) for kk in ("label", "system", "well_nm", "wavelength_nm", "ref", "note",
                                                       "J_kind", "J_alt_kind", "superseded")},
                    "tm": bool(e.get("tm")), "N": e.get("N") or e.get("N2"), "J": e.get("J"), "J_alt": e.get("J_alt"),
                    "N_three": bool(e.get("N"))})
    return out


def _fit(t):
    """(Xtr, Xs, g0) or (Xtr, g0) -> (Xtr, Xs, g0)."""
    if t is None:
        return None
    t = tuple(float(v) for v in t)
    return t if len(t) == 3 else (t[0], 0.0, t[1])


def curve(spec):
    """Resolve a gain-curve spec into fits. spec: {"key": library key, "current": "J" | "J_alt"} or
    {"custom": {"N": [Ntr, Ns, g0N] | null, "J": [Jtr, Js, g0J] | null, "well_nm": .., "label": ..}}."""
    if spec.get("custom"):
        c = spec["custom"]
        N, J = _fit(c.get("N")), _fit(c.get("J"))
        if not N and not J:
            raise ValueError("A custom gain curve needs a carrier-density fit, a current-density fit, or both.")
        return {"label": c.get("label") or "Custom gain curve", "N": N, "J": J, "well_nm": c.get("well_nm"),
                "ref": c.get("ref") or "user defined", "tm": False, "J_kind": c.get("J_kind") or "user defined"}
    e = LIBRARY.get(spec.get("key"))
    if not e:
        raise ValueError(f"Unknown gain curve {spec.get('key')!r}.")
    alt = spec.get("current") == "J_alt" and e.get("J_alt")
    return {"label": e["label"], "N": _fit(e.get("N") or e.get("N2")), "J": _fit(e["J_alt"] if alt else e["J"]),
            "well_nm": e["well_nm"], "ref": e["ref"], "tm": bool(e.get("tm")),
            "J_kind": e["J_alt_kind"] if alt else e["J_kind"], "N_three": bool(e.get("N")),
            "superseded": e.get("superseded")}


def x_of_g(fit, g):
    """Invert g = g0 ln[(X + Xs)/(Xtr + Xs)]."""
    Xtr, Xs, g0 = fit
    return (Xtr + Xs) * math.exp(g / g0) - Xs


def g_of_x(fit, X):
    Xtr, Xs, g0 = fit
    return g0 * math.log((X + Xs) / (Xtr + Xs))


def threshold(g_th, n_wells, well_nm, cv, eta_i=0.8, diameter_um=None, area_um2=None, route="J", abc=None):
    """Threshold carrier density, current density and current for n_wells identical wells needing g_th each.

    route "J": J_th = Nw * J_w(g_th) from the current fit.
    route "N": N_th from the carrier fit, J_th = q Nw d (A N + B N^2 + C N^3) with abc = (A, B, C) in
               s^-1, cm^3/s, cm^6/s.
    J is Coldren's eta_i I / A (current reaching the wells); I_th = J_th A / eta_i."""
    if not (0 < eta_i <= 1):
        raise ValueError("The injection efficiency η_i must be between 0 and 1.")
    out = {"label": cv["label"], "ref": cv["ref"], "route": route, "eta_i": eta_i, "n_wells": int(n_wells),
           "well_nm": well_nm, "g_th": g_th, "warnings": []}
    if cv.get("superseded"):
        out["warnings"].append(cv["superseded"])
    if cv.get("tm"):
        out["warnings"].append("This curve is TM gain, which a VCSEL's normal-incidence mode cannot use.")
    if cv.get("well_nm") and well_nm and abs(well_nm - cv["well_nm"]) > 0.1 * cv["well_nm"]:
        out["warnings"].append(f"The design's wells are {well_nm:.3g} nm thick but the curve is for {cv['well_nm']:.3g} nm wells.")
    if g_th <= 0:
        out["warnings"].append("g_th ≤ 0: the wells are at or below transparency.")
    N = cv.get("N")
    if N:
        Nth = x_of_g(N, g_th) * 1e18                            # cm^-3
        out["N_th"] = Nth
        out["a"] = N[2] / ((Nth / 1e18 + N[1]) * 1e18)          # dg/dN, cm^2
        out["N_tr"] = N[0] * 1e18
    if route == "N":
        if not N:
            raise ValueError("This gain curve has no carrier-density fit, so the N route is not available.")
        A, B, C = (abc or (0.0, 0.0, 0.0))
        out["abc"] = [A, B, C]
        if not (A > 0 or B > 0 or C > 0):
            # without recombination coefficients N_th cannot be turned into a current: report N only
            out["warnings"].append("The g(N) route needs the recombination coefficients A, B and C to turn N_th "
                                   "into current; enter them (or use the g(J) route).")
            out["needs_abc"] = True
            return out
        d = well_nm * 1e-7
        Jw = Q * d * (A * Nth + B * Nth ** 2 + C * Nth ** 3)
        Jtr_w = Q * d * (A * N[0] * 1e18 + B * (N[0] * 1e18) ** 2 + C * (N[0] * 1e18) ** 3)
        out["abc"] = [A, B, C]
    else:
        J = cv.get("J")
        if not J:
            raise ValueError("This gain curve has no current-density fit; use the N route with A, B, C.")
        Jw, Jtr_w = x_of_g(J, g_th), J[0]
        out["dg_dJ"] = J[2] / (Jw + J[1])                       # per-well, cm^-1 / (A/cm^2)
        out["J_kind"] = cv.get("J_kind")
    # Coldren's convention: J = eta_i I / A is the current density that reaches the active region, so
    # J_th = Nw J_w and I_th = J_th A / eta_i; the terminal current density I/A is reported separately
    out["J_w"] = Jw
    out["J_tr"] = n_wells * Jtr_w
    out["J_th"] = n_wells * Jw
    out["J_th_terminal"] = out["J_th"] / eta_i
    if area_um2 is None and diameter_um:
        area_um2 = math.pi * diameter_um ** 2 / 4
    if area_um2:
        out["area_um2"] = area_um2
        out["I_tr_mA"] = out["J_tr"] * area_um2 * 1e-8 * 1e3 / eta_i
        out["I_th_mA"] = out["J_th"] * area_um2 * 1e-8 * 1e3 / eta_i
        out["V_active_cm3"] = n_wells * well_nm * 1e-7 * area_um2 * 1e-8
    return out


def modulation(th, gamma, tau_p_ps, g_th, I_mA, eps=1.5e-17, gamma0=0.0):
    """First-order intrinsic small-signal response at bias I (Coldren Ch. 5). th = threshold() result with
    N_th, a, I_th_mA and V_active_cm3. Returns f_R, gamma, K, f_3dB (GHz / ns) and D (GHz/sqrt(mA))."""
    if "a" not in th or "I_th_mA" not in th:
        raise ValueError("The modulation estimate needs a carrier-density gain fit and an aperture diameter.")
    tau_p = tau_p_ps * 1e-12
    vg = 1.0 / (gamma * g_th * tau_p)                          # cm/s
    a0, V, eta = th["a"], th["V_active_cm3"], th["eta_i"]
    Ith = th["I_th_mA"]
    K = 4 * math.pi ** 2 * (tau_p + eps / (vg * a0))           # s
    D = math.sqrt(eta * gamma * vg * a0 / (Q * V)) / (2 * math.pi) * math.sqrt(1e-3)   # Hz per sqrt(mA), eps = 0
    out = {"v_g": vg, "K_ns": K * 1e9, "D_GHz_per_sqrt_mA": D * 1e-9, "eps": eps, "gamma0_per_ns": gamma0 * 1e-9,
           "f3dB_max_GHz": 2 * math.sqrt(2) * math.pi / K * 1e-9, "I_mA": I_mA}
    if I_mA is None or I_mA <= Ith:
        return out
    Np = eta * (I_mA - Ith) * 1e-3 / (Q * vg * g_th * V)
    a = a0 / (1 + eps * Np)
    wR2 = vg * a * Np / tau_p
    fR = math.sqrt(wR2) / (2 * math.pi)
    gam = K * fR ** 2 + gamma0
    wP2 = wR2 * (1 - 0.5 * gam ** 2 / wR2)
    w3 = math.sqrt(wP2 + math.sqrt(wP2 ** 2 + wR2 ** 2))
    out.update({"N_p": Np, "a_eff": a, "f_R_GHz": fR * 1e-9, "gamma_per_ns": gam * 1e-9,
                "f_P_GHz": math.sqrt(max(wP2, 0.0)) / (2 * math.pi) * 1e-9, "f3dB_GHz": w3 / (2 * math.pi) * 1e-9})
    return out


def spectral_factor(sp, lam, temperature=None):
    """Gain at wavelength lam relative to the gain peak, S = g(lam)/g_peak, from structure.active_region["spectrum"]:
      {"mode": "off"}                                         S = 1 (mode on the gain peak)
      {"mode": "shape", "peak_nm", "fwhm_nm", "shape": "parabolic"|"lorentzian"}
      {"mode": "measured", "lam": [...], "g": [...]}          a measured spectrum, normalized to its maximum
    plus optional "dlam_dT" (nm/K) and "T_ref" (deg C): the spectrum shifts by dlam_dT (T - T_ref).
    The spectral shape is taken as fixed (independent of carrier density). Returns (S, info dict)."""
    import numpy as np
    sp = sp or {}
    mode = sp.get("mode", "off")
    if mode in ("off", None, ""):
        return 1.0, {"mode": "off"}
    shift = 0.0
    if sp.get("dlam_dT") not in (None, "") and temperature is not None:
        shift = float(sp["dlam_dT"]) * (float(temperature) - float(sp.get("T_ref", 23.0) or 23.0))
    if mode == "shape":
        lp, w = float(sp["peak_nm"]) + shift, float(sp["fwhm_nm"])
        if w <= 0:
            raise ValueError("The gain-spectrum FWHM must be positive.")
        u = 2 * (lam - lp) / w                                  # u = +-1 at half maximum
        S = 1 / (1 + u * u) if sp.get("shape") == "lorentzian" else 1 - 0.5 * u * u
        info = {"mode": mode, "peak_nm": lp, "fwhm_nm": w, "shape": sp.get("shape", "parabolic")}
    elif mode == "measured":
        L, G = np.asarray(sp["lam"], float) + shift, np.asarray(sp["g"], float)
        if len(L) < 3:
            raise ValueError("The measured gain spectrum needs at least three points.")
        o = np.argsort(L); L, G = L[o], G[o]
        k = int(np.argmax(G)); gp = G[k]
        if gp <= 0:
            raise ValueError("The measured gain spectrum has no positive gain.")
        if not L[0] <= lam <= L[-1]:
            raise ValueError(f"The lasing wavelength {lam:.2f} nm is outside the measured gain spectrum "
                             f"({L[0]:.1f}-{L[-1]:.1f} nm).")
        S = float(np.interp(lam, L, G)) / gp
        info = {"mode": mode, "peak_nm": float(L[k]), "g_peak_measured": float(gp), "lam_min": float(L[0]), "lam_max": float(L[-1])}
    else:
        raise ValueError(f"Unknown gain-spectrum mode {mode!r}.")
    info.update({"S": float(S), "detuning_nm": float(lam - info["peak_nm"]), "shift_nm": shift})
    if S <= 0:
        raise ValueError(f"The lasing mode ({lam:.2f} nm) is {lam - info['peak_nm']:+.1f} nm from the gain peak, "
                         "where this gain spectrum gives no gain.")
    return float(S), info


def well_current_function(cv, route, well_nm, abc):
    """J_w(g): current density per well (A/cm^2, reaching the well) at peak gain g of that well, or None when
    the route cannot give a current (no fit, or the g(N) route without A, B, C)."""
    if route == "N":
        N = cv.get("N")
        A, B, C = abc
        if not N or not (A > 0 or B > 0 or C > 0):
            return None
        d = well_nm * 1e-7

        def jw(g):
            n = x_of_g(N, g) * 1e18
            return Q * d * (A * n + B * n ** 2 + C * n ** 3)
        return jw
    J = cv.get("J")
    if not J:
        return None
    return lambda g: x_of_g(J, g)


def well_confinement_model(structure, analysis):
    """Confinement factor versus number of identical wells, to first order without re-solving the structure.

    The design's standing wave is kept; N_w wells of width d sit at the design's well pitch p, centered where the
    design's wells are centered (offset Delta from the nearest |E|^2 peak). Each well contributes in proportion to
    its local enhancement f_j = 1 + cos(2 beta z_j) sin(beta d)/(beta d) (Corzine et al.; Coldren App. 5), z_j its
    distance from the peak, beta = 2 pi n / lambda with n the mean index across the wells. The ratio
        Gamma(N_w) = Gamma_design * sum_{N_w} f_j / sum_{design} f_j
    is exact at the design's N_w. Not included: the longer cavity (extra barriers) and its resonance shift.
    Returns (gamma_of_n, info)."""
    import numpy as np
    flat = structure.flatten()
    z, acts = 0.0, []
    for k, f in enumerate(flat):
        if f.layer.is_active:
            acts.append((z + f.thickness_nm / 2, f.thickness_nm, k))
        z += f.thickness_nm
    nd = len(acts)
    cen = np.array([a[0] for a in acts])
    d = float(np.mean([a[1] for a in acts]))
    if nd > 1:
        pitch = float(np.mean(np.diff(np.sort(cen))))
    else:
        k = acts[0][2]
        nb = flat[k + 1].thickness_nm if k + 1 < len(flat) else (flat[k - 1].thickness_nm if k > 0 else 0.0)
        pitch = d + nb
    lam = analysis.wavelength
    prof = analysis.field
    zc = float(cen.mean())
    zz, e2, nn = np.asarray(prof.z), np.asarray(prof.E2), np.asarray(prof.n)
    span = [float(cen.min() - d / 2), float(cen.max() + d / 2)]
    if span[1] - span[0] < pitch:
        span = [zc - pitch / 2, zc + pitch / 2]
    sel = (zz >= span[0]) & (zz <= span[1])
    n_mean = float(np.mean(nn[sel])) if sel.any() else float(np.interp(zc, zz, nn))
    beta = 2 * np.pi * n_mean / lam
    # nearest |E|^2 maximum to the wells' center: within half a standing-wave period
    win = (zz >= zc - np.pi / (2 * beta)) & (zz <= zc + np.pi / (2 * beta))
    zpk = float(zz[win][np.argmax(e2[win])]) if win.any() else zc
    delta = zc - zpk
    sinc = np.sinc(beta * d / np.pi)

    def fsum(n):
        j = np.arange(n) - (n - 1) / 2
        zj = delta + j * pitch
        return float(np.sum(1 + np.cos(2 * beta * zj) * sinc))
    ref = fsum(nd)

    def gamma_of_n(n):
        return analysis.confinement * fsum(int(n)) / ref
    return gamma_of_n, {"pitch_nm": pitch, "offset_nm": delta, "n_mean": n_mean, "well_nm": d}


def wells_comparison(jw, n_design, g_peak_design, gamma, S, n_list=(1, 2, 3, 4, 5, 6, 7), points=240,
                     gamma_of_n=None, n_max=12):
    """Gain versus total current density for different numbers of identical wells, with the cavity of the
    design. gamma_of_n(N_w) gives the confinement factor (default: linear, Gamma N_w / N_w,design; see
    well_confinement_model for the standing-wave roll-off). The mode's loss is Gamma g_th = Gamma S g_peak, so N_w
    wells need a peak gain g_peak,design Gamma_design / Gamma(N_w) each and J_th(N_w) = N_w J_w(that gain).

    With Gamma linear in N_w the J_th-minimizing (real) N_w satisfies J_w / g = dJ_w / dg: each well runs where its
    gain per unit current is highest (tangent from the origin to g(J_w)), N_w,opt = loss / (Gamma_1 S g*); for the
    two-parameter log fit J_w = e J_tr and g* = g_0J (Coldren Ch. 2). The best whole number of wells is also
    reported with gamma_of_n."""
    import numpy as np
    G1 = gamma / n_design
    lin = lambda n: G1 * n
    gfun = gamma_of_n or lin
    loss = gamma * S * g_peak_design                       # modal gain the mode needs (= Gamma g_th)

    def jth(nw, gf=gfun):
        try:
            G = gf(nw)
            if not G > 0:
                return float("inf")
            v = nw * jw(g_peak_design * gamma / G)
        except (OverflowError, ValueError, ZeroDivisionError):
            return float("inf")
        return v if np.isfinite(v) and v > 0 else float("inf")
    ns = sorted(set(int(n) for n in n_list) | {int(n_design)})
    thr = []
    for nw in ns:
        G = gfun(nw)
        g_need = g_peak_design * gamma / G
        thr.append({"n_wells": nw, "gamma": G, "g_peak": g_need, "g_mode": S * g_need, "J_th": jth(nw),
                    "design": nw == n_design})
    finite = [t["J_th"] for t in thr if np.isfinite(t["J_th"])]
    jd = jth(n_design)
    Jmax = 2.5 * max(min(finite) if finite else 0, jd if np.isfinite(jd) else 0)
    if not np.isfinite(Jmax) or Jmax <= 0:
        return None
    curves = []
    for nw in ns:
        G = gfun(nw)
        gs = np.linspace(-0.6 * g_peak_design, g_peak_design * max(n_design, 1) * 3 * max(gamma / G, 1), points * 3)
        J, gg = [], []
        for g in gs:
            try:
                v = nw * jw(float(g))
            except (OverflowError, ValueError, ZeroDivisionError):
                break
            if not np.isfinite(v) or v < 0:
                continue
            J.append(float(v)); gg.append(float(g))
            if v > Jmax:
                break
        curves.append({"n_wells": nw, "design": nw == n_design, "gamma": G, "J": J,
                       "g_mode": [S * g for g in gg], "modal": [G * S * g for g in gg]})
    # optimum with Gamma linear in N_w (continuous N_w), log grid then golden section
    opt = None
    grid = np.exp(np.linspace(np.log(0.25), np.log(64), 400))
    vals = np.array([jth(x, lin) for x in grid])
    if np.isfinite(vals).any():
        k = int(np.nanargmin(np.where(np.isfinite(vals), vals, np.nan)))
        if 0 < k < len(grid) - 1:
            a, b = grid[k - 1], grid[k + 1]
            r = (np.sqrt(5) - 1) / 2
            for _ in range(80):
                c1, c2 = b - r * (b - a), a + r * (b - a)
                if jth(c1, lin) < jth(c2, lin):
                    b = c2
                else:
                    a = c1
            x = 0.5 * (a + b)
            opt = {"n_wells": float(x), "J_th": jth(x, lin), "g_peak_per_well": g_peak_design * n_design / x}
    # best whole number of wells with the chosen Gamma(N_w)
    whole = [(n, jth(n)) for n in range(1, n_max + 1)]
    whole = [w for w in whole if np.isfinite(w[1])]
    best = min(whole, key=lambda w: w[1]) if whole else None
    return {"gamma_1": G1, "loss_modal": loss, "S": S, "J_max": Jmax, "thresholds": thr, "curves": curves,
            "optimum_linear": opt, "best_whole": ({"n_wells": best[0], "J_th": best[1], "gamma": gfun(best[0])}
                                                  if best else None),
            "rolloff": gamma_of_n is not None}


def report(structure, analysis):
    """Active-region results for a finished analysis, from structure.active_region:
    {"enabled": bool, "curve": {...curve spec...}, "route": "J"|"N", "abc": [A, B, C], "diameter_um": 6,
     "bias_mA": 5, "eps": 1.5e-17, "gamma0": 0, "spectrum": {...see spectral_factor...}}
    eta_i is the analysis's internal efficiency (one value for the whole program).
    With a gain spectrum, the mode sees S g_peak, so the well's peak gain must reach g_th / S, and the
    differential gain at the mode is S dg_peak/dN."""
    ar = structure.active_region or {}
    acts = [f for f in structure.flatten() if f.layer.is_active]
    if not acts:
        raise ValueError("The structure has no active layers.")
    d = [f.thickness_nm for f in acts]
    well = sum(d) / len(d)
    cv = curve(ar.get("curve") or {"key": "ingaas_gaas_80A"})
    eta = float(analysis.internal_efficiency)              # one eta_i for the whole program (Results tab)
    D = ar.get("diameter_um")
    D = float(D) if D not in (None, "") else None
    abc = ar.get("abc") or [0.0, 0.0, 0.0]
    S, spec = spectral_factor(ar.get("spectrum"), analysis.wavelength, structure.temperature)
    th = threshold(analysis.threshold_gain / S, len(acts), well, cv, eta_i=eta, diameter_um=D,
                   route=ar.get("route", "J"), abc=tuple(float(v) for v in abc))
    th["g_th"] = analysis.threshold_gain                    # gain the mode needs (from the optical solution)
    th["g_peak"] = analysis.threshold_gain / S              # peak gain each well must reach
    th["spectrum"] = spec
    if "a" in th:
        th["a_peak"] = th["a"]
        th["a"] = S * th["a_peak"]                          # differential gain at the lasing wavelength
    if max(d) - min(d) > 0.05 * well:
        th["warnings"].append(f"The active layers differ in thickness ({min(d):.3g} to {max(d):.3g} nm); the mean is used.")
    th["slope_W_per_A"] = None
    if analysis.rt_gain:
        rt_t = analysis.rt_transmission_top + analysis.rt_transmission_bottom
        th["ext_eff"] = eta * rt_t / analysis.rt_gain
        th["slope_W_per_A"] = th["ext_eff"] * 1239.842 / analysis.wavelength
    out = {"threshold": th}
    jw = well_current_function(cv, ar.get("route", "J"), well, tuple(float(v) for v in abc))
    if jw is not None and analysis.threshold_gain > 0:
        try:
            gfun, ginfo = None, None
            if analysis.field is not None:
                gfun, ginfo = well_confinement_model(structure, analysis)
            # two versions of the comparison: linear Gamma = N_w Gamma_1, and (when the field is known) the
            # first-order standing-wave roll-off; the Gain & Current tab lets the user pick which to plot
            out["wells_linear"] = wells_comparison(jw, len(acts), th["g_peak"], analysis.confinement, S)
            out["wells"] = (wells_comparison(jw, len(acts), th["g_peak"], analysis.confinement, S, gamma_of_n=gfun)
                            if gfun is not None else out["wells_linear"])
            if out["wells"] is not None and gfun is not None:
                out["wells"]["confinement_model"] = ginfo
        except (OverflowError, ValueError, ZeroDivisionError):
            out["wells"] = out["wells_linear"] = None
    if "a" in th and "I_th_mA" in th and analysis.threshold_gain > 0:
        eps, g0 = float(ar.get("eps", 1.5e-17)), float(ar.get("gamma0", 0.0))
        bias = ar.get("bias_mA")
        bias = float(bias) if bias not in (None, "") else None
        out["modulation"] = modulation(th, analysis.confinement, analysis.lifetime_ps, analysis.threshold_gain, bias,
                                       eps=eps, gamma0=g0)
        Ith = th["I_th_mA"]
        top = max(10 * Ith, (bias or 0) * 1.5)
        cur = [Ith + (top - Ith) * k / 80 for k in range(1, 81)]
        ms = [modulation(th, analysis.confinement, analysis.lifetime_ps, analysis.threshold_gain, I, eps=eps, gamma0=g0)
              for I in cur]
        out["curves"] = {"I_mA": cur, "f_R_GHz": [m["f_R_GHz"] for m in ms], "f3dB_GHz": [m["f3dB_GHz"] for m in ms],
                         "P_mW": [(th["slope_W_per_A"] or 0) * (I - Ith) for I in cur]}
    return out


def fit_points(x, g, three=True):
    """Least-squares fit of g = g0 ln[(X + Xs)/(Xtr + Xs)] to measured or simulated (X, g) points.

    For a fixed Xs the model is linear in ln(X + Xs): g = g0 ln(X + Xs) - g0 ln(Xtr + Xs), so g0 and Xtr come from
    a straight-line fit; Xs is then found by a bounded 1-D search (three=True), or held at 0 (two-parameter fit).
    Returns {"fit": (Xtr, Xs, g0), "rms": cm^-1, "two": (Xtr, g0), "rms_two": cm^-1}."""
    import numpy as np
    x, g = np.asarray(x, float), np.asarray(g, float)
    if len(x) < 3 or len(x) != len(g):
        raise ValueError("Give at least three (X, gain) points.")
    if np.any(x <= 0):
        raise ValueError("Carrier or current densities must be positive.")

    def lin(xs):
        u = np.log(x + xs)
        A = np.vstack([u, np.ones_like(u)]).T
        (g0, c), *_ = np.linalg.lstsq(A, g, rcond=None)
        if g0 <= 0:
            return None
        xtr = math.exp(-c / g0) - xs
        r = float(np.sqrt(np.mean((A @ [g0, c] - g) ** 2)))
        return (float(xtr), float(xs), float(g0)), r

    two = lin(0.0)
    if two is None:
        raise ValueError("The points do not rise with density, so no logarithmic fit exists.")
    out = {"two": (two[0][0], two[0][2]), "rms_two": two[1], "fit": two[0], "rms": two[1]}
    if three:
        lo, hi = -0.999 * float(x.min()), 20 * float(x.max())
        grid = np.concatenate([np.linspace(lo, 0, 40, endpoint=False), np.geomspace(1e-3 * float(x.max()), hi, 80)])
        best = min((r for r in (lin(s) for s in grid) if r is not None), key=lambda t: t[1])
        a, b = best[0][1] - 0.1 * abs(hi - lo) / 80, best[0][1] + 0.1 * abs(hi - lo) / 80
        a = max(a, lo)
        for _ in range(60):                                   # golden-section refinement of Xs
            m1, m2 = a + 0.382 * (b - a), a + 0.618 * (b - a)
            r1, r2 = lin(m1), lin(m2)
            if r1 is None or (r2 is not None and r2[1] < r1[1]):
                a = m1
            else:
                b = m2
        cand = lin(0.5 * (a + b))
        if cand and cand[1] < best[1]:
            best = cand
        if best[1] < out["rms"]:
            out["fit"], out["rms"] = best
    return out
