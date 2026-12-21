"""Phase 2 Stage A aperture model (vcsel_sim/aperture.py, vcsel_sim/bessel.py).

Checks, from the bottom up:
  1. Bessel J_n, K_n against reference values (mpmath, 15 digits).
  2. LP modes of a step-index cylinder: cutoffs at the zeros of J_{l-1} (Gloge 1971), propagation constants
     against an independent finite-difference radial eigen-solver, and the closed-form confinement against
     numerical quadrature.
  3. The effective-frequency method end to end: for a stack whose cladding differs from the core by the SAME
     permittivity step in every layer, the 3D problem separates exactly (E = Phi(r) psi(z)); the exact LP01
     wavelength is found by iterating the 1D solver with eps_j - C/k0^2, and the aperture model must agree.
  4. Region stacks: what each aperture type keeps, removes or replaces; the oxide core equals the 1D design.
"""
import json
import pathlib

import numpy as np
import pytest

from vcsel_sim import aperture, laser
from vcsel_sim.bessel import jn, kn, kn_scaled
from vcsel_sim.structure import Structure, Layer, Group

EX = pathlib.Path(__file__).resolve().parents[1] / "examples"


# ------------------------------------------------------------------------------------------------ 1
@pytest.mark.parametrize("n,x,val", [(0, 1.0, 0.7651976865579666), (1, 2.5, 0.4970941024642741),
                                     (5, 10.0, -0.2340615281867936), (0, 2.404825557695773, 0.0),
                                     (2, 0.1, 0.001248958658799919), (3, 30.0, 0.129211228759725)])
def test_bessel_j(n, x, val):
    assert jn(n, x) == pytest.approx(val, abs=3e-15)


@pytest.mark.parametrize("n,x,val", [(0, 1.0, 0.42102443824070834), (1, 0.5, 1.656441120003301),
                                     (2, 3.0, 0.06151045847174204), (0, 0.01, 4.721244730161095),
                                     (1, 10.0, 1.864877345382558e-05), (4, 2.0, 2.19591592741196)])
def test_bessel_k(n, x, val):
    assert kn(n, x) == pytest.approx(val, rel=2e-14)


# ------------------------------------------------------------------------------------------------ 2
def _fd_modes(V, l, S=8.0, per_unit=200):
    """-(1/s)(s f')' + l^2/s^2 f - V^2 [s<1] f = -w^2 f, cell-centered finite volumes, s = 1 on a cell face."""
    h = 1.0 / per_unit
    N = int(S * per_unit)
    s = (np.arange(N) + 0.5) * h
    sp, sm = s + h / 2, s - h / 2
    main = (sp + sm) / (s * h * h) + l * l / s ** 2 - V * V * (s < 1)
    off = -sp[:-1] / (h * h)
    # symmetrize with sqrt(s): A = D^-1 T, D = diag(s) -> D^1/2 A D^-1/2
    M = np.diag(main) + np.diag(off / np.sqrt(s[:-1] * s[1:]), 1) + np.diag(off / np.sqrt(s[:-1] * s[1:]), -1)
    ev = np.linalg.eigvalsh(M)
    return np.sqrt(-ev[ev < 0])          # w values, largest first after sort below


@pytest.mark.parametrize("V", [1.5, 2.4, 3.5, 6.0])
def test_lp_modes_match_finite_difference(V):
    modes = aperture.lp_modes_V(V)
    for l in range(0, 6):
        ours = sorted([w for (ll, m, u, w) in modes if ll == l], reverse=True)
        fd = sorted(_fd_modes(V, l), reverse=True)
        fd = [w for w in fd if w > 0.05]       # FD on a finite domain cannot resolve modes right at cutoff
        ours = [w for w in ours if w > 0.05]
        assert len(ours) == len(fd)
        for a, b in zip(ours, fd):
            assert a == pytest.approx(b, abs=2e-4 * V)


def test_lp_cutoffs_are_bessel_zeros():
    # LP11 appears at V = j_{0,1}; LP21 and LP02 at j_{1,1} (Gloge 1971). LP0m modes approach cutoff with
    # w exponentially small, so the check stays 0.05 above it
    j01, j11 = 2.404825557695773, 3.831705970207512
    names = lambda V: {(l, m) for (l, m, u, w) in aperture.lp_modes_V(V)}
    assert names(j01 - 1e-2) == {(0, 1)}
    assert names(j01 + 1e-2) == {(0, 1), (1, 1)}
    assert names(j11 - 1e-2) == {(0, 1), (1, 1)}
    assert names(j11 + 5e-2) == {(0, 1), (1, 1), (2, 1), (0, 2)}


def test_confinement_closed_form_matches_quadrature():
    for (l, m, u, w) in aperture.lp_modes_V(5.0):
        Pc, Pcl = aperture.lp_power(l, u, w)
        r = np.linspace(0, 1, 20001)
        f = jn(l, u * r) ** 2 * r
        Pc_num = np.trapezoid(f, r) if hasattr(np, "trapezoid") else np.trapz(f, r)
        ro = np.linspace(1, 1 + 40 / w, 40001)
        g = (jn(l, u) / kn(l, w)) ** 2 * kn(l, w * ro) ** 2 * ro
        Pcl_num = np.trapezoid(g, ro) if hasattr(np, "trapezoid") else np.trapz(g, ro)
        assert Pc == pytest.approx(Pc_num, rel=1e-6)
        assert Pcl == pytest.approx(Pcl_num, rel=1e-5)


# ------------------------------------------------------------------------------------------------ 3
def _fixed(n, t, unit="waves", typ="undoped"):
    return Layer(name=f"n={n}", index_mode="fixed", n_real=n, thickness=t, thickness_unit=unit, layer_type=typ)


def _separable(delta=0.0, mark=False, lam0=980.0):
    def L(n, t, unit="waves", typ="undoped"):
        x = _fixed(n, t, unit, typ)
        if mark:
            x.aperture = {"kind": "custom", "clad": "replace",
                          "clad_material": {"index_mode": "fixed", "n_real": float(np.sqrt(n * n - delta))}}
        return x
    st = [Group("top", 30, [L(3.5, .25), L(3.0, .25)], role="top_dbr"), L(3.3, .5), L(3.3, 10, "nm", "active"),
          L(3.3, .5), Group("bot", 34, [L(3.0, .25), L(3.5, .25)], role="bottom_dbr")]
    return Structure(design_wavelength=lam0, top=_fixed(1.0, 0, "nm"), substrate=_fixed(3.5, 0, "nm"), stack=st)


@pytest.mark.parametrize("dn,a_um", [(0.004, 3.0), (0.01, 4.0), (0.002, 6.0)])
def test_effective_frequency_method_exact_for_separable_stack(dn, a_um):
    lam0 = 980.0
    delta = 2 * 3.3 * dn
    s = _separable(delta, True)
    s.aperture = {"diameter_um": 2 * a_um, "dispersion": "hadley"}
    r = aperture.analyze(s, with_threshold=False)
    assert r["guiding"] == "guiding"

    def shifted(c):
        s2 = _separable()
        def walk(items):
            for it in items:
                if isinstance(it, Group):
                    walk(it.children)
                else:
                    it.thickness, it.thickness_unit = it.physical_thickness(lam0), "nm"
                    it.n_real = float(np.sqrt(it.n_real ** 2 - c))
        walk(s2.stack)
        return s2

    for mode in r["modes"][:3]:
        l, m = mode["l"], mode["m"]
        lam = mode["lambda"]
        for _ in range(6):
            k0 = 2 * np.pi / lam
            V = k0 * a_um * 1e3 * np.sqrt(delta)
            u = [uu for (ll, mm, uu, ww) in aperture.lp_modes_V(V, lmax=l) if (ll, mm) == (l, m)][0]
            c = (u / (a_um * 1e3)) ** 2 / k0 ** 2
            lam = laser.cold_cavity_mode(laser.Model(shifted(c)), lam).real
        # second-order error of the linearization (and the unshifted outer media) only
        assert mode["lambda"] == pytest.approx(lam, abs=2e-5 * (r["dlambda"]))


def test_hadley_option_gives_n_dlambda_over_lambda():
    s = _separable(2 * 3.3 * 0.003, True)
    s.aperture = {"diameter_um": 6.0, "dispersion": "hadley"}
    r = aperture.analyze(s, with_threshold=False)
    assert r["dn_eff"] == pytest.approx(r["n_core"] * r["dlambda"] / r["lambda_core"], rel=2e-3)
    # Hadley's normalized frequency V = k0 a sqrt(2 <eps> dlambda / lambda) (Serkland et al. 2000: V = 1.46 a[um]
    # for <eps> = 10.98, dlambda = 1.54 nm at 855.81 nm)
    k0 = 2 * np.pi / r["lambda_core"]
    assert r["V"] == pytest.approx(k0 * 3000 * np.sqrt(2 * r["n_core"] ** 2 * r["dlambda"] / r["lambda_core"]), rel=2e-3)
    assert 2 * np.pi / 0.85581 * np.sqrt(2 * 10.98 * 1.54 / 855.81) == pytest.approx(1.46, abs=0.005)


# ------------------------------------------------------------------------------------------------ 4
def _850_with_oxide(kind="oxide", **extra):
    s = Structure.from_dict(json.loads((EX / "gaas_850nm_high_speed_chalmers.vcsel.json").read_text()))
    for it in s.stack:
        if isinstance(it, Layer) and "oxide aperture" in it.name:
            it.aperture = {"kind": kind, **extra}
    s.aperture = {"enabled": True, "diameter_um": 5.0}
    return s


def test_oxide_core_is_the_design_and_cladding_is_alox():
    s = _850_with_oxide()
    core, clad = aperture.region_structure(s, "core"), aperture.region_structure(s, "clad")
    assert [f.layer.material for f in core.flatten()] == [f.layer.material for f in s.flatten()]
    mats = [f.layer.material for f in clad.flatten()]
    assert mats.count("AlOx") == 2
    d_core = sum(f.thickness_nm for f in core.flatten())
    assert sum(f.thickness_nm for f in clad.flatten()) == pytest.approx(d_core)
    r = aperture.analyze(s)
    a = laser.analyze(s)
    assert r["gth_core"] == pytest.approx(a.threshold_gain, rel=1e-6)
    assert r["guiding"] == "guiding" and r["dlambda"] > 0
    assert r["modes"][0]["name"] == "LP01" and r["modes"][0]["gth"] >= r["gth_core"]
    # higher-order modes leak more into the unpumped cladding -> higher threshold
    assert r["modes"][1]["gth"] > r["modes"][0]["gth"]


def test_oxide_shrinkage_and_kinds():
    s = _850_with_oxide(clad_thickness_nm=28.0)
    clad = aperture.region_structure(s, "clad")
    t = [f.thickness_nm for f in clad.flatten() if f.layer.material == "AlOx"]
    assert t == [28.0, 28.0]
    s = _850_with_oxide("tj_etched")
    assert len(aperture.region_structure(s, "clad").flatten()) == len(s.flatten()) - 2
    s = _850_with_oxide("dielectric")
    assert len(aperture.region_structure(s, "core").flatten()) == len(s.flatten()) - 2
    assert len(aperture.region_structure(s, "clad").flatten()) == len(s.flatten())
    s = _850_with_oxide("air_gap")
    assert [f.layer.material for f in aperture.region_structure(s, "clad").flatten()].count("Air") == 2


def test_replacement_keeps_physical_thickness_of_wave_layers():
    s = _separable()
    q = s.stack[1]                           # 0.5 wave n = 3.3 spacer
    q.aperture = {"kind": "custom", "clad": "replace", "clad_material": {"material": "AlOx"}}
    t0 = q.physical_thickness(980.0)
    clad = aperture.region_structure(s, "clad")
    assert clad.stack[1].thickness_unit == "nm" and clad.stack[1].thickness == pytest.approx(t0)


def test_no_index_step_and_antiguide_flags():
    s = _separable(0.0, True)
    s.aperture = {"diameter_um": 6.0}
    assert aperture.analyze(s, with_threshold=False)["guiding"] == "none"
    s = _separable(-2 * 3.3 * 0.003, True)       # cladding index higher -> anti-guide
    s.aperture = {"diameter_um": 6.0}
    r = aperture.analyze(s, with_threshold=False)
    assert r["guiding"] == "anti-guiding" and r["dlambda"] < 0
    assert r["modes"] == [] and "not even a leaky mode" in r["note"]      # too small to hold the light
    s.aperture = {"diameter_um": 20.0}
    r = aperture.analyze(s, with_threshold=False)
    # no bound mode: the modes are leaky, LP01 first, with part of their power outside the aperture
    ms = r["modes"]
    assert ms and all(m["leaky"] for m in ms) and ms[0]["name"] == "LP01"
    assert 0.5 < ms[0]["gamma_lat"] < 1 and ms[0]["alpha_leak"] > 0
    assert ms[1]["alpha_leak"] > ms[0]["alpha_leak"]          # higher-order modes leak faster


def test_design_round_trip_keeps_aperture():
    s = _850_with_oxide(clad_thickness_nm=27.9)
    d = json.loads(json.dumps(s.to_dict()))
    s2 = Structure.from_dict(d)
    assert s2.aperture["diameter_um"] == 5.0
    assert [L.aperture for _, L in aperture.aperture_layers(s2)] == [{"kind": "oxide", "clad_thickness_nm": 27.9}] * 2
    # designs without an aperture are written exactly as before
    plain = Structure.from_dict(json.loads((EX / "gaas_980nm_vcsel.vcsel.json").read_text())).to_dict()
    assert "aperture" not in plain and all('"aperture":' not in json.dumps(i) for i in plain["stack"])


def test_too_weak_step_explains_no_mode():
    """1310 nm Sb template, planarized buried TJ: Δn_eff ~ 4e-5, so at D = 5 µm (V ~ 0.19) LP01 is not resolvable;
    the result must say so (and how large D must be) instead of showing nothing."""
    import json
    from vcsel_sim import api
    d = json.load(open(pathlib.Path(__file__).parent.parent / "examples" / "inp_1310nm_sb_dbr_ucsb.vcsel.json"))

    def walk(items):
        for it in items:
            if it.get("kind") == "group":
                yield from walk(it["children"])
            else:
                yield it
    tj = [L for L in walk(d["stack"]) if "p++" in L.get("name", "") and "TJ" in L["name"]]
    assert tj
    tj[0]["aperture"] = {"kind": "tj_regrown"}
    d["aperture"] = {"enabled": True, "diameter_um": 5}
    r = json.loads(api.aperture_analysis(json.dumps(d), json.dumps({"threshold": False})))
    assert r["guiding"] == "guiding" and r["V"] < 0.3 and not r["modes"]
    assert "too weak" in r["note"] and "µm" in r["note"]


def test_mode_lifetime_is_weighted_mean_of_stack_rates_and_drops_with_clad_loss():
    s = _850_with_oxide()
    r0 = aperture.analyze(s)
    tc, tcl = r0["tau_core_ps"], r0["tau_clad_ps"]
    for m in r0["modes"]:
        gw = m["gamma_w"]
        assert 1 / m["tau_ps"] == pytest.approx(gw / tc + (1 - gw) / tcl, rel=1e-12)
        assert min(tc, tcl) <= m["tau_ps"] <= max(tc, tcl)
    s.aperture["clad_well_alpha"] = 5000.0
    r1 = aperture.analyze(s)
    assert r1["tau_core_ps"] == pytest.approx(tc, rel=1e-9)      # the core stack is untouched
    assert r1["tau_clad_ps"] < tcl
    for m0, m1 in zip(r0["modes"], r1["modes"]):
        assert m1["tau_ps"] < m0["tau_ps"]


def test_cross_section_rows_follow_the_stack_and_the_rule():
    s = _850_with_oxide()
    xs = aperture.cross_section(s)
    rows = xs["rows"]
    assert sum(r["t"] for r in rows) == pytest.approx(sum(f.thickness_nm for f in s.flatten()))
    ap = [r for r in rows if "ap" in r]
    assert len(ap) == 2 and all(r["ap"]["clad"] == "replace" and r["ap"]["clad_material"]["material"] == "AlOx" for r in ap)
    assert all(r["ap"]["t_clad"] == pytest.approx(r["t"]) and r["ap"]["t_core"] == pytest.approx(r["t"]) for r in ap)
    for r in s.flatten():
        if r.src.aperture:
            r.src.aperture = {"kind": "tj_etched"}
    assert all(r["ap"]["t_clad"] == 0 for r in aperture.cross_section(s)["rows"] if "ap" in r)


def test_taper_to_zero_matches_the_step_and_a_taper_weakens_guiding():
    s = _850_with_oxide()
    s.aperture["diameter_um"] = 6.0
    r0 = aperture.analyze(s)
    for f in s.flatten():
        if f.src.aperture:
            f.src.aperture["taper"] = {"length_um": 1e-5, "profile": "linear"}
    r1 = aperture.analyze(s)
    assert "taper" in r1 and len(r1["modes"]) == len(r0["modes"])
    for a, b in zip(r0["modes"], r1["modes"]):          # graded solver vs exact step: well below 0.1 pm
        assert a["name"] == b["name"] and abs(a["lambda"] - b["lambda"]) < 1e-4
        assert b["gamma_lat"] == pytest.approx(a["gamma_lat"], abs=2e-3)
        assert b["gth"] == pytest.approx(a["gth"], rel=2e-3)
    for f in s.flatten():
        if f.src.aperture:
            f.src.aperture["taper"] = {"length_um": 2.0, "profile": "linear"}
    r2 = aperture.analyze(s)
    # the index step builds up over 2 µm outside the tip: weaker confinement, modes closer to lambda_core
    assert r2["modes"][0]["lambda"] > r0["modes"][0]["lambda"]
    assert len(r2["modes"]) <= len(r0["modes"]) or r2["modes"][1]["lambda"] > r0["modes"][1]["lambda"]
    assert all(0 < d < r2["dn_eff"] for d in r2["taper"]["dn_eff"][:-1])
    assert r2["taper"]["dn_eff"] == sorted(r2["taper"]["dn_eff"])
    for f in s.flatten():
        if f.src.aperture:
            f.src.aperture["taper"]["profile"] = "parabolic"
    r3 = aperture.analyze(s)        # rounded tip: more of the step near the tip than the wedge
    assert r3["taper"]["dn_eff"][0] > r2["taper"]["dn_eff"][0]


# ------------------------------------------------------------------------------------------------ mesa sidewall
def _exact_three_region_det(l, a, b, lc, lcl, Nc, Ncl, d_eps):
    """Characteristic determinant of the exact three-region step (core J_l | cladding I_l, K_l | etched K_l),
    continuity of Phi and Phi' at r = a and r = b (mpmath, 30 digits)."""
    mp = pytest.importorskip("mpmath")
    mp.mp.dps = 30

    def det(lam):
        lam = mp.mpf(lam)
        k0 = 2 * mp.pi / lam
        nc, ncl = Nc * (1 - lam ** 2 / lc ** 2), Ncl * (1 - lam ** 2 / lcl ** 2)
        kc, q, p = k0 * mp.sqrt(nc), k0 * mp.sqrt(-ncl), k0 * mp.sqrt(-(ncl + d_eps))
        dK = lambda x: -mp.besselk(l + 1, x) + l / x * mp.besselk(l, x)
        sI, sK, sM = mp.besseli(l, q * b), mp.besselk(l, q * a), mp.besselk(l, p * b)
        M = mp.matrix([
            [mp.besselj(l, kc * a), -mp.besseli(l, q * a) / sI, -mp.besselk(l, q * a) / sK, 0],
            [kc * mp.besselj(l, kc * a, 1), -q * mp.besseli(l, q * a, 1) / sI, -q * dK(q * a) / sK, 0],
            [0, mp.besseli(l, q * b) / sI, mp.besselk(l, q * b) / sK, -1],
            [0, q * mp.besseli(l, q * b, 1) / sI, q * dK(q * b) / sK, -p * dK(p * b) / sM]])
        return mp.det(M)
    return det


@pytest.mark.parametrize("d_eps", [-0.5, -0.03])
def test_mesa_modes_match_the_exact_three_region_step(d_eps):
    """Finite-volume solver with a mesa wall 2.5 µm outside a 25 µm aperture vs the exact Bessel solution."""
    mp = pytest.importorskip("mpmath")
    a, b, lc, lcl, N = 12500.0, 15000.0, 1310.0, 1309.7, 11.7
    fv = aperture._mesa_modes(a, 0.0, [], lc, lcl, N, N, b, d_eps, 12)
    for l in (0, 1):
        lam_fv = [m[2] for m in fv if m[0] == l][0]
        det = _exact_three_region_det(l, a, b, lc, lcl, N, N, d_eps)
        lo, hi = lam_fv - 3e-4, lam_fv + 3e-4
        assert det(lo) * det(hi) < 0                                  # the exact root is within 0.3 pm
        exact = float(mp.findroot(det, (lo, hi), solver="anderson"))
        assert abs(lam_fv - exact) < 1e-4                              # below 0.1 pm


def _850_mesa(Dm, dep_um, fill=None):
    s = _850_with_oxide()
    s.aperture["diameter_um"] = 6.0
    s.aperture["mesa"] = {"enabled": True, "diameter_um": Dm, "etch_depth_um": dep_um,
                          "fill": fill or {"material": "Air"}}
    return s


def test_far_mesa_changes_nothing_and_a_near_wall_shows_up():
    s = _850_mesa(80.0, 5.0)
    r0 = aperture.analyze(_850_with_oxide_d(6.0))
    rf = aperture.analyze(s)
    assert rf["mesa"]["d_eps"] < 0 and 0 < rf["mesa"]["etched_share"] < 1
    for m0, m1 in zip(r0["modes"][:4], rf["modes"][:4]):
        assert m0["name"] == m1["name"] and abs(m0["lambda"] - m1["lambda"]) < 1e-4
        assert m1["p_wall"] < 1e-12
    rn = aperture.analyze(_850_mesa(8.0, 5.0))                          # wall 1 µm from the aperture edge
    assert rn["modes"][0]["p_wall"] > rf["modes"][0]["p_wall"] and rn["modes"][0]["I_wall"] > 1e-6
    assert rn["modes"][0]["lambda"] < r0["modes"][0]["lambda"]           # pushed inward: shorter wavelength
    assert [m["p_wall"] for m in rn["modes"][:3]] == sorted(m["p_wall"] for m in rn["modes"][:3])


def _850_with_oxide_d(D):
    s = _850_with_oxide()
    s.aperture["diameter_um"] = D
    return s


def test_mesa_region_depth_fill_and_errors():
    s = _850_mesa(10.0, 1.0)
    clad = aperture.region_structure(s, "clad")
    r1 = aperture.mesa_region(clad, 1000.0, {"material": "Air"}, 850.0)
    r2 = aperture.mesa_region(clad, 3000.0, {"material": "Air"}, 850.0)
    rb = aperture.mesa_region(clad, 3000.0, {"index_mode": "fixed", "n_real": 1.54, "n_imag": 0.0}, 850.0)
    assert r1["etched_share"] < r2["etched_share"] and r2["d_eps"] < r1["d_eps"] < 0
    assert r2["d_eps"] < rb["d_eps"] < 0                                 # BCB-like fill: a smaller step than air
    assert aperture.mesa_region(clad, 1e-9, {"material": "Air"}, 850.0)["d_eps"] == pytest.approx(0.0, abs=1e-9)
    big = aperture.mesa_region(clad, 1e7, {"material": "Air"}, 850.0)
    assert big["through"] and big["etched_share"] == pytest.approx(1.0)
    with pytest.raises(ValueError, match="mesa"):
        aperture.analyze(_850_mesa(6.0, 1.0))                           # no wider than the aperture


def test_antiguiding_aperture_inside_a_mesa_has_mesa_guided_modes():
    s = _separable(-2 * 3.3 * 0.003, True)
    s.aperture = {"diameter_um": 6.0}
    assert aperture.analyze(s, with_threshold=False)["modes"] == []
    s.aperture["mesa"] = {"enabled": True, "diameter_um": 10.0, "etch_depth_um": 1e4, "fill": {"material": "Air"}}
    r = aperture.analyze(s, with_threshold=False)
    assert r["guiding"] == "anti-guiding" and r["modes"] and "mesa" in r["note"]


# ------------------------------------------------------------------------------------------------ benchmark
# P. Bienstman et al., "Comparison of optical VCSEL models on the simulation of oxide-confined devices,"
# IEEE J. Quantum Electron. 37, 1618 (2001): Table I structure; Tables II and IV (fundamental mode).
def _bienstman(pos=5, D=8.0):
    def F(name, n, t, typ="undoped"):
        return Layer(name=name, index_mode="fixed", n_real=n, thickness=t, thickness_unit="nm", layer_type=typ)
    x = {1: 63.71, 2: 47.78, 3: 31.85, 4: 15.93, 5: 0.0}[pos]
    ox = F("AlAs oxide", 2.95, 15.93)
    ox.aperture = {"kind": "oxide", "clad_material": {"index_mode": "fixed", "n_real": 1.60, "n_imag": 0.0}}
    st = [Group("top DBR", 24, [F("GaAs", 3.53, 69.49), F("AlGaAs", 3.08, 79.63)]),
          F("GaAs", 3.53, 69.49), F("AlGaAs", 3.08, 63.71 - x), ox] + ([F("AlGaAs", 3.08, x)] if x > 0 else []) + [
          F("GaAs", 3.53, 136.49), F("QW", 3.53, 5.0, "active"), F("GaAs", 3.53, 136.49),
          Group("bot DBR", 29, [F("AlGaAs", 3.08, 79.63), F("GaAs", 3.53, 69.49)]), F("AlGaAs", 3.08, 79.63)]
    s = Structure(design_wavelength=980.0, top=F("air", 1.0, 0), substrate=F("GaAs", 3.53, 0), stack=st)
    # QW outside the aperture: 3.53 - j0.01 (paper's convention) -> alpha = 4 pi 0.01 / lambda
    s.aperture = {"enabled": True, "diameter_um": D, "clad_well_alpha": 4 * np.pi * 0.01 / 980e-7}
    return s


# effective-index models of the benchmark (Chalmers / EI / Torino LP wavelengths; EF thresholds)
@pytest.mark.parametrize("D,lam_ei,g_ef", [(8, 980.057, 1184), (6, 979.831, 1196), (4, 979.315, 1245),
                                           (2, 977.467, 1677), (1, 974.916, 6278)])
def test_stage_a_reproduces_the_benchmark_effective_index_models(D, lam_ei, g_ef):
    m = aperture.analyze(_bienstman(5, D))["modes"][0]
    assert m["name"] == "LP01" and abs(m["lambda"] - lam_ei) < 0.045
    assert m["gth"] == pytest.approx(g_ef, rel=0.05)


# full-wave references: (lambda UI-NMM, g lower..upper over Torino LP, UI-NMM, Green, CAMFR)
@pytest.mark.parametrize("pos,D,lam_ref,g_lo,g_hi", [(5, 4, 979.326, 1274, 1437), (5, 1, 974.924, 6818, 9925),
                                                     (1, 8, 980.988, 2441, 2690)])
def test_full_solver_lands_among_the_benchmark_full_wave_models(pos, D, lam_ref, g_lo, g_hi):
    s = _bienstman(pos, D)
    s.aperture.update(full_solver=True, full_modes=1)
    r = aperture.analyze(s)
    m = r["modes"][0]
    assert r["full"]["modes"] == ["LP01"]
    assert abs(m["lambda_full"] - lam_ref) < 0.03
    assert g_lo <= m["gth_full"] <= g_hi
    assert m["tau_full_ps"] < m["tau_ps"] and m["alpha_edge"] > 0       # the edge only adds loss


def test_full_solver_approaches_stage_a_for_a_wide_aperture():
    """At D = 16 µm the edge loss is small: the full solution must come back to the Stage A mode."""
    s = _bienstman(5, 16.0)
    s.aperture.update(full_solver=True, full_modes=1)
    m = aperture.analyze(s)["modes"][0]
    assert abs(m["lambda_full"] - m["lambda"]) < 2e-3
    assert m["gth_full"] == pytest.approx(m["gth"], rel=5e-3)
    assert m["tau_full_ps"] == pytest.approx(m["tau_ps"], rel=5e-3) and 0 < m["alpha_edge"] < 0.1


def test_unpumped_well_absorption_is_added_once_per_layer_in_a_repeated_group():
    # a group of wells x5 shares one Layer object among its flattened copies; the outside-well absorption
    # must be added once (it was added once per copy, 5x too large)
    import json, os
    from vcsel_sim.structure import Structure
    from vcsel_sim import aperture as A
    d = json.loads(_TPL_1310.read_text())
    s = Structure.from_dict(d)
    wells = [f.layer for f in s.flatten() if f.layer.is_active]
    assert len(wells) == 5 and len({id(w) for w in wells}) == 1
    A._add_well_alpha(s, 5000.0)
    assert all(abs(w.absorption - 5000.0) < 1e-9 for w in wells)


# Table II/III at D = 8 µm: UI-NMM (numerical mode matching) LP01 and LP11 wavelength and threshold gain
@pytest.mark.parametrize("pos,l01,g01,l11,g11", [(3, 980.460, 1217, 980.006, 1286), (5, 980.061, 1209, 979.562, 1233)])
def test_full_solver_matches_ui_nmm_for_lp01_and_lp11_at_8_um(pos, l01, g01, l11, g11):
    s = _bienstman(pos, 8.0)
    s.aperture.update(full_solver=True, full_modes=2)
    ms = {m["name"]: m for m in aperture.analyze(s)["modes"]}
    assert abs(ms["LP01"]["lambda_full"] - l01) < 0.005 and ms["LP01"]["gth_full"] == pytest.approx(g01, rel=0.01)
    assert abs(ms["LP11"]["lambda_full"] - l11) < 0.015 and ms["LP11"]["gth_full"] == pytest.approx(g11, rel=0.015)


def test_stage_a_warns_when_its_first_order_threshold_is_unreliable():
    r = aperture.analyze(_bienstman(5, 1.0))
    assert any("first order" in w for w in r["warnings"])
    r = aperture.analyze(_bienstman(5, 16.0))
    assert not any("first order" in w for w in r["warnings"])


def test_negative_outside_well_absorption_is_rejected():
    s = _bienstman(5, 8.0)
    s.aperture["clad_well_alpha"] = -100.0
    with pytest.raises(ValueError, match="cannot be negative"):
        aperture.analyze(s)


def test_stage_a_explains_a_mode_that_cannot_reach_threshold():
    s = _bienstman(5, 0.5)
    s.aperture["clad_well_alpha"] = 0.0
    r = aperture.analyze(s)
    m = r["modes"][0]
    assert m["gamma_lat"] < 0.1 and not np.isfinite(m["gth"])
    assert any("cannot bring it to threshold" in w for w in r["warnings"])


# ------------------------------------------------------------------------------------------------ Hegblom 1997
# E. R. Hegblom et al., "Scattering losses from dielectric apertures in vertical-cavity lasers," IEEE JSTQE 3,
# 379 (1997): Table I "shorter cavity" (980 nm, 1-lambda n0 = 3.52 spacer, 21.5-period AlAs (2.95)/GaAs (3.52)
# mirrors, exit 3.52), oxide (n 1.55) at the spacer side of the first top-DBR layer (a standing-wave peak).
def _hegblom(a_um, t_ox, taper_um=0.0):
    def F(name, n, t, typ="undoped"):
        return Layer(name=name, index_mode="fixed", n_real=n, thickness=t, thickness_unit="nm", layer_type=typ)
    lam, n0, nL, nH, N = 980.0, 3.52, 2.95, 3.52, 21
    tL, tH, Lsp = lam / 4 / nL, lam / 4 / nH, lam / n0
    ox = F("oxide", nL, t_ox)
    ox.aperture = {"kind": "oxide", "clad_material": {"index_mode": "fixed", "n_real": 1.55, "n_imag": 0.0}}
    if taper_um:
        ox.aperture["taper"] = {"length_um": taper_um, "profile": "linear"}
    z1 = Lsp / 2 - 2.5
    st = [F("L", nL, tL), Group("top", N - 1, [F("H", nH, tH), F("L", nL, tL)]), F("H", nH, tH),
          F("L rest", nL, tL - t_ox), ox, F("spacer", n0, z1), F("QW", n0, 5.0, "active"), F("spacer", n0, Lsp - 5 - z1),
          Group("bot", N, [F("L", nL, tL), F("H", nH, tH)]), F("L", nL, tL)]
    s = Structure(design_wavelength=lam, top=F("exit", 3.52, 0), substrate=F("exit", 3.52, 0), stack=st)
    s.aperture = {"enabled": True, "diameter_um": 2 * a_um, "full_solver": True, "full_modes": 1}
    return s


def _hegblom_loss_per_pass(r, m):
    """Excess loss per pass (%) relative to the planar cavity: rate ratio x mirror transmission (equal mirrors)."""
    M = np.eye(2, dtype=complex)
    for n in [2.95] + [3.52, 2.95] * 21:
        M = M @ np.array([[0, 1j / n], [1j * n, 0]])
    B, C = M @ np.array([1, 3.52])
    T = 1 - abs((3.52 * B - C) / (3.52 * B + C)) ** 2
    return 100 * (r["tau_core_ps"] / m["tau_full_ps"] - r["tau_core_ps"] / m["tau_ps"]) * T


def test_hegblom_thin_oxide_index_step():
    # "a 12-nm-thick oxide aperture placed at the start of the first DBR layer" gives delta n_d ~ 0.02
    r = aperture.analyze(_hegblom(2.0, 12.0), with_threshold=False)
    assert r["dn_hadley"] == pytest.approx(0.02, abs=0.0015)


@pytest.mark.parametrize("a,loss", [(0.6, 0.055), (1.0, 0.025), (1.5, 0.010)])
def test_hegblom_case_c_scattering_loss_matches_the_iterative_model(a, loss):
    # Fig. 8, case C (iterative model, read off the figure): the full solver agrees within ~30%
    s = _hegblom(a, 12.3)
    r = aperture.analyze(s)
    m = r["modes"][0]
    assert _hegblom_loss_per_pass(r, m) == pytest.approx(loss, rel=0.3)


def test_hegblom_linear_taper_cuts_the_scattering_loss():
    # Fig. 9: a 0.7 um linear taper of the delta n_d = 0.06 aperture lowers the loss several-fold (the full
    # solver finds a far larger reduction than the paper's iterative model; Manual 16.7)
    ab = aperture.analyze(_hegblom(1.0, 48.7))
    tp = aperture.analyze(_hegblom(1.0, 48.7, taper_um=0.7))
    la, lt = _hegblom_loss_per_pass(ab, ab["modes"][0]), _hegblom_loss_per_pass(tp, tp["modes"][0])
    assert la > 0.1 and lt < la / 5


# ------------------------------------------------------------------------------------------------ Thibeault 1996
# B. J. Thibeault et al., "Reduced optical scattering loss in vertical-cavity lasers using a thin (300 A) oxide
# aperture," IEEE PTL 8, 593 (1996): 980 nm all-epitaxial bottom emitter; 18.5-period GaAs/AlAs bottom DBR graded over
# 18 nm, 1-lambda Al0.3GaAs cavity with 3 InGaAs QWs, first top-DBR layer holding a 300 A oxide (or a quarter-wave
# 800 A one), 3/4-lambda GaAs contact, 22-period Al0.9GaAs/GaAs top DBR, Au. Indices are fixed values at 980 nm.
def _thibeault(D_um, oxide="300"):
    lam, nG, nA, n9, n3, nQ = 980.0, 3.525, 2.95, 3.00, 3.38, 3.60
    q = lambda n: lam / 4 / n

    def F(name, n, t, typ="undoped"):
        return Layer(name=name, index_mode="fixed", n_real=n, thickness=t, thickness_unit="nm", layer_type=typ)

    def ap(L):
        L.aperture = {"kind": "oxide", "clad_material": {"index_mode": "fixed", "n_real": 1.55, "n_imag": 0.0}}
        return L

    def grade(n1, n2):
        return [F("grade", n1 + (n2 - n1) * (j + 0.5) / 3, 6.0) for j in range(3)]
    if oxide == "300":
        tc = (lam / 4 - 20 * nA) / n9 / 2 - 5
        first = [F("Al0.9", n9, tc), ap(F("Al0.9 ox", n9, 5)), ap(F("AlAs ox", nA, 20)), ap(F("Al0.9 ox", n9, 5)),
                 F("Al0.9", n9, tc)]
    else:
        first = [ap(F("AlAs ox", nA, q(nA)))]
    qw = [F("sp", nG, 10), F("QW", nQ, 8, "active"), F("b", nG, 8), F("QW", nQ, 8, "active"), F("b", nG, 8),
          F("QW", nQ, 8, "active"), F("sp", nG, 10)]
    clad = (lam - sum(L.n_real * L.thickness for L in qw)) / n3 / 2
    st = [F("phase", nG, 40.0), Group("top DBR", 22, [F("GaAs", nG, q(nG)), F("Al0.9", n9, q(n9))]),
          F("contact", nG, 3 * q(nG))] + first + [F("Al0.3", n3, clad)] + qw + [F("Al0.3", n3, clad), F("AlAs", nA, 9.0),
          Group("bottom DBR", 18, [F("AlAs", nA, q(nA) - 18)] + grade(nA, nG) + [F("GaAs", nG, q(nG) - 18)] + grade(nG, nA)),
          F("AlAs", nA, q(nA) - 9)]
    s = Structure(design_wavelength=lam, top=Layer(name="Au", material="Au", thickness=0), substrate=F("sub", nG, 0),
                  stack=st)
    s.aperture = {"enabled": True, "diameter_um": D_um, "full_solver": True, "full_modes": 1}
    return s


def test_thibeault_thin_oxide_scatters_far_less_than_a_quarter_wave_one():
    # Fig. 3 at D = 2.3 um: theory 0.065 (300 A) and ~0.3 (800 A) % per pass; measured 0.14 and 0.61
    planar = laser.analyze(aperture.region_structure(_thibeault(10), "core"), lam_guess=980.0)
    per_pass = (2 - planar.R_top - planar.R_bottom) / 2
    assert 1 - planar.R_bottom == pytest.approx(0.0056, abs=0.001)          # paper: T = 0.007
    out = {}
    for ox in ("300", "800"):
        r = aperture.analyze(_thibeault(2.3, ox))
        m = r["modes"][0]
        out[ox] = 100 * (r["tau_core_ps"] / m["tau_full_ps"] - r["tau_core_ps"] / m["tau_ps"]) * per_pass
    assert 0.06 < out["300"] < 0.15 and 0.28 < out["800"] < 0.61 and out["800"] > 3 * out["300"]


# ------------------------------------------------------------------------------------------------ Noble 2000
# M. J. Noble et al., "Optical physics of VCSEL tapered oxide apertures," Proc. SPIE 3944, 252 (2000), vector FEM:
# U.Texas-like short cavity (26-period AlAs/GaAs bottom, 6-period ZnSe/MgF2 top, 40 nm oxide next to the QW between
# the standing-wave peak and node, symmetric taper). Unpublished layer details are assumptions, so only the trends
# of their Figs. 4 and 9 are tested: at a = 1 um a 1 um taper removes most of the edge loss, a longer taper raises
# the threshold again (less lateral confinement), and Gamma_lat falls with the taper length.
def _utexas(a_um, taper):
    lam, nG, nA, nZ, nM, nQ = 980.0, 3.525, 2.95, 2.48, 1.38, 3.60
    q = lambda n: lam / 4 / n

    def F(name, n, t, typ="undoped"):
        return Layer(name=name, index_mode="fixed", n_real=n, thickness=t, thickness_unit="nm", layer_type=typ)
    ox = F("AlAs ox", nA, 40.0)
    ox.aperture = {"kind": "oxide", "clad_material": {"index_mode": "fixed", "n_real": 1.55, "n_imag": 0.0}}
    if taper:
        ox.aperture["taper"] = {"length_um": taper, "profile": "linear"}
    st = [Group("top", 6, [F("ZnSe", nZ, q(nZ)), F("MgF2", nM, q(nM))]), F("contact + cavity", nG, 135.0),
          F("QW", nQ, 8.0, "active"), F("GaAs", nG, 10.8), ox, F("GaAs", nG, 84.2),
          Group("bottom", 26, [F("AlAs", nA, q(nA)), F("GaAs", nG, q(nG))])]
    s = Structure(design_wavelength=lam, top=F("air", 1.0, 0), substrate=F("GaAs", nG, 0), stack=st)
    s.aperture = {"enabled": True, "diameter_um": 2 * a_um, "full_solver": True, "full_modes": 1}
    return s


def test_noble_tapered_aperture_trends():
    g, gl = {}, {}
    for t in (0.0, 1.0, 2.0):
        m = aperture.analyze(_utexas(1.0, t))["modes"][0]
        g[t], gl[t] = m["gth_full"], m["gamma_lat"]
    assert g[1.0] < g[0.0] / 2 and g[2.0] > g[1.0]                  # Fig. 9: minimum near a 1 um taper
    assert gl[0.0] > gl[1.0] > gl[2.0] and gl[1.0] == pytest.approx(0.73, abs=0.08)   # Fig. 4: ~0.88 / 0.73 / 0.62


# Arafin et al., IEEE JSTQE 17, 1576 (2011): GaSb buried-tunnel-junction VCSELs at 2.3 um. Measured (extrapolated to
# zero heating) LP01, LP11 and LP21/LP02 wavelengths vs BTJ diameter, digitized from Fig. 9 (about +-0.5 nm, +-0.1 um).
# The layer stack is not published there, so this checks the lateral LP solver with the paper's own index step
# (Delta n_eff / n_C = 2.4 %, n_C = 3.4, Hadley mapping): only lambda_C and one effective-diameter offset are fitted.
_ARAFIN = {(0, 1): [(3.5, 2325), (4, 2329), (4.5, 2333), (5, 2335.5), (5.5, 2338), (6, 2342), (6.5, 2343.5), (7, 2344),
                    (7.5, 2344), (8, 2346), (8.5, 2345.5), (9.5, 2349), (10, 2348), (10.5, 2349), (11.5, 2349.5),
                    (12, 2350), (13, 2351), (14, 2351.5), (15, 2352), (16, 2352.5)],
           (1, 1): [(6, 2330.5), (6.5, 2333), (7, 2335), (7.5, 2336), (8, 2338), (8.5, 2339.5), (9, 2342.5),
                    (9.5, 2342.5), (10, 2341.5), (10.5, 2345.5), (11, 2346), (11.5, 2346), (12, 2347), (12.5, 2348),
                    (14, 2348), (16, 2350.5)],
           (2, 1): [(8, 2328), (9, 2333.5), (9.5, 2334.5), (10, 2336.5), (11, 2339.5), (11.5, 2339), (12.5, 2342),
                    (13, 2342.5), (14, 2344), (16, 2347)]}


def _arafin_residuals(lc, dnn, dD):
    N = 3.4 ** 2
    out = []
    for (l, m), pts in _ARAFIN.items():
        for D, y in pts:
            modes = aperture._lp_modes_region((D - dD) * 500.0, lc, lc * (1 - dnn), N, N, max_modes=12)
            lam = {(a, b): c for a, b, c, _, _ in modes}[(l, m)]
            out.append(lam - y)
    return np.array(out)


def test_arafin_btj_mode_wavelengths_vs_diameter():
    r = _arafin_residuals(2352.22, 0.024, 1.25)        # best fit of lambda_C and offset at the paper's 2.4 %
    assert np.sqrt(np.mean(r ** 2)) < 1.3 and np.abs(r).max() < 3.0
    assert np.sqrt(np.mean(_arafin_residuals(2352.22, 0.024, 0.0) ** 2)) > 2.5   # nominal diameters fit worse


# Lalanne, Hugonin & Gerard, Appl. Phys. Lett. 84, 4726 (2004): GaAs/AlAs micropillar (9 / 25 pairs, lambda GaAs
# spacer, n 3.495 / 2.94 at 950 nm), etched all the way down to the substrate. Planar Q = 872 in the paper.
def _pillar(d_um, depth="all"):
    lam, nG, nA = 950.0, 3.495, 2.94
    qG, qA, h = lam / 4 / nG, lam / 4 / nA, lam / nG

    def F(name, n, t, typ="undoped"):
        return Layer(name=name, index_mode="fixed", n_real=n, thickness=t, thickness_unit="nm", layer_type=typ)
    sp = F("spacer", nG, h / 2 - 0.5)
    sp.aperture = {"kind": "custom"}                          # no index step: the pillar wall does the guiding
    st = [Group("top", 9, [F("GaAs", nG, qG), F("AlAs", nA, qA)]), sp, F("QW", nG, 1.0, "active"),
          F("spacer", nG, h / 2 - 0.5), Group("bottom", 25, [F("AlAs", nA, qA), F("GaAs", nG, qG)])]
    s = Structure(design_wavelength=lam, top=F("air", 1.0, 0), substrate=F("GaAs", nG, 0), stack=st)
    dep = {"all": 34 * (qG + qA) + h + 0.1, "cavity": 9 * (qG + qA) + h + 1.0}[depth]
    s.aperture = {"enabled": True, "diameter_um": 0.98 * d_um,
                  "mesa": {"enabled": True, "diameter_um": d_um, "etch_depth_um": dep / 1e3,
                           "fill": {"index_mode": "fixed", "n_real": 1.0, "n_imag": 0.0}}}
    return s


def test_pillar_planar_q_matches_lalanne():
    a = laser.analyze(_pillar(50.0), 950.0)
    assert 2 * np.pi * 2.99792458e5 * a.lifetime_ps / a.wavelength == pytest.approx(872, rel=0.01)


def test_full_solver_round_trip_is_passive_when_the_etch_passes_the_active_layer():
    """Regression: a propagating mode whose beta^2 had a rounding-error negative imaginary part was flipped into a
    backward wave; in a non-uniform reference slice that inverted its round-trip eigenvalue (|mu| up to ~5 with no
    gain). Every round-trip eigenvalue of a passive cavity must have |mu| <= 1."""
    from vcsel_sim import eme
    s = _pillar(2.0, "cavity")
    core_s, clad_s = aperture.region_structure(s, "core"), aperture.region_structure(s, "clad")
    split, n_above = aperture._flat_split(clad_s, s.aperture["mesa"]["etch_depth_um"] * 1e3)
    split.stack = [aperture._replaced(L, s.aperture["mesa"]["fill"], float(L.thickness)) if i < n_above else L
                   for i, L in enumerate(split.stack)]
    zones = [(980.0, laser.Model(core_s)), (1000.0, laser.Model(clad_s)), (np.inf, laser.Model(split))]
    B = eme.LateralBasis(0, 7000.0, cells=486, n_modes=77)
    cav = eme.Cavity(zones, 0, B)
    assert cav._slices_at(950.0, 0.0)[0][cav.ref][1] is not None    # the reference slice is non-uniform
    for lam in (949.5, 950.0, 950.5):
        mu, _, _ = cav.round_trip(lam, 0.0)
        assert np.abs(mu).max() < 1.0


def test_beta_branch():
    from vcsel_sim import eme
    b = eme._beta(np.array([4.0 - 1e-14j, 4.0 - 0.1j, -4.0 - 0.1j, -4.0 + 0.1j]))
    assert b[0].real > 0 and b[1].real > 0 and b[1].imag < 0         # propagating: forward (grows with gain)
    assert b[2].imag > 0 and b[3].imag > 0                            # evanescent: decays


# Feezell et al., IEEE J. Quantum Electron. 42, 494 (2006), Fig. 5(a): LP01 mode diameter (1/e^2 of the intensity)
# vs aperture diameter for an index step dn_eff at 1304 nm (scalar finite-difference solution, n ~ 3.2).
_FEEZELL_5A = {0.005: [5.84, 6.47, 7.06, 7.84, 8.47, 9.18, 9.91, 10.59],
               0.01: [4.97, 5.72, 6.38, 7.18, 7.86, 8.57, 9.25, 10.10],
               0.05: [4.07, 4.84, 5.57, 6.38, 7.09, 7.86, 8.49, 9.30],
               0.1: [3.87, 4.67, 5.40, 6.18, 6.86, 7.64, 8.32, 9.08]}


def test_feezell_mode_diameter_vs_aperture():
    err = []
    for dn, ys in _FEEZELL_5A.items():
        for D, y in zip(range(5, 13), ys):
            V = np.pi * D * 1e3 / 1304.0 * np.sqrt(3.2 ** 2 - (3.2 - dn) ** 2)
            _, _, u, w = aperture.lp_modes_V(V, lmax=0)[0]
            r = np.linspace(0, 2 * D, 20001)
            a = D / 2
            I = np.where(r <= a, jn(0, u * r / a) ** 2, (jn(0, u) * kn_scaled(0, np.maximum(w * r / a, 1e-12))
                                                         * np.exp(-w * (r / a - 1)) / kn_scaled(0, w)) ** 2)
            err.append(2 * r[np.argmax(I < np.exp(-2))] - y)
    err = np.array(err)
    assert np.sqrt(np.mean(err ** 2)) < 0.15 and np.abs(err).max() < 0.3


def test_pillar_etched_past_the_active_layer_warns_about_the_full_solver_loss():
    s = _pillar(2.0, "cavity")
    s.aperture.update(full_solver=True, full_modes=0)
    w = " ".join(aperture.analyze(s)["warnings"])
    assert "etched past the active layer" in w
    s = _pillar(2.0, "cavity")
    assert "etched past the active layer" not in " ".join(aperture.analyze(s)["warnings"])   # full solver off
    s = _pillar(2.0, "cavity")                                     # an aperture guiding the mode, wall far out
    s.aperture.update(full_solver=True, full_modes=0, diameter_um=4.0)
    s.aperture["mesa"]["diameter_um"] = 30.0
    for L in s.stack:
        if getattr(L, "aperture", None):
            L.aperture = {"kind": "custom", "clad_material": {"index_mode": "fixed", "n_real": 3.40, "n_imag": 0.0}}
    assert "etched past the active layer" not in " ".join(aperture.analyze(s)["warnings"])


# Feezell et al. 2006 (the author's own 1D effective-index files): Δn_eff of an air gap at the tunnel junction of
# the 1310 nm template, against its thickness (centered on the null) and the displacement of a 500 Å gap
_TPL_1310 = pathlib.Path(__file__).parent.parent / "examples" / "inp_1310nm_sb_dbr_ucsb.vcsel.json"
_FEEZELL_DN_T = {300: 0.00039, 400: 0.00096, 500: 0.00187, 600: 0.00318, 700: 0.00493, 800: 0.00713}
_FEEZELL_DN_X = {0: 0.00187, 200: 0.00603, 400: 0.01612, 600: 0.0293, 800: 0.0429}


def _feezell_gap(t_nm, x_nm=0.0, taper=None):
    d = json.loads(_TPL_1310.read_text())
    st = d["stack"]
    i = [k for k, it in enumerate(st) if it.get("name") == "n-InP" and it.get("thickness") == 351.56][0]
    new = dict(st[i + 1], name="gap", thickness=t_nm, layer_type="undoped", absorption_mode="manual", absorption=0,
               aperture={"kind": "air_gap"})
    total = st[i]["thickness"] + 35 + 15 + 50                      # n-InP + TJ + grade + 50 nm p-InP, kept
    center = st[i]["thickness"] + 17.5 + x_nm                      # the template's TJ is centered on the null
    st[i]["thickness"] = center - t_nm / 2
    st[i + 1:i + 5] = [new, dict(st[i + 4], thickness=total - st[i]["thickness"] - t_nm)]
    d["aperture"] = {"enabled": True, "diameter_um": 8.0}
    return Structure.from_dict(d)


def test_feezell_dn_eff_vs_gap_thickness_and_offset():
    for t, ref in _FEEZELL_DN_T.items():
        assert aperture.analyze(_feezell_gap(t / 10), with_threshold=False, max_modes=1)["dn_eff"] == pytest.approx(ref, rel=0.25)
    for x, ref in _FEEZELL_DN_X.items():
        assert aperture.analyze(_feezell_gap(50.0, x / 10), with_threshold=False, max_modes=1)["dn_eff"] == pytest.approx(ref, rel=0.15)


def test_adjacent_tapered_layers_etch_as_one_wedge():
    """The n++ and p++ halves of the TJ, both tapered air gaps, give exactly the taper of one 35 nm layer;
    'on its own' tapers each layer separately (a different, steeper index profile near the tip)."""
    def tj(merge, sep=False):
        d = json.loads(_TPL_1310.read_text())
        st = d["stack"]
        for it in st:
            if it.get("kind") != "group" and "TJ)" in it["name"]:
                it.update(absorption_mode="manual", absorption=0, layer_type="undoped",
                          aperture={"kind": "air_gap", "taper": {"length_um": 1.0, "profile": "linear", "separate": sep}})
        if merge:
            i = [k for k, it in enumerate(st) if "n++" in it.get("name", "")][0]
            st[i]["thickness"] = 35.0
            del st[i + 1]
        d["aperture"] = {"enabled": True, "diameter_um": 8.0}
        return aperture.analyze(Structure.from_dict(d), with_threshold=False, max_modes=1)
    a, b, c = tj(False), tj(True), tj(False, True)
    assert a["taper"]["dn_eff"] == pytest.approx(b["taper"]["dn_eff"], rel=1e-6, abs=1e-9)
    assert a["modes"][0]["lambda"] == pytest.approx(b["modes"][0]["lambda"], abs=1e-6)
    assert c["taper"]["dn_eff"][0] > 10 * a["taper"]["dn_eff"][0]
    d = json.loads(_TPL_1310.read_text())
    for it in d["stack"]:
        if it.get("kind") != "group" and "TJ)" in it["name"]:
            it["aperture"] = {"kind": "air_gap", "taper": {"length_um": 1.0}}
    rows = [r for r in aperture.cross_section(Structure.from_dict(d))["rows"] if r.get("ap")]
    assert len(rows) == 2 and rows[0]["ap"].get("joint") == rows[1]["ap"].get("joint") == 1      # drawn as one wedge


# ------------------------------------------------------------------------------------------------ Fryslie 2013
# S. T. M. Fryslie, M.S. thesis, U. Illinois (2013): 850 nm, 3 x 6 nm GaAs QWs, 1-lambda Al0.3 cavity, 22 / 34 pairs
# Al0.12/Al0.9 GaAs DBRs, one 30 nm Al0.98 oxide between the cavity and the top DBR (taken at the cavity side of the
# first Al0.9 layer; graded interfaces omitted), square apertures. Measured LP01-LP11 splitting (Fig. 4.5):
# 1.12 nm at 3.5 um, 0.48 nm at 6 um. Nothing fitted: the measurement must lie between the splitting computed with
# D = side length and D = equal-area circle (1.128 x side), within 10%.
def _fryslie(D_um):
    from vcsel_sim import materials as M
    lam = 850.0
    n = lambda x: M.index("AlGaAs_Gehrsitz", lam, x).real

    def A(name, x, t, unit="nm", typ="undoped"):
        return Layer(name=name, material="AlGaAs_Gehrsitz", x=x, thickness=t, thickness_unit=unit, layer_type=typ)

    def Q(name):
        return Layer(name=name, index_mode="fixed", n_real=3.65, thickness=6.0, thickness_unit="nm", layer_type="active")
    ox = A("Al0.98 oxide", 0.98, 30.0)
    ox.aperture = {"kind": "oxide"}
    act = [Q("QW"), A("b", 0.3, 8.0), Q("QW"), A("b", 0.3, 8.0), Q("QW")]
    tc = (lam - 3 * 6.0 * 3.65 - 2 * 8.0 * n(0.3)) / n(0.3) / 2
    st = [Group("top", 21, [A("Al0.12", 0.12, 0.25, "waves"), A("Al0.9", 0.9, 0.25, "waves")]),
          A("Al0.12", 0.12, 0.25, "waves"), A("Al0.9", 0.9, (lam / 4 - 30.0 * n(0.98)) / n(0.9)), ox,
          A("cav", 0.3, tc)] + act + [A("cav", 0.3, tc),
          Group("bottom", 34, [A("Al0.9", 0.9, 0.25, "waves"), A("Al0.12", 0.12, 0.25, "waves")])]
    s = Structure(design_wavelength=lam, top=Layer(name="air", material="Air", thickness=0),
                  substrate=Layer(name="GaAs", index_mode="fixed", n_real=3.65, thickness=0), stack=st)
    s.aperture = {"enabled": True, "diameter_um": D_um, "full_solver": True, "full_modes": 2}
    return s


@pytest.mark.parametrize("side, measured", [(3.5, 1.12), (6.0, 0.48)])
def test_fryslie_measured_mode_splitting(side, measured):
    split = []
    for D in (side, 1.1284 * side):
        m = aperture.analyze(_fryslie(D))["modes"]
        split.append(m[0]["lambda_full"] - m[1]["lambda_full"])
    assert 0.9 * split[1] < measured < 1.1 * split[0]


# ------------------------------------------------------------------------------------------------ sidewall roughness
def _hs_mesa(sigma=None, lc=None, Dm=6.0):
    d = json.loads((pathlib.Path(__file__).parent.parent / "examples" / "gaas_850nm_high_speed_chalmers.vcsel.json").read_text())
    for L in d["stack"]:
        if L.get("kind") != "group" and "oxide aperture" in L.get("name", ""):
            L["aperture"] = {"kind": "oxide"}
    m = {"enabled": True, "diameter_um": Dm, "etch_depth_um": 3.5, "fill": {"material": "Air"}}
    if sigma is not None:
        m["roughness"] = {"sigma_nm": sigma, "lc_nm": lc}
    d["aperture"] = {"enabled": True, "diameter_um": 4.0, "mesa": m}
    from vcsel_sim import api
    return api._structure(json.dumps(d))


def test_sidewall_roughness_off_changes_nothing_and_scales_with_sigma_squared():
    smooth = aperture.analyze(_hs_mesa())["modes"][0]
    zero = aperture.analyze(_hs_mesa(0.0, 50.0))["modes"][0]
    assert "alpha_rough" not in smooth and "alpha_rough" not in zero and zero["gth"] == smooth["gth"]
    a5 = aperture.analyze(_hs_mesa(5.0, 50.0))["modes"][0]
    a10 = aperture.analyze(_hs_mesa(10.0, 50.0))["modes"][0]
    assert a10["alpha_rough"] == pytest.approx(4 * a5["alpha_rough"], rel=1e-9) and a5["alpha_rough"] > 0
    # the loss enters tau_p and g_th consistently (g_th scales with the total loss rate)
    rate = 1 / a5["tau_ps"] - 1 / smooth["tau_ps"]
    assert a5["gth"] == pytest.approx(smooth["gth"] * (1 + rate * smooth["tau_ps"]), rel=1e-9)
    assert a5["alpha_rough"] == pytest.approx(rate * 3.5 / aperture.C_NM_PS * 1e7, rel=0.2)     # n_g ~ 3.5
    with pytest.raises(ValueError):
        aperture.analyze(_hs_mesa(5.0, None))


def test_sidewall_roughness_correlation_factor_limits():
    # Lc -> 0: Rayleigh limit, both polarizations radiate fully; long Lc with the source's vertical wave number
    # beyond what the fill can radiate (phase mismatch, as in Payne & Lacey 1994): strongly suppressed
    Fn, Ft = aperture._rough_F(1.0, 1e-3, 2 * np.pi * 3.3 / 850, 850.0)
    assert Fn == pytest.approx(1, abs=1e-3) and Ft == pytest.approx(1, abs=1e-3)
    Fn2, Ft2 = aperture._rough_F(1.0, 400.0, 2 * np.pi * 3.3 / 850, 850.0)
    assert Fn2 < 1e-3 and Ft2 < 1e-3
    # a closer wall scatters more
    assert aperture.analyze(_hs_mesa(5.0, 50.0, 5.0))["modes"][0]["alpha_rough"] > \
        2 * aperture.analyze(_hs_mesa(5.0, 50.0, 6.0))["modes"][0]["alpha_rough"]


# ------------------------------------------------------------------------------- anti-guided (leaky) apertures
def _hashemi(delta, kind="SiO2", D=4.0, full=False):
    """Hashemi et al., Opt. Express 22, 411 (2014), Table 1, type A: a dielectric aperture of thickness delta only
    outside the opening, ITO and the top DBR deposited over it, so the core is a depression: anti-guiding."""
    def F(name, n, t, alpha=0.0, typ="undoped"):
        return Layer(name=name, index_mode="fixed", n_real=n, thickness=t, thickness_unit="nm", absorption=alpha,
                     absorption_mode="manual", layer_type=typ)
    ap = F(f"{kind} aperture", {"SiO2": 1.47, "SiNx": 2.06, "AlN": 2.18}[kind], delta)
    ap.aperture = {"kind": "dielectric"}
    act = [F("barrier", 2.68, 6.0)]
    for _ in range(3):
        act += [F("QW", 3.0, 5.0, typ="active"), F("barrier", 2.68, 6.0)]
    st = [Group("top DBR", 7, [F("TiO2", 2.62, 40.1), F("SiO2", 1.47, 71.4)]),
          F("TiO2", 2.62, 25.0), F("ITO", 2.10, 30.0, 1000.0), ap,
          F("GaN contact", 2.49, 140.0, 10.0), F("AlGaN EBL", 2.42, 20.0), F("GaN", 2.49, 13.0)] + act + \
         [F("GaN", 2.49, 946.6, 10.0),
          Group("bottom DBR", 42, [F("GaN", 2.49, 42.17, 10.0), F("AlInN", 2.3, 45.65, 10.0)])]
    s = Structure(design_wavelength=420.0, top=Layer(name="air", material="Air", thickness=0),
                  substrate=Layer(name="GaN", index_mode="fixed", n_real=2.49, thickness=0), stack=st)
    s.aperture = {"enabled": True, "diameter_um": D, "full_solver": full, "full_modes": 1}
    return s


@pytest.mark.parametrize("kind,delta,dn_paper", [("SiO2", 30, -0.022), ("SiNx", 50, -0.041), ("AlN", 20, -0.019)])
def test_hashemi_antiguide_index_step(kind, delta, dn_paper):
    """Δn_eff of the anti-guided GaN cavities of Hashemi et al. (2014) Fig. 3 (read off the figure, ±0.002)."""
    r = aperture.analyze(_hashemi(delta, kind), with_threshold=False)
    assert r["guiding"] == "anti-guiding"
    assert r["dn_eff"] == pytest.approx(dn_paper, abs=0.002)


def test_hashemi_leaky_threshold_full_solver():
    """SiO2 30 nm, D = 4 µm: Hashemi's 3D threshold gain is ~4540 cm^-1 (Fig. 3). The full solver lands ~1.35x
    above it (as on all nine of their structures, 1.23-1.42x); Stage A's effective-index leakage is ~2x."""
    r = aperture.analyze(_hashemi(30, full=True))
    m = r["modes"][0]
    assert m["leaky"] and m["name"] == "LP01"
    assert 1.15 < m["gth_full"] / 4540 < 1.5
    assert m["gth"] > m["gth_full"]                        # the effective-index estimate overstates the leakage
    assert m["alpha_edge"] > 0


def test_leaky_curves_match_the_table():
    """The quick (coarse) leaky solves behind the mode-versus-diameter curves agree with the full table solve."""
    r = aperture.analyze(_hashemi(30), with_threshold=False, diameters=[3.0, 4.0, 6.0])
    lam = {m["name"]: m["lambda"] for m in r["modes"]}
    v = r["vs_diameter"]
    assert v["lambda"]["LP01"][1] == pytest.approx(lam["LP01"], abs=0.01)
    assert v["lambda"]["LP11"][1] == pytest.approx(lam["LP11"], abs=0.02)
