"""VECSEL module: chip optics against independent calculations, threshold bookkeeping, layouts."""
import copy
import json
import os
import math

import numpy as np
import pytest

from vcsel_sim import vecsel, tmm, materials, abcd
from vcsel_sim.structure import Structure


def L(name, mat, x, t, unit="waves", typ="undoped", **k):
    return dict(kind="layer", name=name, material=mat, x=x, thickness=t, thickness_unit=unit, layer_type=typ, **k)


def G(name, reps, ch, role="none"):
    return dict(kind="group", name=name, repeats=reps, children=ch, role=role)


AIR = {"name": "Air", "material": "Air", "thickness": 0, "thickness_unit": "nm"}


def chip(spreader=None, back="Au", n_qw=6, dbr=27):
    st = []
    if spreader:
        st.append(L("spreader", spreader, 0, 300000, "nm"))
    st += [L("cap", "AlGaAs", 0, 0.5), L("window", "AlGaAs", 0.3, 0.5),
           G("RPG", n_qw, [L("QW", "InGaAs", 0.2, 8, "nm", "active"), L("barrier", "AlGaAs", 0, 0.5)])]
    if dbr:
        st.append(G("DBR", dbr, [L("AlAs", "AlGaAs", 1, 0.25), L("GaAs", "AlGaAs", 0, 0.25)], "bottom_dbr"))
    return {"design_wavelength": 1000.0, "stack": st, "top": AIR,
            "substrate": {"name": "back", "material": back, "thickness": 0, "thickness_unit": "nm"}}


def design(layout="linear", **k):
    return {"vecsel": {"chip": chip(**k), "layout": layout, "window_nm": 40,
                       "cavity": {"L1_mm": 50, "L2_mm": 60, "angle_deg": 10,
                                  "m1": {"R_mm": 100, "R_pct": 98}, "m2": {"R_mm": 100, "R_pct": 99.5}},
                       "pump": {"shape": "tophat", "radius_um": 150}}}


def test_gain_length_equals_field_integral():
    # d ln R / dg = (1/R) * sum over wells of integral (n_w / n_0) |E|^2 dz  (incident intensity 1)
    v = design()["vecsel"]
    st = vecsel.chip_structure(v)
    for lam0 in (1000.0, 1028.2, 1015.0):
        f = vecsel.chip_field(st, lam0)
        z, E2, n = np.asarray(f["z_nm"]), np.asarray(f["E2"]), np.asarray(f["n"])
        # integrate over the active layers only, layer by layer (trapezoid on the dense sampling)
        acc, z0 = 0.0, 0.0
        for lay in f["layers"]:
            m = (z >= z0 - 1e-9) & (z <= z0 + lay["d_nm"] + 1e-9)
            if lay["active"]:
                zz, ee, nn = z[m], E2[m], n[m]
                o = np.argsort(zz)
                acc += np.trapezoid(nn[o] * ee[o], zz[o]) if hasattr(np, "trapezoid") else np.trapz(nn[o] * ee[o], zz[o])
            z0 += lay["d_nm"]
        R0, _, _ = vecsel.chip_powers(st, np.array([lam0]), 0.0)
        Rp, _, _ = vecsel.chip_powers(st, np.array([lam0]), 1.0)
        Rm, _, _ = vecsel.chip_powers(st, np.array([lam0]), -1.0)
        l_eff_cm = (math.log(Rp[0]) - math.log(Rm[0])) / 2.0
        assert l_eff_cm == pytest.approx(acc * 1e-7 / R0[0], rel=2e-3)


def test_incoherent_spreader_matches_power_sum():
    # air | 300 um diamond | chip: R = R1 + T1^2 R2 / (1 - R1 R2) with R2 the chip seen from diamond
    lam = np.linspace(990, 1010, 5)
    st = vecsel.chip_structure({"chip": chip(spreader="Diamond")})
    R, T, _ = vecsel.chip_powers(st, lam)
    nd = materials.index("Diamond", lam, 0, 0)
    R1 = np.abs((1 - nd) / (1 + nd)) ** 2
    T1 = 1 - R1
    st2 = vecsel.chip_structure({"chip": dict(chip(), top={"name": "D", "material": "Diamond", "thickness": 0,
                                                        "thickness_unit": "nm"})})
    R2, _, _ = vecsel.chip_powers(st2, lam)
    assert R == pytest.approx(np.real(R1 + T1 ** 2 * R2 / (1 - R1 * R2)), rel=1e-12)


def test_coherent_limit_agrees_with_tmm():
    # a chip without thick layers: chip_powers equals the plain transfer matrix
    st = vecsel.chip_structure({"chip": chip()})
    lam = np.linspace(980, 1020, 7)
    fl = st.flatten()
    nl = [st.top.index(lam)] + [f.layer.index(lam, 300.0) for f in fl] + [st.substrate.index(lam)]
    _, _, Rt, _ = tmm.reflection_from_top(nl, [f.thickness_nm for f in fl], lam)
    R, _, _ = vecsel.chip_powers(st, lam, 300.0)
    assert R == pytest.approx(Rt, rel=1e-12)


def test_membrane_lossless_r_plus_t():
    c = chip(dbr=0, back="Air")
    c["stack"] = [L("barrier", "AlGaAs", 0.3, 0.5)] + c["stack"][2:]
    for s in c["stack"]:
        if s.get("kind") == "group":
            s["children"][0]["material"] = "AlGaAs"; s["children"][0]["x"] = 0.0   # no absorbing InGaAs
    st = vecsel.chip_structure({"chip": c})
    lam = np.linspace(1050, 1100, 5)   # below the GaAs gap: lossless
    R, T, Rb = vecsel.chip_powers(st, lam)
    assert R + T == pytest.approx(np.ones_like(lam), abs=1e-9)
    assert Rb == pytest.approx(R, rel=1e-9)     # a lossless stack reflects the same from both sides


@pytest.mark.parametrize("layout", ["linear", "v_end", "v_fold"])
def test_threshold_closes_the_round_trip(layout):
    d = design(layout)
    d["vecsel"]["loss_pct"] = 0.5
    r = vecsel.analyze(d)
    th = r["threshold"]
    st = vecsel.chip_structure(d["vecsel"])
    lam = np.array([th["lasing_nm"]])
    R, _, _ = vecsel.chip_powers(st, lam, th["g_eff_th_cm"])
    els = vecsel.cavity_elements(d["vecsel"], st)
    passes = vecsel._passes(els)
    ichip = r["cavity"]["chip_index"]
    rt = R[0] ** passes[ichip] * (1 - 0.005) ** 2
    for i, e in enumerate(els):
        if e["type"] == "mirror" and not e.get("chip"):
            rt *= (e["R_pct"] / 100) ** passes[i]
    assert rt == pytest.approx(1.0, abs=1e-9)
    # the chip as a fold is met twice per round trip, so it needs about half the gain of the V cavity with the
    # chip at the end (same mirrors)
    if layout == "v_fold":
        g_fold = th["g_eff_th_cm"]
        g_end = vecsel.analyze(design("v_end") | {"vecsel": dict(design("v_end")["vecsel"], loss_pct=0.5)})["threshold"]["g_eff_th_cm"]
        assert g_fold < g_end


def test_transverse_modes_need_more_gain():
    r = vecsel.analyze(design("linear"))
    m = {(x["p"], x["q"]): x for x in r["modes"]}
    assert m[(0, 0)]["g_th_cm"] < m[(1, 0)]["g_th_cm"] < m[(2, 0)]["g_th_cm"]
    w = r["spot_chip_um"]["tangential"]
    assert m[(0, 0)]["gamma_xy"] == pytest.approx(1 - math.exp(-2 * 150 ** 2 / w ** 2), rel=1e-9)


def test_hg10_tophat_overlap_closed_form():
    # HG10 inside a disk of radius a: 1 - (1 + s) e^-s with s = 2 a^2 / w^2
    for a in (60.0, 100.0, 160.0):
        s = 2 * a * a / 100.0 ** 2
        assert abcd.pump_overlap(100.0, a, "tophat", 1, 0) == pytest.approx(1 - (1 + s) * math.exp(-s), abs=3e-4)


def test_vecsel_section_survives_structure_round_trip():
    d = {"name": "x", "design_wavelength": 980, "top": AIR, "substrate": AIR, "stack": [], "vecsel": design()["vecsel"]}
    assert Structure.from_dict(d).to_dict()["vecsel"] == d["vecsel"]
    d2 = dict(d); d2.pop("vecsel")
    assert "vecsel" not in Structure.from_dict(d2).to_dict()


def test_errors():
    with pytest.raises(ValueError):
        vecsel.analyze({"vecsel": {"chip": {"stack": []}}})
    d = design(); d["vecsel"]["layout"] = "ring"
    with pytest.raises(ValueError):
        vecsel.analyze(d)


# ------------------------------------------------------------------ Kuznetsov et al., IEEE JSTQE 5, 561 (1999)
def _kuz():
    import json, os
    p = os.path.join(os.path.dirname(__file__), "..", "examples", "vecsel", "ops_980nm_kuznetsov1999.vecsel.json")
    return {"vecsel": json.load(open(p))["vecsel"]}


def test_kuznetsov_cavity_mode_sizes():
    # Fig. 4: Rc = 25 mm, L = 20 mm -> mode diameter ~115 um on the chip, ~250 um on the output mirror
    r = vecsel.analyze(_kuz())
    w_chip = 2 * r["spot_chip_um"]["tangential"]
    w_out = 2 * r["cavity"]["planes"]["tangential"]["spots"][-1]["w_um"]
    assert w_chip == pytest.approx(115, rel=0.05)
    assert w_out == pytest.approx(250, rel=0.05)


def test_kuznetsov_rpg_confinement_and_threshold():
    # Table I: RPG longitudinal confinement factor 2.0; Eq. (7): R1 R2 T exp(2 Gamma g N_w L_w) = 1
    d = _kuz()
    r = vecsel.analyze(d)
    c, th = r["chip"], r["threshold"]
    lam = np.asarray(c["lam_nm"]); i = int(np.argmin(abs(lam - 980.0)))
    assert c["gamma_z"][i] == pytest.approx(2.0, abs=0.05)
    R1 = c["R"][i]
    ln = math.log(R1 * 0.98 * 0.99)
    g_eq7 = -ln / (2 * 2.0 * 14 * 8e-7)
    assert th["g_eff_cm"][i] == pytest.approx(g_eq7, rel=0.03)


def test_membrane_layout_warns_for_a_mirror_chip():
    # a Bragg-mirror chip on gold does not transmit: the membrane layout must say so instead of a silent "no threshold"
    d = _kuz()
    d["vecsel"].update(layout="membrane", cavity={"L1_mm": 5, "L2_mm": 30, "m1": {"R_pct": 99.9}, "m2": {"R_mm": 50, "R_pct": 98}})
    r = vecsel.analyze(d)
    assert r["cavity"]["stable"]
    assert any("membrane layout needs a chip" in w for w in r["warnings"])


# ------------------------------------------------------------------ Kahle et al., Optica 3, 1506 (2016): AlGaInP MECSEL
def _kahle():
    return json.load(open(os.path.join(os.path.dirname(__file__), "..", "examples", "vecsel",
                                       "mecsel_665nm_kahle2016.vecsel.json")))["vecsel"]


def test_kahle_membrane_thickness_and_resonance():
    v = _kahle()
    st = vecsel.chip_structure(v)
    fl = st.flatten()
    membrane = sum(f.thickness_nm for f in fl if f.layer.material != "Diamond" and "AR" not in f.path)
    assert membrane == pytest.approx(587, abs=1.0)                  # paper: 587 nm designed
    r = vecsel.analyze({"vecsel": v})
    assert r["chip"]["res_nm"] == pytest.approx(665, abs=3)          # paper: designed for 665 nm
    assert r["chip"]["gamma_z_res"] > 1.25                          # RPG: wells at the antinodes


def test_kahle_mode_diameter_at_the_membrane():
    v = _kahle()
    st = vecsel.chip_structure(v)
    r = abcd.solve_cavity(vecsel.cavity_elements(v, st), 657.0)
    assert r["stable"]
    w = r["planes"]["tangential"]["spots"][1]["w_um"]
    assert 2 * w == pytest.approx(76, abs=2)                         # paper: about 76 µm


def test_kahle_coherent_diamond_fringe_spacing():
    v = _kahle()
    v["coherent_spreaders"] = True
    st = vecsel.chip_structure(v)
    lam = np.linspace(656, 658, 4001)
    _, T, _ = vecsel.chip_powers(st, lam, 0.0, back=False)
    pk = np.where((T[1:-1] > T[:-2]) & (T[1:-1] > T[2:]))[0] + 1
    assert np.mean(np.diff(lam[pk])) == pytest.approx(0.16, abs=0.01)  # paper: about 0.16 nm


def test_coherent_option_off_by_default_changes_nothing():
    v = _kahle()
    a = vecsel.analyze({"vecsel": v})
    v["coherent_spreaders"] = False
    b = vecsel.analyze({"vecsel": v})
    assert a["threshold"]["g_eff_th_cm"] == b["threshold"]["g_eff_th_cm"]
    _, T, _ = vecsel.chip_powers(vecsel.chip_structure(v), np.linspace(656, 658, 401), 0.0, back=False)
    assert np.ptp(T) < 0.01                                            # incoherent: no fringes
