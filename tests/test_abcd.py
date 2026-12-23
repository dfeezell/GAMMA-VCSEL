"""Closed-form checks of the ABCD (Gaussian beam) cavity module."""
import math
import random

import numpy as np
import pytest

from vcsel_sim import abcd


def _two(L, R1, R2, n=1.0):
    return [{"type": "mirror", "R_mm": R1}, {"type": "space", "L_mm": L, "n": n}, {"type": "mirror", "R_mm": R2}]


@pytest.mark.parametrize("seed", range(12))
def test_two_mirror_matches_kogelnik_li(seed):
    rnd = random.Random(seed)
    while True:
        L = rnd.uniform(1, 200)
        R1 = rnd.choice([None, rnd.uniform(-400, 400)])
        R2 = rnd.uniform(-400, 400)
        cf = abcd.two_mirror_closed_form(L, R1, R2, 1000.0)
        if cf["stable"] and 0.02 < cf["g1"] * cf["g2"] < 0.98:
            break
    r = abcd.solve_cavity(_two(L, R1, R2), 1000.0)
    t = r["planes"]["tangential"]
    assert r["stable"]
    assert t["spots"][0]["w_um"] == pytest.approx(cf["w1_um"], rel=1e-9)
    assert t["spots"][-1]["w_um"] == pytest.approx(cf["w2_um"], rel=1e-9)
    assert t["gouy_rt_rad"] == pytest.approx(cf["gouy_rt_rad"], rel=1e-9)
    # no fold angle: both planes identical
    s = r["planes"]["sagittal"]
    assert s["spots"][0]["w_um"] == pytest.approx(t["spots"][0]["w_um"], rel=1e-12)


def test_flat_concave_waist_and_unstable():
    # flat chip + R = 100 mm output coupler, L = 50 mm, 1000 nm: w0^2 = (lambda/pi) sqrt(L (R - L))
    r = abcd.solve_cavity(_two(50.0, None, 100.0), 1000.0)
    w0 = math.sqrt(1e-3 / math.pi * math.sqrt(50.0 * 50.0)) * 1e3
    assert r["planes"]["tangential"]["spots"][0]["w_um"] == pytest.approx(w0, rel=1e-12)
    assert not abcd.solve_cavity(_two(101.0, None, 100.0), 1000.0)["stable"]   # L > R
    assert not abcd.solve_cavity(_two(10.0, None, None), 1000.0)["stable"]     # flat-flat (marginal)


def test_round_trip_matrix_unimodular():
    els = [{"type": "mirror"}, {"type": "space", "L_mm": 30}, {"type": "mirror", "R_mm": 75, "angle_deg": 12},
           {"type": "space", "L_mm": 60}, {"type": "lens", "f_mm": 400}, {"type": "space", "L_mm": 20},
           {"type": "mirror", "R_mm": 50}]
    for pl in abcd.PLANES:
        assert np.linalg.det(abcd.round_trip_matrix(els, pl)) == pytest.approx(1.0, abs=1e-12)


def test_slab_reduced_length_and_fsr():
    # a 0.5 mm diamond spreader (n 2.4) inside: same beam as 0.5/2.4 mm of air, but FSR uses n L
    a = abcd.solve_cavity([{"type": "mirror"}, {"type": "slab", "L_mm": 0.5, "n": 2.4},
                           {"type": "space", "L_mm": 40}, {"type": "mirror", "R_mm": 100}], 1000.0)
    b = abcd.solve_cavity(_two(40 + 0.5 / 2.4, None, 100), 1000.0)
    assert a["planes"]["tangential"]["spots"][0]["w_um"] == pytest.approx(b["planes"]["tangential"]["spots"][0]["w_um"], rel=1e-12)
    assert a["L_opt_mm"] == pytest.approx(40 + 0.5 * 2.4)
    assert a["fsr_ghz"] == pytest.approx(299792458e3 / (2 * (40 + 1.2)) * 1e-9)


def test_fold_mirror_astigmatism():
    # V cavity: flat end - L1 - fold (R, theta) - L2 - flat end. Each plane equals an unfolded
    # cavity with a lens of focal length R cos(theta)/2 (tangential) or R/(2 cos(theta)) (sagittal).
    R, th, L1, L2 = 100.0, 10.0, 30.0, 45.0
    els = [{"type": "mirror"}, {"type": "space", "L_mm": L1}, {"type": "mirror", "R_mm": R, "angle_deg": th},
           {"type": "space", "L_mm": L2}, {"type": "mirror"}]
    r = abcd.solve_cavity(els, 1000.0)
    assert r["stable"]
    c = math.cos(math.radians(th))
    for plane, f in (("tangential", R * c / 2), ("sagittal", R / c / 2)):
        ref = abcd.solve_cavity([{"type": "mirror"}, {"type": "space", "L_mm": L1}, {"type": "lens", "f_mm": f},
                                 {"type": "space", "L_mm": L2}, {"type": "mirror"}], 1000.0)["planes"]["tangential"]
        got = r["planes"][plane]
        assert got["spots"][0]["w_um"] == pytest.approx(ref["spots"][0]["w_um"], rel=1e-12)
        assert got["gouy_rt_rad"] == pytest.approx(ref["gouy_rt_rad"], rel=1e-12)
    assert r["planes"]["tangential"]["spots"][0]["w_um"] != pytest.approx(r["planes"]["sagittal"]["spots"][0]["w_um"], rel=1e-3)


def test_transverse_mode_offsets():
    r = abcd.solve_cavity(_two(50.0, None, 100.0), 1000.0, transverse_orders=2)
    frac = r["transverse_spacing_fsr"]["tangential"]
    assert frac == pytest.approx(math.acos(math.sqrt(0.5)) * 2 / (2 * math.pi))   # g1 g2 = 0.5
    m = {(x["p"], x["q"]): x["offset_fsr"] for x in r["modes"]}
    assert m[(1, 1)] == pytest.approx((2 * frac) % 1)


def test_pump_overlap_closed_forms():
    assert abcd.pump_overlap(100, 100, "tophat") == pytest.approx(1 - math.exp(-2))
    assert abcd.pump_overlap(100, 100, "gaussian") == pytest.approx(0.5)
    # higher orders spread out, so they overlap a fixed spot less
    assert abcd.pump_overlap(100, 120, "tophat", 1, 0) < abcd.pump_overlap(100, 120, "tophat", 0, 0)
    # any mode sits entirely inside a very large spot
    assert abcd.pump_overlap(50, 1000, "tophat", 2, 1) == pytest.approx(1.0, abs=1e-6)
