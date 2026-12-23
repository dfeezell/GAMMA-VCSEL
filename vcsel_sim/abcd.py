"""Gaussian-beam (ABCD) optics for external and curved-mirror cavities.

Self-contained: used by the VECSEL module and, later, the curved-mirror VCSEL
option. Nothing in the 1D or aperture solvers depends on it.

Conventions
-----------
* Lengths in mm, wavelength in nm (vacuum).
* Reduced ray matrices (Siegman, *Lasers*, ch. 15): a space of length L in a
  medium of index n has B = L/n, a flat interface is the identity, and the
  reduced q-parameter q^ = q/n gives the spot size independent of n:
  Im(1/q^) = -lambda0 / (pi w^2).
* A cavity is a standing-wave line of elements from one end mirror to the other:
  ``[mirror, space, (mirror | lens | slab | space)..., mirror]``.  The round trip
  starts just after reflecting from the first end mirror, runs to the far end,
  reflects and returns.  Fold mirrors are passed twice per round trip.
* A curved mirror has radius ``R_mm`` (> 0 concave toward the beam, None or 0 =
  flat).  At angle of incidence theta it focuses with R cos(theta) in the
  tangential plane and R / cos(theta) in the sagittal plane (Kogelnik et al.,
  IEEE JQE 8, 373 (1972)).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

C_MM_PER_S = 299792458.0e3
PLANES = ("tangential", "sagittal")


def _space(L, n=1.0):
    return np.array([[1.0, L / n], [0.0, 1.0]])


def _lens(f):
    if f is None or f == 0 or math.isinf(f):
        return np.eye(2)
    return np.array([[1.0, 0.0], [-1.0 / f, 1.0]])


def _mirror(R, angle_deg=0.0, plane="tangential"):
    if R is None or R == 0 or math.isinf(R):
        return np.eye(2)
    c = math.cos(math.radians(angle_deg or 0.0))
    Re = R * c if plane == "tangential" else R / c
    return np.array([[1.0, 0.0], [-2.0 / Re, 1.0]])


def element_matrix(el, plane="tangential"):
    """Reduced ABCD matrix of one element for one pass."""
    t = el.get("type")
    if t == "space":
        return _space(float(el["L_mm"]), float(el.get("n", 1.0)))
    if t == "slab":                      # thick plate at normal incidence (chip, spreader)
        return _space(float(el["L_mm"]), float(el.get("n", 1.0)))
    if t == "lens":                      # thin lens, e.g. a thermal lens
        f = el.get("f_mm")
        return _lens(None if f is None else float(f))
    if t == "mirror":
        R = el.get("R_mm")
        return _mirror(None if R in (None, "") else float(R), float(el.get("angle_deg") or 0.0), plane)
    raise ValueError(f"unknown cavity element type {t!r}")


def _check(elements):
    if len(elements) < 3:
        raise ValueError("a cavity needs two end mirrors and at least one space")
    if elements[0].get("type") != "mirror" or elements[-1].get("type") != "mirror":
        raise ValueError("a cavity must start and end with a mirror")
    for el in elements:
        if el.get("type") in ("space", "slab") and float(el["L_mm"]) < 0:
            raise ValueError("lengths must be zero or positive")
        if el.get("type") in ("space", "slab") and float(el.get("n", 1.0)) <= 0:
            raise ValueError("refractive index must be positive")


def round_trip_sequence(elements):
    """Element list in round-trip order, starting after reflection at end 1.

    Returns (element, direction) pairs; direction +1 = toward end 2.
    """
    inner = elements[1:-1]
    seq = [(el, +1) for el in inner] + [(elements[-1], 0)] + [(el, -1) for el in reversed(inner)] + [(elements[0], 0)]
    return seq


def round_trip_matrix(elements, plane="tangential"):
    _check(elements)
    M = np.eye(2)
    for el, _ in round_trip_sequence(elements):
        M = element_matrix(el, plane) @ M
    return M


def optical_length_mm(elements, group=True):
    """One-way optical path length (sum of n L, or n_g L when given and group=True)."""
    s = 0.0
    for el in elements:
        if el.get("type") in ("space", "slab"):
            n = float(el.get("n", 1.0))
            ng = float(el.get("n_g", n)) if group else n
            s += ng * float(el["L_mm"])
    return s


def _eigen_q(M):
    """Self-consistent reduced q (1/q returned) of a round-trip matrix, or None."""
    A, B, C, D = M[0, 0], M[0, 1], M[1, 0], M[1, 1]
    m = 0.5 * (A + D)
    if not (-1.0 < m < 1.0) or abs(B) < 1e-300:
        return None, m
    inv_q = (D - A) / (2.0 * B) - 1j * math.sqrt(1.0 - m * m) / abs(B)
    return inv_q, m


def _propagate(inv_q, Mel):
    """Transform 1/q through a matrix; return new 1/q and the Gouy phase of this step.

    The field picks up 1/(A + B/q); its phase, -arg(A + B/q), is the Gouy shift
    (positive along the beam, atan(L/z_R) for a space of length L from a waist).
    """
    A, B, C, D = Mel[0, 0], Mel[0, 1], Mel[1, 0], Mel[1, 1]
    q = 1.0 / inv_q
    denom = A + B * inv_q                  # field scales as 1/(A + B/q)
    q2 = (A * q + B) / (C * q + D)
    return 1.0 / q2, -math.atan2(denom.imag, denom.real)


def _w_um(inv_q, lam_nm):
    lam_mm = lam_nm * 1e-6
    im = -inv_q.imag
    if im <= 0:
        return float("nan")
    return math.sqrt(lam_mm / (math.pi * im)) * 1e3


def _roc_mm(inv_q):
    re = inv_q.real
    return float("inf") if abs(re) < 1e-15 else 1.0 / re


@dataclass
class PlaneResult:
    stable: bool
    m: float                         # (A + D) / 2 of the round trip
    gouy_rt: float = float("nan")    # round-trip Gouy phase (rad), 0..2 pi
    spots: list = field(default_factory=list)   # per element: dict(index, w_um, roc_mm)
    z_mm: list = field(default_factory=list)    # envelope along the unfolded axis (end 1 -> end 2)
    w_um: list = field(default_factory=list)


def solve_plane(elements, lam_nm, plane="tangential", samples=24):
    """Eigenmode of one transverse plane: stability, spot sizes, Gouy phase, envelope."""
    _check(elements)
    M = round_trip_matrix(elements, plane)
    inv_q0, m = _eigen_q(M)
    res = PlaneResult(stable=inv_q0 is not None, m=float(m))
    if inv_q0 is None:
        return res
    # Gouy phase: accumulate over the whole round trip, one element at a time.
    inv_q = inv_q0
    gouy = 0.0
    for el, _ in round_trip_sequence(elements):
        Mel = element_matrix(el, plane)
        if el.get("type") in ("space", "slab") and samples > 1:
            # split long spaces so each step's phase stays well inside (-pi, pi)
            L, n = float(el["L_mm"]), float(el.get("n", 1.0))
            for _ in range(samples):
                inv_q, dg = _propagate(inv_q, _space(L / samples, n))
                gouy += dg
        else:
            inv_q, dg = _propagate(inv_q, Mel)
            gouy += dg
    res.gouy_rt = float(gouy % (2 * math.pi))
    # Spots at each element and the envelope on the way out (end 1 -> end 2).
    inv_q = inv_q0
    z = 0.0
    res.spots.append({"index": 0, "w_um": _w_um(inv_q, lam_nm), "roc_mm": _roc_mm(inv_q)})
    res.z_mm.append(z)
    res.w_um.append(_w_um(inv_q, lam_nm))
    for i, el in enumerate(elements[1:-1], start=1):
        if el.get("type") in ("space", "slab"):
            L, n = float(el["L_mm"]), float(el.get("n", 1.0))
            for _ in range(samples):
                inv_q, _g = _propagate(inv_q, _space(L / samples, n))
                z += L / samples
                res.z_mm.append(z)
                res.w_um.append(_w_um(inv_q, lam_nm))
        else:
            # beam size at a thin element is the same before and after it
            inv_q, _g = _propagate(inv_q, element_matrix(el, plane))
        res.spots.append({"index": i, "w_um": _w_um(inv_q, lam_nm), "roc_mm": _roc_mm(inv_q)})
    res.spots.append({"index": len(elements) - 1, "w_um": _w_um(inv_q, lam_nm), "roc_mm": _roc_mm(inv_q)})
    return res


def solve_cavity(elements, lam_nm, samples=24, transverse_orders=4):
    """Both planes, free spectral range and transverse-mode frequencies.

    Returns a JSON-friendly dict.  Mode offsets are relative to the TEM00 mode of
    the same longitudinal order, in GHz and as fractions of the FSR (mod 1).
    """
    _check(elements)
    L_opt = optical_length_mm(elements)
    fsr_ghz = C_MM_PER_S / (2.0 * L_opt) * 1e-9 if L_opt > 0 else float("nan")
    out = {"lambda_nm": lam_nm, "L_opt_mm": L_opt, "fsr_ghz": fsr_ghz, "planes": {}}
    for plane in PLANES:
        r = solve_plane(elements, lam_nm, plane, samples)
        out["planes"][plane] = {
            "stable": r.stable, "m": r.m, "gouy_rt_rad": r.gouy_rt if r.stable else None,
            "spots": r.spots, "z_mm": r.z_mm, "w_um": r.w_um,
        }
    pt, ps = out["planes"]["tangential"], out["planes"]["sagittal"]
    out["stable"] = bool(pt["stable"] and ps["stable"])
    modes = []
    if out["stable"]:
        ft, fs = pt["gouy_rt_rad"] / (2 * math.pi), ps["gouy_rt_rad"] / (2 * math.pi)
        for p in range(transverse_orders + 1):
            for q in range(transverse_orders + 1 - p):
                frac = (p * ft + q * fs) % 1.0
                modes.append({"p": p, "q": q, "offset_fsr": frac, "offset_ghz": frac * fsr_ghz})
        out["transverse_spacing_fsr"] = {"tangential": ft, "sagittal": fs}
    out["modes"] = modes
    return out


def two_mirror_closed_form(L_mm, R1_mm, R2_mm, lam_nm, n=1.0):
    """Closed-form two-mirror cavity (Kogelnik and Li 1966; Siegman ch. 19).

    Returns g1, g2, spot radii on both mirrors (um) and round-trip Gouy phase.
    ``R = None`` means a flat mirror.  ``n`` fills the space between mirrors.
    """
    Lr = L_mm / n
    g1 = 1.0 - Lr / R1_mm if R1_mm else 1.0
    g2 = 1.0 - Lr / R2_mm if R2_mm else 1.0
    gg = g1 * g2
    if not (0.0 < gg < 1.0):
        return {"g1": g1, "g2": g2, "stable": False}
    lam_mm = lam_nm * 1e-6
    k = lam_mm * Lr / math.pi
    w1 = math.sqrt(k * math.sqrt(g2 / (g1 * (1 - gg)))) * 1e3
    w2 = math.sqrt(k * math.sqrt(g1 / (g2 * (1 - gg)))) * 1e3
    one_way = math.acos(math.copysign(math.sqrt(gg), g1))
    return {"g1": g1, "g2": g2, "stable": True, "w1_um": w1, "w2_um": w2, "gouy_rt_rad": 2 * one_way}


def pump_overlap(w_mode_um, pump_radius_um, shape="tophat", p=0, q=0, w_y_um=None):
    """Fraction of a Hermite-Gauss mode's power inside the pump spot.

    ``tophat``: uniform disk of radius a.  ``gaussian``: weight exp(-2 r^2 / a^2)
    normalized to 1 on axis (a = 1/e^2 intensity radius of the pump).  For TEM00
    the closed forms are 1 - exp(-2 a^2 / w^2) and a^2 / (a^2 + w^2).
    Higher orders, and elliptical modes (``w_y_um`` = radius in the other plane),
    are integrated numerically on a grid.
    """
    w, a = float(w_mode_um), float(pump_radius_um)
    wy = w if w_y_um is None or not np.isfinite(w_y_um) else float(w_y_um)
    if w <= 0 or a <= 0 or wy <= 0:
        return 0.0
    if p == 0 and q == 0 and abs(wy - w) <= 1e-12 * w:
        if shape == "tophat":
            return 1.0 - math.exp(-2.0 * a * a / (w * w))
        return a * a / (a * a + w * w)
    from numpy.polynomial.hermite import hermval
    n = 401
    lim = (2.5 + 0.5 * math.sqrt(max(p, q) + 1)) * max(w, wy, a / 1.8)
    x = np.linspace(-lim, lim, n)
    X, Y = np.meshgrid(x, x)
    cx = np.zeros(p + 1); cx[p] = 1.0
    cy = np.zeros(q + 1); cy[q] = 1.0
    u = ((hermval(math.sqrt(2) * X / w, cx) * hermval(math.sqrt(2) * Y / wy, cy)) ** 2
         * np.exp(-2 * (X * X / (w * w) + Y * Y / (wy * wy))))
    r2 = X * X + Y * Y
    wt = (r2 <= a * a).astype(float) if shape == "tophat" else np.exp(-2 * r2 / (a * a))
    return float((u * wt).sum() / u.sum())
