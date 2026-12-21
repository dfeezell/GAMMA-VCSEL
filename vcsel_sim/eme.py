"""Phase 2 Stage B (optional): full scalar solution of the apertured cavity by eigenmode expansion.

Self-contained and optional. The Stage A effective-frequency model separates the field as Phi(r) psi(z) and so
cannot lose power by diffraction at the aperture: the aperture layer is thin, the field that passes it is not an
eigenmode of the layers above and below, and part of it is scattered into radiation. Here the scalar Helmholtz
equation
        laplacian E + k0^2 eps(r, z) E = 0,     E = E(r, z) cos(l phi)
is solved without that separation, so the threshold includes the aperture's diffraction and scattering loss.

Method (scalar version of the eigenmode expansion / mode matching used by CAMFR, P. Bienstman and R. Baets,
Opt. Quantum Electron. 33, 327 (2001), and in the Bienstman et al. benchmark, IEEE J. Quantum Electron. 37,
1618 (2001)):
* The stack is cut into slices in which eps depends only on r (the union of every lateral zone's layer
  boundaries, measured from the substrate up): inside the aperture, the taper rings, the cladding and (with a
  mesa) the etched region each contribute their own 1D stack.
* Lateral basis: the eigenfunctions of -(1/r)(r f')' + l^2 f / r^2 on 0 <= r <= R, closed by a perfectly
  matched layer (complex coordinate stretching) and a wall at its end, so radiation leaves the domain. The
  operator is discretized by finite volumes (complex-symmetric), and the N lowest eigenfunctions form the basis.
* A slice whose eps is the same at every r is diagonal in that basis (beta_j^2 = k0^2 eps - kt_j^2); the others
  (aperture, wells, taper, etched region) are diagonalized in it. Field and dE/dz are matched at every interface,
  and reflection matrices are carried from the substrate up and from the exit medium down to a reference slice
  next to the active layer (stable recursion r -> P r P).
* Lasing: the round-trip matrix r_below P r_above P has an eigenvalue 1. Its eigenvalue for the wanted mode (picked
  by overlap with the Stage A mode) is driven to 1 by Newton's method in (lambda, g), g the material gain of the
  active layers inside the aperture (the same gain as the 1D and Stage A thresholds).
* Reported: the mode wavelength and threshold gain; the aperture loss is the difference from Stage A,
  expressed as a cold-cavity loss rate.
Limits: scalar (no polarization splitting, as in the benchmark's scalar models); interface roughness of the 1D
model is not included here; the lateral domain and the basis size are chosen automatically (convergence checks
in the tests).
"""
from __future__ import annotations

import numpy as np

from . import laser
from .structure import Structure

C_NM_PS = 2.99792458e5


# ------------------------------------------------------------------------------------------- lateral basis
class LateralBasis:
    """Eigenfunctions of the transverse Laplacian (order l) on [0, R] with a PML [R, R + Lp] and a wall."""

    def __init__(self, l, R_nm, cells=360, n_modes=140, pml_frac=0.25, sigma=0.5):
        self.l = l
        Lp = pml_frac * R_nm
        faces = np.linspace(0.0, R_nm + Lp, cells + 1)
        self.faces_phys = faces
        # complex stretching r~ = r + i * sigma * Lp * ((r - R)/Lp)^3 / 3 * 3 ... (quadratic absorption profile)
        t = np.clip((faces - R_nm) / Lp, 0.0, None)
        fz = faces + 1j * sigma * Lp * t ** 3
        rm, rp = fz[:-1], fz[1:]
        r = 0.5 * (rm + rp)
        wdt = rp - rm
        vol = 0.5 * (rp ** 2 - rm ** 2)
        dc = np.empty(len(r), dtype=complex)
        dc[:-1] = r[1:] - r[:-1]
        dc[-1] = wdt[-1]
        A_d = rp / dc + np.concatenate(([0.0], rm[1:] / dc[:-1])) + l * l * wdt / r
        A_o = -rp[:-1] / dc[:-1]
        Bm = 1 / np.sqrt(vol)
        C = np.diag(A_d * Bm ** 2) + np.diag(A_o * Bm[:-1] * Bm[1:], 1) + np.diag(A_o * Bm[:-1] * Bm[1:], -1)
        kt2, U = np.linalg.eig(C)
        order = np.argsort(np.abs(kt2))[:n_modes]           # the physical (smallest |kt|) modes first
        kt2, U = kt2[order], U[:, order]
        U = U / np.sqrt(np.sum(U * U, axis=0))[None, :]          # unconjugated normalization (u^T u = 1)
        self.kt2, self.U, self.Bm = kt2, U, Bm
        self.r_phys = 0.5 * (faces[:-1] + faces[1:])
        self.area = faces[1:] ** 2 - faces[:-1] ** 2
        self.R = R_nm

    def eps_cells(self, zones):
        """Cell-averaged eps for a slice: zones = [(r_out_nm, eps)] from the axis out (last r_out = inf)."""
        f = self.faces_phys
        out = np.zeros(len(f) - 1, dtype=complex)
        r_in = 0.0
        for (r_out, e) in zones:
            lo, hi = np.maximum(f[:-1], r_in), np.minimum(f[1:], r_out)
            out += np.where(hi > lo, hi ** 2 - lo ** 2, 0.0) / self.area * e
            r_in = r_out
        return out

    def coeffs(self, field_cells):
        """Basis coefficients of a field given at the cell centers (physical, unstretched region)."""
        g = field_cells / self.Bm                     # to the symmetric (B^1/2-scaled) form
        return self.U.T @ g


def _beta(b2):
    """Forward propagation constant: decaying (Im b >= 0) for evanescent modes (Re b2 < 0), and Re b >= 0 for
    propagating ones (Re b2 > 0), which then grow slightly in a gain slice. Flipping a propagating mode by the sign
    of Im b alone turns it into a backward wave when Im b2 is a rounding error below zero; that is harmless in the
    reflection recursion (r -> 1/r consistently), but in a non-uniform reference slice (a pillar etched through the
    active layer) it inverts that mode's round-trip eigenvalue and gives |mu| > 1 in a passive cavity."""
    b2 = b2.astype(complex)
    b = np.sqrt(b2)                                   # principal root: Re b >= 0
    return np.where((b2.real < 0) & (b.imag < 0), -b, b)


# ------------------------------------------------------------------------------------------- the structure
def zone_stacks(zones):
    """zones: [(r_out_nm, Model)] from the axis out. Returns slices bottom-up: [(thickness, [layer index per zone
    or -1 = substrate side / len = top medium])] and the per-zone models. Heights are measured from the substrate."""
    bounds = set()
    tops = []
    for (_, m) in zones:
        zb = np.concatenate([[0.0], np.cumsum(m.d[::-1])])          # interfaces from the substrate up
        bounds.update(np.round(zb, 6).tolist())
        tops.append(zb)
    zs = np.array(sorted(bounds))
    slices = []
    for k in range(len(zs) - 1):
        z0, z1 = zs[k], zs[k + 1]
        if z1 - z0 < 1e-6:
            continue
        zm = 0.5 * (z0 + z1)
        idx = []
        for (zb, (_, m)) in zip(tops, zones):
            L = len(m.d)
            j = int(np.searchsorted(zb, zm) - 1)                       # layer counted from the bottom
            idx.append(L - 1 - j if j < L else -1)                    # -1: above this zone's stack (top medium)
        slices.append((z1 - z0, idx))
    return slices


class Cavity:
    """The apertured cavity at azimuthal order l, ready for round-trip evaluations at (lambda, g)."""

    def __init__(self, zones, l, basis: LateralBasis, active_zone=0):
        self.zones, self.l, self.B = zones, l, basis
        self.slices = zone_stacks(zones)
        self.active_zone = active_zone
        # reference slice: the first slice above the active layer(s) of the core zone
        mc = zones[active_zone][1]
        act = [k for k, (_, idx) in enumerate(self.slices) if idx[active_zone] >= 0 and mc.active[idx[active_zone]]]
        if not act:
            raise ValueError("No active layer in the core stack: the threshold cannot be computed.")
        self.ref = min(max(act) + 1, len(self.slices) - 1)

    def _eps(self, lam, g):
        """Per zone: complex eps of each layer at (lam, g) (gain only in the active zone), top medium, substrate."""
        out = []
        for zi, (_, m) in enumerate(self.zones):
            ns = m.indices(lam, g if zi == self.active_zone else 0.0)
            n = np.array([complex(np.atleast_1d(x)[0]) for x in ns])
            out.append(n ** 2)
        return out

    def _slices_at(self, lam, g):
        k0 = 2 * np.pi / lam
        eps = self._eps(lam, g)
        e_top, e_sub = eps[0][0], eps[0][-1]
        kt2, U = self.B.kt2, self.B.U
        out = []
        cache = {}
        for (d, idx) in self.slices:
            vals = [(eps[zi][1 + j] if j >= 0 else eps[zi][0]) for zi, j in enumerate(idx)]
            key = tuple(np.round(np.array(vals), 12))
            if key in cache:
                out.append((d,) + cache[key])
                continue
            if all(abs(v - vals[0]) < 1e-12 for v in vals):
                ent = (None, _beta(k0 ** 2 * vals[0] - kt2))
            else:
                zs = [(self.zones[i][0], vals[i]) for i in range(len(vals))]
                ec = self.B.eps_cells(zs)
                Q = k0 ** 2 * (U.T * ec[None, :]) @ U - np.diag(kt2)
                b2, V = np.linalg.eig(Q)
                ent = (V, _beta(b2))
            cache[key] = ent
            out.append((d,) + ent)
        return out, _beta(k0 ** 2 * e_sub - kt2), _beta(k0 ** 2 * e_top - kt2)

    @staticmethod
    def _walk(seq, b_out):
        """Reflection matrix (or vector, while every slice is uniform) at the inner face of the last slice in seq,
        coming from a semi-infinite medium with propagation constants b_out (r = 0 there). seq: [(d, V, beta)]
        from the outside in; the last slice is not propagated through."""
        r = np.zeros_like(b_out)
        Vp, bp = None, b_out
        for i, (d, V, b) in enumerate(seq):
            # interface from the previous slice (Vp, bp, reflection r at its inner face) into this one
            if Vp is None and V is None and r.ndim == 1:
                X, Y = 1 + r, (bp / b) * (r - 1)
                r = (X + Y) / (X - Y)
            else:
                Rm = np.diag(r) if r.ndim == 1 else r
                n = len(bp)
                M = np.eye(n) if (Vp is None and V is None) else (np.linalg.solve(V, Vp) if V is not None and Vp is not None
                                                                   else (np.linalg.inv(V) if Vp is None else Vp))
                X = M @ (np.eye(n) + Rm)
                Y = (M * bp[None, :]) @ (Rm - np.eye(n)) / b[:, None]
                r = np.linalg.solve((X - Y).T, (X + Y).T).T
            if i < len(seq) - 1:                                        # propagate to the far face
                P = np.exp(1j * b * d)
                r = P * r * P if r.ndim == 1 else (P[:, None] * r) * P[None, :]
            Vp, bp = V, b
        return r

    def round_trip(self, lam, g):
        """Eigenvalues and eigenvectors of the round-trip matrix at the reference slice."""
        sl, b_sub, b_top = self._slices_at(lam, g)
        k = self.ref
        below = self._walk(sl[:k + 1], b_sub)                 # substrate up to the bottom of the reference slice
        above = self._walk(list(reversed(sl[k:])), b_top)     # exit medium down to its top
        d, V, b = sl[k]
        P = np.exp(1j * b * d)
        Rb = np.diag(below) if below.ndim == 1 else below
        Rt = np.diag(above) if above.ndim == 1 else above
        A = (Rb * P[None, :]) @ (Rt * P[None, :])
        mu, W = np.linalg.eig(A)
        return mu, W, V


def _pick(mu, W, target, mu_weight=0.05):
    """The round-trip eigenvalue of the wanted mode: best overlap with the target, slightly favoring an eigenvalue
    near 1. A leaky mode's Stage A profile is only a rough guide (gain guiding reshapes it), so for those the
    nearness to 1 is weighted more (mu_weight)."""
    if target is None:
        return int(np.argmin(np.abs(mu - 1)))
    ov = np.abs(target.conj() @ W) / (np.linalg.norm(W, axis=0) * np.linalg.norm(target) + 1e-300)
    score = ov - mu_weight * np.abs(mu - 1)
    return int(np.argmax(score))


def _target_in(V, target):
    return target if (V is None or target is None) else np.linalg.solve(V, target)


def cold_lifetime(cav: Cavity, lam0, target=None, max_iter=30, mu_weight=0.05):
    """Cold-cavity photon lifetime (ps) of the mode, gain 0: at the wavelength where its round-trip phase is 0 mod
    2 pi, the field amplitude returns as |mu| after a round trip of duration T = |d phase / d omega|, so the energy
    decays at 1/tau = -2 ln|mu| / T."""
    lam, vec = float(lam0), None

    def ph(lam, vec):
        mu, W, V = cav.round_trip(lam, 0.0)
        if vec is None:
            vec = _target_in(V, target)
        i = _pick(mu, W, vec, mu_weight)
        return mu[i], W[:, i]
    m, vec = ph(lam, None)
    for _ in range(max_iter):
        dl = 1e-4
        m2, _ = ph(lam + dl, vec)
        dphi = np.angle(m2 / m) / dl
        step = -np.angle(m) / dphi
        lam += float(np.clip(step, -0.5, 0.5))
        m, vec = ph(lam, vec)
        if abs(step) < 1e-7:
            break
    m2, _ = ph(lam + 1e-4, vec)
    dphi_dlam = np.angle(m2 / m) / 1e-4
    T = abs(dphi_dlam) * lam ** 2 / (2 * np.pi * C_NM_PS)          # ps
    a = abs(m)
    return float(T / (-2 * np.log(a))) if a < 1 else float("inf")


def solve_mode(cav: Cavity, lam0, g0, target=None, tol=1e-9, max_iter=30, mu_weight=0.05):
    """Newton in (lambda, g) for round-trip eigenvalue 1 of the mode that overlaps `target` (basis coefficients
    at the reference slice). Returns (lambda, g, iterations)."""
    lam, g = float(lam0), float(g0)

    def F(lam, g, vec, first=False):
        mu, W, V = cav.round_trip(lam, g)
        if first:
            vec = _target_in(V, target)
        i = _pick(mu, W, vec, mu_weight)
        return mu[i] - 1.0, W[:, i]
    f, vec = F(lam, g, None, True)
    for it in range(max_iter):
        dl, dg = 1e-4, max(1e-3 * abs(g), 1e-2)
        fl, _ = F(lam + dl, g, vec)
        fg, _ = F(lam, g + dg, vec)
        J = np.array([[((fl - f) / dl).real, ((fg - f) / dg).real], [((fl - f) / dl).imag, ((fg - f) / dg).imag]])
        step = np.linalg.solve(J, -np.array([f.real, f.imag]))
        # trust region: the start (Stage A) is close, so a large jump means another mode was picked up
        cap = max(abs(step[0]) / 0.3, abs(step[1]) / (0.5 * abs(g) + 50.0), 1.0)
        step = step / cap
        s = 1.0
        for _ in range(8):                      # damped: accept a step that lowers |f|
            ln, gn = lam + s * step[0], g + s * step[1]
            fn, vn = F(ln, gn, vec)
            if abs(fn) < abs(f) or s < 0.02:
                break
            s *= 0.5
        lam, g, f, vec = ln, gn, fn, vn
        if abs(s * step[0]) < 1e-7 and abs(s * step[1]) < tol * max(abs(g), 1.0) + 1e-6 and abs(f) < 1e-8:
            return lam, g, it + 1
    if abs(f) > 1e-6:
        raise ValueError(f"no convergence near {lam0:.3f} nm")
    return lam, g, max_iter
