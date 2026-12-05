"""MatLEA (layered elastic theory) as a response engine for the strain app.

Mirrors the nartfem engine: given the circles of a load it returns, per distinct circle radius, a
radial strain profile object with the same ``.at(R) -> (eps_r, eps_t, eps_z_subgrade,
eps_z_above)`` interface that ``nartfem_strains`` superposes.  The post-processing (superposition,
peak search, result dict) in ``nartfem_strains`` is therefore shared between the two engines, so
the browser renders both identically.

MatLEA is layered-elastic (Burmister): every layer needs a constant modulus.  A stress-dependent
(universal / ktheta) or depth-varying (elastic_depth) layer is refused with an InputError.

The MatLEA solver itself is ``nartfem.lea.MatLEA`` (nartfem/lea/matlea_core.py; the Python port by Abdollahi &
Kutay, unchanged - same integration grid as f_MatLEA5.m, so results match the MATLAB MatLEA).
"""
from __future__ import annotations
import math
import warnings
import numpy as np

# Shared input errors with the nartfem engine.
try:
    from nartfem_strains import InputError
except ImportError:                                           # when imported as a package
    from .nartfem_strains import InputError


def _matlea():
    from nartfem.lea import MatLEA           # the solver lives in the nartfem package (nartfem/lea/matlea_core.py)
    return MatLEA


class MatLEAProfile:
    """Radial strain profiles of one MatLEA single-circle solution at the two critical depths.

    Strains are true strain, tension positive (same convention as the nartfem Profile), computed at
    the circle's own pressure ``p_ref``; the caller scales by pressure for circles that share the
    radius but differ in pressure (MatLEA is linear, so that scaling is exact)."""

    def __init__(self, MatLEA, TH, PR, E, a, p_ref, z_t, z_c, n_ac, n_layers, rmax, scaled=True):
        THc = np.cumsum(TH) if TH else np.array([0.0])
        top = np.concatenate([[0.0], THc])                    # top depth of each layer (1-based index -> top[L-1])
        eps = 1e-3                                            # offset from the interface (>> the pick tolerance below)
        rows = [(max(z_t - eps, 0.0), n_ac),                  # AC bottom, asphalt side
                (z_c + eps, n_layers),                        # top of subgrade
                (z_c - eps, max(n_layers - 1, 1))]            # just above the subgrade (layer above)
        z_actual = [r[0] for r in rows]
        z_local = [r[0] - top[r[1] - 1] for r in rows]
        layer = [r[1] for r in rows]
        Z = [z_actual, z_local, layer]
        RC = np.unique(np.concatenate([np.linspace(a * 1e-3, 2 * a, 81),
                                       np.geomspace(2 * a, max(rmax, 2.01 * a), 140)]))
        # Low-m quadrature refinement (scaled path only).  MatLEA's m-grid breakpoints scale as
        # 1/CR, so a small loaded radius pushes them high and under-resolves the low-m region that
        # governs the deep (subgrade) response - the stock grid then under-predicts the subgrade
        # strain by ~10% for footprint circles.  Add a CR-independent fine grid over [0, M_lo] sized
        # to the shallowest evaluation depth (needs the highest m) and the largest output radius
        # (sets the J0(m*R) oscillation spacing).  Harmless for large circles (the stock grid is
        # already fine there); converges the small-circle subgrade strain to the nartfem value.
        extra_m = None
        if scaled:
            z_shallow = max(min(z for z in z_actual if z > 0), 1.0)
            Rmax = max(float(RC.max()), float(a))
            M_lo = float(np.clip(15.0 / z_shallow, 3.0, 30.0))
            dm = min(0.03, np.pi / (4.0 * Rmax))
            N = int(np.clip(M_lo / dm, 120, 500))
            extra_m = np.linspace(1e-3, M_lo, N)
        # MatLEA emits SparseEfficiencyWarning on every solve, and overflow / singular-matrix warnings
        # for a small loaded radius under thick layers (handled by the finiteness check below) - keep them
        # out of the console.
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            out = MatLEA(Z, RC, float(p_ref), float(a), np.asarray(E, float),
                         np.asarray(PR, float), np.asarray(TH, float), None, scaled=scaled, extra_m=extra_m)
        r = np.asarray(out["r"], float); z = np.asarray(out["z"], float)

        def pick(key, z_want):
            m = np.abs(z - z_want) < 1e-7                      # one exact depth row (depths are >= 2e-3 apart)
            rr = r[m]; vv = np.asarray(out[key], float)[m]
            o = np.argsort(rr)
            return rr[o], vv[o]

        self._er = pick("strain_r", z_actual[0])
        self._et = pick("strain_t", z_actual[0])
        self._ez = pick("strain_z", z_actual[1])
        self._eza = pick("strain_z", z_actual[2])
        if not all(np.all(np.isfinite(v[1])) and v[1].size for v in (self._er, self._et, self._ez, self._eza)):
            raise InputError(
                'MatLEA (layered elastic) could not solve circle radius %.3f in on this structure: the Burmister '
                'series overflows for a small loaded radius under thick or deep layers. nartfem handles this case; '
                'for a MatLEA comparison use larger circles, or thinner/fewer deep layers.' % a)

    def at(self, R):
        f = lambda rv: np.interp(R, rv[0], rv[1])
        return f(self._er), f(self._et), f(self._ez), f(self._eza)


def layer_arrays(model0):
    """TH (structural thicknesses), PR, E for every layer; InputError if any layer is not elastic."""
    E, PR, TH = [], [], []
    for i, L in enumerate(model0.layers):
        if L.type != "elastic":
            raise InputError(
                'MatLEA is layered-elastic and needs a constant modulus for every layer, but layer %d '
                '("%s") is type "%s". Run this case with nartfem, or give the layer a constant "E_psi" '
                'and type "elastic".' % (i + 1, L.name, L.type))
        PR.append(float(L.nu)); E.append(float(L.E_psi))
        if i < model0.n_layers - 1:
            TH.append(float(L.thickness_in))
    if min(E) <= 0:
        raise InputError("MatLEA: every layer needs a positive E_psi.")
    return TH, PR, E


def matlea_profiles(d, load, C, radii, model0, n_ac, z_t, z_c, reach, width, log, scaled=True):
    """Return (profiles, info): profiles[radius] = (MatLEAProfile, p_ref).

    ``scaled=True`` uses the overflow-safe MatLEA (works for small circles under deep/thick layers);
    ``scaled=False`` uses the original MatLEA algorithm unchanged."""
    TH, PR, E = layer_arrays(model0)
    MatLEA = _matlea()
    profiles = {}
    for j, a in enumerate(radii):
        p_ref = float(C[np.isclose(C[:, 2], a), 3][0])
        log("MatLEA%s: solving circle radius %.4f in (%d of %d)" % ("" if scaled else " (original)", a, j + 1, radii.size))
        profiles[a] = (MatLEAProfile(MatLEA, TH, PR, E, a, p_ref, z_t, z_c, n_ac, model0.n_layers, reach, scaled=scaled), p_ref)
    info = dict(method="layered elastic theory (MatLEA%s), superposition of %d circle%s"
                       % ("" if scaled else ", original", len(C), "s" if len(C) != 1 else ""),
                converged=True, iterations=0,
                moduli=[dict(layer=i + 1, name=L.name, mean_all=float(L.E_psi), mean_near=float(L.E_psi))
                        for i, L in enumerate(model0.layers)])
    return profiles, info
