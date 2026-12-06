"""nartfem.lea - layered elastic analysis (Burmister): MatLEA.

``MatLEA(ZCoord, RCoord, CP, CR, E, PR, h_layer, plot_type='', scaled=False, extra_m=None)``
  scaled=False  the original algorithm (Kutay; Python port by Abdollahi), untouched
  scaled=True   overflow-safe change of variables (only exp(-m h) appears); equals the original
                to ~1e-15 where the original does not overflow
  extra_m       optional extra low-m quadrature points (needed for small loaded radii)
Used by strain_app (matlea_strains.py) and by nartfem.apd (engine_matlea.py).
"""
from .matlea_core import MatLEA, besselzero   # noqa: F401
