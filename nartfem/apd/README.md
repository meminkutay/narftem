# nartfem.apd - asphalt pavement distress prediction

`nartfem.apd` predicts the distresses of an asphalt pavement over its design life (bottom-up and
top-down fatigue cracking, AC / base / subgrade rutting, thermal cracking, IRI, with reliability)
from a single JSON input.  The structural responses come from the nartfem nonlinear finite
element engine (`nartfem.axi`, iterated superposition of the axle-group tires, stress-dependent
unbound layers, geogrid confinement) or, for all-linear structures and cross-checks, from a
layered-elastic engine (`nartfem.lea`).  The climate, traffic, |E*| and transfer-function code is
in `nartfem/apd/me_core/`: the files of the UPDAPSAC code (`_UPDAPSAC_MinersLaw/`) that are needed,
copied with only their imports changed.  `nartfem.apd` no longer imports `_UPDAPSAC_MinersLaw`.

Full documentation: `documentation/nartfem-apd_Documentation.docx`.

| module | role |
|---|---|
| `schema.py` | the `nartfem-apd-1` input format (docstring = specification), validation, engine choice |
| `convert_legacy.py` | legacy UPDAPSAC JSON -> `nartfem-apd-1` |
| `legacy_bridge.py` | `nartfem-apd-1` -> the flat `inps` dict of the preprocessor; MATLAB `.hcm` climate files -> cached `.csv.gz` |
| `me_core/` | preprocessor (`UPDAPSAC_STEP1`), traffic, climate (MCLIM), \|E*\|, thermal cracking, transfer functions (`f_njit_functions`), reliability |
| `engine_base.py` | engine interface, tire positions per axle group, analysis points |
| `engine_matlea.py` | layered-elastic engine (reference; all-linear structures); solver `nartfem.lea.MatLEA`, overflow-safe path |
| `engine_nartfem.py` | nartfem FE engine: iterated superposition, mesh/stiffness reuse, profile strain recovery (as strain_app) |
| `distress.py` | Miner's-law loop over months x temperature quintiles x axle groups x load bins; monotone plastic strain |
| `run.py` | driver (CONFIG block / CLI) |

Scripts (`scripts/`): `apd_batch.py` (all inputs of a folder, in parallel), `prep_apd_inputs_v1.py`
(thickness / field sweeps from a template), `apd_plot_output.py`, `apd_plot_compare.py`,
`apd_compare_engines.py`, `apd_make_examples.py`.

```bash
python nartfem/apd/run.py                              # CONFIG block (PyCharm)
python -m nartfem.apd.run examples/apd/FL_AC3_B5_SG4k_GG.apd.json --engine nartfem --years 20 --workers 4
python -m nartfem.apd.convert_legacy legacy_input.json  # legacy -> nartfem-apd-1
python scripts/apd_batch.py                             # folder of inputs
```

Key options (`analysis.response_engine` in the input, overridable from CONFIG/CLI): `engine`
(auto | nartfem | matlea), `load_scaling` (linear | power), `shear` (legacy | tensor), `n_phi`,
`workers`, `mesh_scale`, `subgrade_split_in`, `warm_start`, `rut_monotone`, `strain_recovery`
(profile | element), `domain_width` (default | auto), `matlea_scaled`.

## Known issues

* Strain recovery.  `strain_recovery = "profile"` (default since December 2026) samples the FE
  strains at the radial element centres and interpolates / extrapolates eps_z and gamma_rz in depth
  from the element-row mid-heights.  The earlier `"element"` evaluation returned the mid-height
  value of the element for any depth in it: 3-6 % low at the subgrade top against the exact
  half-space solution; the profile recovery is within 0.1-0.7 % there.
* Remaining FE offset under a stiff AC layer.  With the profile recovery the linear FE solution is
  still 1 % (soft AC) to 3 % (stiff AC) below layered elastic theory at base and subgrade depth, and
  the gap GROWS when the domain is widened (not mesh-scale dependent).  A homogeneous half-space
  shows no such effect.  Probable cause, not yet confirmed: the long, thin 4-node elements of the AC
  layer away from the tire are too stiff in bending.  Until the mesh / element is improved keep
  `domain_width = "default"` and do not set `structure.domain`.

Requirements: numpy, scipy, numba, pandas (legacy preprocessor), matplotlib, nartfem.
