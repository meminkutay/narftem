# How the engines work — the main codes

This explains the **computational layer** of the app: the two solver engines, which files are the
"main codes", and how a request becomes critical strains. The web/server layer (`app.py`,
`app_page.py`) is covered in `app_py_explained.md`; it only calls the single entry point described in
§2 below.

---

## 0. The two engines, and which file is which

| role | engine | main code | kind |
|---|---|---|---|
| **orchestrator / hub** | — | `nartfem_strains.py` | load → model → grid → engine → superpose → strains; batch; engine dispatch |
| **nartfem** | axisymmetric nonlinear FE | `nartfem/axi/` package | finite-element (a Python port of MatFEA); the only engine that does stress-dependent layers |
| **MatLEA** | layered elastic theory | `matlea_strains.py` + `nartfem/lea/matlea_core.py` | closed-form Burmister (vendored, overflow-safe) |

`nartfem_strains.py` is the hub both engines plug into. Each engine's job is reduced to the **same
small interface** (a per-radius radial strain profile), so everything downstream — superposition,
peak-finding, the result dict, the plots — is written once and shared.

```
                              nartfem_strains.run_all / analyze
                                         │
                 ┌───────────────────────┴───────────────────────┐
         engine = "nartfem"                               engine = "matlea"
   _nartfem_profiles(...)                            matlea_profiles(...)   [matlea_strains.py]
         │                                                   │
   nartfem.axi.run / run_multitire                     matlea_core.MatLEA(scaled=True)
         │                                                   │
   Profile(res, ...)  ───────────┐           ┌────────  MatLEAProfile(...)
                                 ▼           ▼
                       {radius: (profile, p_ref)}   ← identical shape, .at(R) interface
                                 │
                            _assemble(...)     ← superposition + peaks + result dict (shared)
```

---

## 1. The unifying idea: one `Profile` per circle radius

Both engines are axisymmetric single-circle solvers. A real load (dual tires, a wide-base footprint)
is a **set of circles**. The app solves each **distinct radius once**, wraps the result in a profile
object, and superposes.

A "profile" is just radial strain curves at the two critical depths, exposing one method:

```python
profile.at(R) -> (eps_r, eps_t, eps_z_subgrade, eps_z_above_interface)   # true strain, tension +, vs radius R
```

- `Profile` (nartfem) — in `nartfem_strains.py`. Samples `nartfem.axi` results at the radial element
  centres; extrapolates the subgrade-interface vertical strain from the first three element rows
  (because an element's value sits at its mid-height).
- `MatLEAProfile` (MatLEA) — in `matlea_strains.py`. Runs `MatLEA` once over a radial grid at the
  three depth rows and interpolates.

Because both expose `.at(R)` with the same sign/units, `_assemble` never needs to know which engine
produced them.

---

## 2. The hub: `nartfem_strains.py`

### Public entry points (what `app.py` calls)
- `run_all(d, log, progress, cancelled, engines) -> {cases, rows, sweep_keys, engines}` — the top call.
  Expands a batch sweep, runs each case on each requested engine, assembles the per-engine results.
- `analyze(d, log, engine) -> result dict` — **one case, one engine**.
- `build_load(load) -> {circles, tires, ...}` and `expand_sweep(d) -> [(label, dict), ...]` — also
  called by `app.py`'s `/api/run` for early validation.
- `InputError` — the "user can fix this" exception; its message goes straight to the page.

### `analyze` — the spine of one case (one engine)
Steps, in order:
1. **`build_load(d["load"])`** → the list of circles `C` (each row `[x, y, radius, pressure]`) plus
   per-tire info. This is where a **footprint** becomes circles: each rib (length × width at one
   pressure) is tiled with equal-area circles by `optimize_circles` — the rule from the MatLEA
   tire-footprint scripts. `single`, `dual`, and explicit `circles` loads are handled here too.
2. **`build_model(d, radius, pressure)`** → a validated `nartfem.axi.Model`; also gives layer
   geometry (`thickness_cum`) and the engine-independent layer validation.
3. **`asphalt_bottom_layer(d, model)`** → the 1-based layer whose bottom is the tensile plane
   (auto-detected from layer names AC/HMA/asphalt, or `output.asphalt_bottom_layer`). Sets the two
   critical depths `z_t` (AC bottom) and `z_c` (subgrade top).
4. **`_grid(d, C, z_c)`** → the x–y evaluation grid, the superposition `reach`, and the FE domain
   `width` (widened beyond the default 40·radius so a footprint's small circles still sit in a big
   enough domain). Engine-independent, so both engines compare on the same grid.
5. **engine dispatch:**
   - `engine == "nartfem"` → `_nartfem_profiles(...)`
   - `engine == "matlea"` → `matlea_profiles(...)` (lazy-imported from `matlea_strains`)
   Each returns `profiles = {radius: (profile, p_ref)}` and an `info` dict.
6. **`_assemble(...)`** → superposition + peak search + the result dict.

### `_assemble` — superposition and critical strains (shared)
For every circle `(cx, cy, a, p)` it takes that radius's profile, forms the radius `R` and angle `θ`
from the circle to each grid point, reads `(er, et, ez, eza)` from `profile.at(R)`, **rotates** the
axisymmetric `(r, t)` strains into Cartesian `(xx, yy, xy)`, scales by pressure `p/p_ref` (linear),
and **sums** over circles. It then finds:
- `eps_xx_max`, `eps_yy_max`, `eps_h_principal_max` at the AC bottom,
- `eps_zz_subgrade` (min, i.e. most compressive) at the subgrade top,
and records the strain-vs-x profiles for the plots. The returned dict carries `critical`, `profile`,
`info`, `nonlinear`, the full `layer_inputs`, and (for nartfem) `info["mesh"]`.

### `run_all` — batch × engines
- `expand_sweep(d)` turns a `sweep` block into a list of `(label, model_dict)` via `_set_param`
  (which resolves `"AC.thickness_in"` / `"load.pressure_psi"` keys). No sweep → one case.
- For each case and each engine it calls `analyze`. **Graceful skip:** if MatLEA raises `InputError`
  on a case it can't do and nartfem is also requested, that engine is recorded as
  `{"skipped": reason}` and the run continues; MatLEA-only on such a case re-raises.
- Each case stores shared fields once and an `engines` map
  `{engine: {critical, profile, info, nonlinear}}`; `summary_row` builds the batch-table row with
  per-engine columns.

### Nonlinear (stress-dependent) handling, inside `_nartfem_profiles`
- **single circle** → `nartfem.axi.run` (the nonlinear FE solution directly).
- **identical circles (dual)** → `nartfem.axi.multitire.run_multitire` (iterated superposition that
  makes the unbound-layer moduli self-consistent with the combined stress field).
- **footprint** → solve the nonlinear **equivalent circle** of each tire, freeze its modulus-vs-depth
  profile (`_frozen_dict` turns the nonlinear layers into `elastic_depth`), then superpose the ribs
  on that frozen structure. This is the one documented approximation; it's logged on every such run.
MatLEA cannot do stress-dependent layers at all (see §4).

---

## 3. The nartfem engine: `nartfem/axi/` (a MatFEA port)

`nartfem.axi` is the axisymmetric nonlinear finite-element engine — a Python port of MatFEA
(Abdollahi & Kutay). The app uses two entry points, `run` and `run_multitire`; the rest of the
package is the pipeline they drive. Main modules (the "main codes" of the FE engine):

| module | role (MatFEA counterpart) |
|---|---|
| `model.py` | `Model`, `Layer`, `Geogrid` dataclasses; `load_model` / `model_from_dict`; `Model.resolved()` applies the MatFEA conventions (seed modulus, K0, residual stress, Mr floor) |
| `mesh.py` | structured graded axisymmetric mesh (`generate`); interfaces and geogrid planes become node rows |
| `elements.py` | `ElementData` — vectorised B/D/K matrices, 4×4 Gauss, π·r integration; `overburden` |
| `assembly.py` | `force_vector` (ring loads), `fixed_dofs` (BCs), `Solver` (SuperLU) |
| `responses.py` | `State`, `.responses()`, `iterate` — stresses/strains, modulus update, the nonlinear iteration (Anderson mixing on ln Mr) |
| `material.py` | resilient-modulus laws (universal / k-θ), floors, residual stress |
| `geogrid.py` | NCHRP 1-50 geogrid confinement (Δσ₃ on the geogrid plane) |
| `results.py` | `Results` — element maps, interpolants (`fe_at`, `interp`), `layer_summary`, plots |
| `run.py` | `run(model)` — the orchestrator that chains the above (mesh → elements → load/BC/solve → responses → iterate → Results) |
| `multitire.py` | `run_multitire(model, tires)` — iterated superposition for identical tires |
| `superpose.py` | `superpose_strains` — tensor superposition of the single-tire field (MEAPA-style) |

What the app uses from a `Results`: `res.fe_at("strain_r"/"strain_z"/..., r, depth, side)` (exact
in-element values, used to build `Profile`), `res.layer_summary(...)` (layer moduli for the info
panel), and `res.mesh` (node lines for the Structure & mesh tab, via `mesh_summary`).

`run` returns the nonlinear fixed point via **Anderson mixing** on `ln(Mr)` (more robust than
MatFEA's plain Picard update, which oscillates for thin AC on soft subgrade). This is why the
nonlinear examples converge where MatFEA reports non-convergence.

---

## 4. The MatLEA engine: `matlea_strains.py` + `nartfem/lea/matlea_core.py`

- **`nartfem/lea/matlea_core.py`** (`nartfem.lea`; moved out of `strain_app/` in December 2026, shared with `nartfem.apd`) — the vendored Burmister layered-elastic solver (the Abdollahi & Kutay Python
  port). `MatLEA(ZCoord, RCoord, CP, CR, E, PR, h_layer, plot_type, scaled)` returns stresses,
  strains and displacements at the requested `(r, z)` points via a Hankel (Bessel) transform.
  - `mat_calculator` builds the layer-coupling matrix per integration frequency; `solvelinsys3`
    solves them; the response block reconstructs the fields.
  - **`scaled=True`** selects the overflow-safe path (`mat_calculator_scaled` + the scaled
    reconstruction) — the MnLayer-style exponential scaling that avoids `exp(+m·h)`. It matches the
    original to ~1e-15; **`scaled=False` (default) is the untouched original algorithm.** See
    `README.md` → "MatLEA overflow fix".
- **`matlea_strains.py`** — the adapter that makes MatLEA look like a nartfem profile:
  - `layer_arrays(model0)` → `(TH, PR, E)`; raises `InputError` if any layer is **not** `elastic`
    (MatLEA needs a constant modulus per layer — this is why stress-dependent cases are skipped).
  - `MatLEAProfile` → runs `MatLEA(..., scaled=True)` once over a radial grid at the three critical
    depths and exposes `.at(R)` (same interface as `Profile`). A finiteness check raises `InputError`
    if a solve still returns non-finite values (now rare, thanks to scaling).
  - `matlea_profiles(...)` → builds one `MatLEAProfile` per distinct radius and the `info` dict; a
    `scaled=False` argument runs everything through the original algorithm instead.

MatLEA is **linear**, so a circle's strains scale exactly with pressure — `_assemble` applies the
`p/p_ref` factor the same way as for nartfem.

---

## 5. Where to make a change

| you want to… | edit |
|---|---|
| add a load type, or change how footprints become circles | `build_load` / `optimize_circles` in `nartfem_strains.py` |
| change the evaluation grid or domain sizing | `_grid` in `nartfem_strains.py` |
| change how critical strains are picked or reported | `_assemble` in `nartfem_strains.py` |
| change the nonlinear footprint approximation | `_frozen_dict` + the footprint branch of `_nartfem_profiles` |
| change the FE solver itself (mesh, elements, iteration) | the matching module in `nartfem/axi/` |
| change the MatLEA low-m quadrature refinement (the subgrade-gap fix) | `MatLEAProfile` in `matlea_strains.py` (and `extra_m` in `nartfem/lea/matlea_core.py`) |
| run MatLEA with the original (unscaled) algorithm | pass `scaled=False` (`matlea_profiles(..., scaled=False)` / `MatLEA(..., scaled=False)`) |
| add a per-engine output field the page shows | add it in `_assemble` (shared) or the engine's `info` (engine-specific) |

---

## 6. End-to-end call graph (engine layer)

```
app.py → ns.run_all(d, engines)
            └─ expand_sweep → [(label, dict)]
            └─ for each case, for each engine:
                 analyze(dd, engine)
                   ├─ build_load → circles C
                   ├─ build_model → Model;  asphalt_bottom_layer → z_t, z_c
                   ├─ _grid → X, Y, reach, width
                   ├─ engine == nartfem:  _nartfem_profiles
                   │        ├─ single      → nartfem.axi.run
                   │        ├─ dual (ident)→ nartfem.axi.multitire.run_multitire
                   │        └─ footprint   → run / run_multitire on equiv circle → _frozen_dict → run per radius
                   │        └─ Profile(res, ...)            → {radius: (profile, p_ref)}
                   │   engine == matlea:  matlea_profiles   [matlea_strains.py]
                   │        └─ MatLEAProfile → matlea_core.MatLEA(scaled=True) → {radius: (profile, p_ref)}
                   └─ _assemble(profiles, ...) → superpose + peaks → result dict
            └─ per-case {engines: {...}} + summary_row
```
