# nartfem Strain Calculator (`strain_app/`)

A small local application around `nartfem.axi` for people who should run nartfem without seeing
or installing the code: paste a model JSON, press Run, read the critical strains.

- `nartfem_strains.py` - the calculation (load definitions, superposition, critical strains, batch sweep)
- `app.py`, `app_page.py`, `app_examples.py` - the application: a local web page served on 127.0.0.1
- `examples/` - the inputs of the Examples menu
- `build_mac.sh`, `build_windows.bat` - make the one-file program for the student
- `HOW_TO_USE.txt` - the one-page instructions that go to the student
- `verification/` - comparison with MatLEA (`verify_vs_matlea.py`, `results.txt`)

## Try it from the source

    python strain_app/app.py            # opens the page in the browser
    python strain_app/app.py --selftest # runs every example once, prints the strains

## Build the program for the student

PyInstaller builds for the operating system it runs on, so build on the kind of computer the
student uses.

    macOS:    bash strain_app/build_mac.sh
    Windows:  double-click strain_app\build_windows.bat

Each script makes its own virtual environment, installs numpy / scipy / pyinstaller, builds
`dist/nartfem_strains(.exe)`, runs the self-test on the packaged file and copies
`HOW_TO_USE.txt` and `examples/` next to it. Send the student the `dist` folder (zipped).

Two Windows builds are provided:

- `build_windows.bat` (PyInstaller): fast (1-2 min). The modules are stored as compiled **bytecode**
  inside the exe - no loose `.py` files, but bytecode can be decompiled by someone who sets out to.
  Fine when the goal is only that the student doesn't casually see the code.
- `build_windows_hidden.bat` (Nuitka): slower (5-15 min), needs internet the first time. Compiles
  every module - `nartfem/` and the app - to **native machine code**, so the exe contains no Python
  source and no bytecode. Use this one to actually keep the engine unreadable. Output goes to
  `dist_hidden/`.

The Nuitka exe starts a little slower (the one-file bootstrap unpacks native libraries to a temp
folder on launch) and is larger, but behaves identically.

The program is not code-signed: Windows shows "Windows protected your PC" (More info -> Run
anyway) and macOS asks for right-click -> Open the first time.

## Input

The nartfem.axi model JSON with an extended `load` block:

| type | entries |
|---|---|
| `single` (default) | `pressure_psi`, `radius_in` (or `load_lb`) |
| `dual` | `pressure_psi`, `radius_in` (or `load_lb` per tire), `spacing_in` |
| `footprint` | `rib_width_in`, `rib_lengths_in`, `rib_pressures_psi`, `groove_width_in` (0), `n_tires` (1 or 2), `tire_spacing_in` |
| `circles` | `circles`: list of `x_in`, `y_in`, `radius_in`, `pressure_psi` |

Optional: `"output": {"asphalt_bottom_layer": n}` and
`"sweep": {"AC.thickness_in": [...], "AC.E_psi": [...], "load.pressure_psi": [...]}` (full factorial, at most 400 runs).

## Method

- Footprint: every rib (length x width at one pressure) becomes a row of equal circles of the same
  area - the rule of `f_optimize_circles` in the FV_MatLEA_*_TireFootprint scripts, with the same
  rib positions (central rib at x = 0, neighbouring rows touching; `groove_width_in` adds a gap).
- One axisymmetric nartfem solution per distinct circle radius, on a domain wide enough for the
  whole footprint (the default 40 x radius would be 30 in for a rib circle), then superposition of
  the strain tensors on an x-y grid; the peaks are searched on that grid.
- Strain recovery: horizontal strains are sampled at the radial element centers. The vertical strain
  at the subgrade interface is extrapolated (quadratic) from the first three element rows, because
  the value inside a 4-node element is the strain at its mid-height. Without this the subgrade strain
  is 3-5 % low against layered elastic theory.
- Stress-dependent layers: single circle = the nonlinear nartfem.axi solution; identical circles
  (dual) = `nartfem.axi.multitire`; footprint = the nonlinear solution of the equivalent circle of
  each tire (same load and contact area) gives a modulus-depth profile under the tire, which is then
  frozen (`elastic_depth` layers) for the rib superposition. The last one is an approximation and is
  written in the log of every such run.

## Structure & mesh tab

The results area has two tabs. **Structure & mesh** shows, for the selected case: the full layer
inputs (thickness, modulus or `k`, Poisson, unit weight), a cross-section diagram with the load and
the tensile/subgrade planes, and the nartfem finite-element mesh. The mesh is a structured graded
grid, so the backend sends only its node r-lines and z-lines (`info.mesh` on the nartfem engine) and
the page draws it in SVG. MatLEA has no mesh (closed-form), so that panel shows a note.

## Engines (nartfem / MatLEA / Both)

The toolbar next to **Run** selects the solver, sent to the backend as `engines`:

- **nartfem** - the axisymmetric FE engine (`nartfem.axi`); the only one that handles stress-dependent
  (`universal` / `ktheta`) layers.
- **MatLEA** - layered elastic theory (`nartfem/lea/matlea_core.py`, the vendored Abdollahi & Kutay port), driven by
  `matlea_strains.py`. It produces the same per-radius `Profile.at(R)` interface as nartfem, so the
  superposition, peak search and plots in `nartfem_strains.py` are shared between the two engines.
- **Both** - runs the two and the page overlays them (MatLEA dashed) with the % difference on the tiles
  and the batch table.

MatLEA requires a constant `E_psi` for every layer, so a case with a stress-dependent or depth-varying
layer is **skipped** (in Both) or **refused** (MatLEA only) with a message. MatLEA can also overflow for a
very small loaded circle under thick/deep layers (the Burmister series); that circle is detected and the
case is skipped the same way. nartfem handles both.

## MatLEA overflow fix (scaled solver)

The vendored `nartfem/lea/matlea_core.py` has an **overflow-safe** code path, selected with `scaled=True`
(the app uses it). The original Burmister assembly forms `exp(+m*h)`, which overflows float64 for a
small loaded radius under thick/deep layers (e.g. footprint rib circles under a 12-in subbase), so
those cases returned `NaN`. The scaled path uses the MnLayer-style change of variables (growing-mode
coefficients referenced to each layer's bottom), so only `exp(-m*h) <= 1` ever appears, in both the
matrix (`mat_calculator_scaled`) and the response reconstruction (the `scaled` branch of `MatLEA`).

It is a pure change of variables: verified to reproduce the original `MatLEA` to ~1e-15 (machine
precision) on all non-overflowing cases, while returning finite, nartfem-tracking results on the
cases that previously failed. **The original algorithm is untouched and still callable** -
`MatLEA(..., scaled=False)` (the default) runs it exactly as before; `matlea_profiles(..., scaled=False)`
drives the app with it.

Separately, the scaled path adds a **low-m quadrature refinement** (`extra_m`, set automatically in
`matlea_strains.MatLEAProfile`) - see the next section. The scaling and the refinement are
independent: `scaled=True` with no `extra_m` still equals the original to ~1e-15.

## MatLEA vs nartfem subgrade gap — fixed (low-m quadrature refinement)

Previously, on footprint (many small circles) loads MatLEA under-predicted the **subgrade** vertical
strain by ~10% vs nartfem (tensile agreed to ~2%). Cause: MatLEA's Hankel-transform m-grid
breakpoints scale as `1/CR` (`ms_zeros = besselzero(0,50)/(3*CR)`), so a small loaded radius pushes
them high and under-resolves the **low-m** region that governs the deep response.

Fix: `MatLEAProfile` (in `matlea_strains.py`) adds a CR-independent fine m-grid over `[0, M_lo]`
(passed to `MatLEA(..., extra_m=...)`), with `M_lo` sized to the shallowest evaluation depth and the
spacing sized to resolve the `J0(m*R)` oscillation at the largest output radius. A convergence study
confirmed the stock grid under-predicts and any reasonable low-m refinement converges to the same
value, which matches nartfem. Result: the footprint subgrade gap is now ~2% (same as single/dual),
and large circles are unchanged (the stock grid is already fine there). Cost: a footprint run takes a
few seconds. The original algorithm (`scaled=False`) keeps the original stock grid.

## Verification against MatLEA (linear structures)

`verification/results.txt`: nartfem is within about 2 % of converged layered elastic theory for the
tensile strains and within about 1-3 % for the subgrade strain, for single circles, dual circles and the
445 / 455 / dual-tire footprints.
