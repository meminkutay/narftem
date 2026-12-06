# nartfem-apd: description, status and handoff

Updated December 5, 2026, late night (repository state checked against `git status`; see section 0).
Written for a reader (person or Claude session) who has not seen the code. Repository:
`/Users/Kutay/PycharmProjects/nartfem` (owner: M. Emin Kutay, Michigan Tech CEGE).

Working rules of the owner:
- He commits himself: never commit, never `git add`.
- Keep things separate and reversible: new modules or options, not edits that remove existing paths.
  `matlea` must keep working unchanged for linear structures.
- Ask before any change that alters current results. New behaviour goes behind an option whose
  default is the old behaviour.
- Scripts run from PyCharm with a CONFIG block at the top (file names, options); command-line
  arguments optional.
- Verify every file written to his folders by checksum (silent copy failures happened before).
- Explain non-obvious engineering choices briefly in code comments and in the report; prefer tables.
- He is often short of quota: when he says "don't test" or "don't run", send the code and stop.

Current task: comparison with AASHTOWare Pavement ME Design. `scripts/dgpx_to_apd.py` converts
`.dgpx` inputs, `scripts/apd_compare_pme.py` compares the results with the Pavement ME run output.
Section 5 describes both, the options added for the comparison and what still differs.

## 0. Repository state on December 5, late night (read first)

Uncommitted. The last commit is `7b6389b "before unification of strain_app and the nartfem_apd"`; it
already contains some of the apd changes, so it is not a clean "before" state.

| Change in the working tree | Note |
|---|---|
| `_UPDAPSAC_MinersLaw/`, `examples/`, `matlab/`, `runs/` deleted; `_UPDAPSAC_MinersLaw.zip`, `examples.zip`, `matlab.zip`, `runs.zip` in the repo root (untracked) | Done by the owner. Nothing in `nartfem.apd` imports `_UPDAPSAC_MinersLaw` any more. The example inputs referred to below (`examples/apd/*.apd.json`) are now only inside `examples.zip`. Still pointing at the old folder: `nartfem/apd/convert_legacy.py` (legacy example paths), `scripts/apd_make_examples.py`, `strain_app/verification/verify_vs_matlea.py` (falls back to a `legacy` folder) |
| `nartfem/apd/me_core/` (17 files) | staged (A) |
| `nartfem/lea/` (`matlea_core.py`, `__init__.py`) | UNTRACKED: must be added, otherwise a fresh clone cannot run `matlea`, `strain_app` or `nartfem.apd` |
| `strain_app/matlea_core.py` | deleted (moved to `nartfem/lea/`) |
| `strain_app/nartfem_build.zip` | modified but stale relative to the code |
| `_Pavement_ME_runs_local alias`, `documentation/.DS_Store`, `examples/meapa/other_runs.md` (AD) | staged by mistake; should leave the index |
| `documentation/pme_vs_apd_1_D_IRI_Rutting_diagnosis.md` | staged; first diagnosis of the Pavement ME differences (section 5.5) |
| Modified: `nartfem/apd/{distress,legacy_bridge,run,schema,traffic}.py`, `scripts/{apd_batch,dgpx_to_apd}.py`, new `scripts/{apd_compare_pme,apd_set_climate_folder}.py`, `strain_app/app_page.py` | the work of sections 5 and 6 |

Nothing of the December 5 work has been run on the owner's Mac by Claude: the refactor (`me_core`,
`nartfem/lea`) and the profile strain recovery were tested in Claude's workspace (numba replaced by a
pass-through shim). The owner should run one `matlea` and one `nartfem` case after unpacking or
re-creating a test input.

## 1. What the code is

`nartfem.apd` (apd = asphalt pavement distresses) predicts, month by month over the design life:
bottom-up fatigue cracking (% lane area), top-down fatigue cracking (ft/mile), AC, base and
subgrade rutting (in), thermal cracking (ft/mile) and IRI (in/mile), each also at a reliability
level. It is a mechanistic-empirical procedure of the NCHRP 1-37A type. Only AC over granular base
over subgrade is supported by the new code.

| Stage | Code | Origin |
|---|---|---|
| 1 Preprocessing | `nartfem/apd/me_core/UPDAPSAC_STEP1.py`, called through `nartfem/apd/legacy_bridge.py` | UPDAPSAC code |
| 2 Structural responses | `nartfem/apd/engine_nartfem.py` or `engine_matlea.py` | new |
| 3 Damage accumulation | `nartfem/apd/distress.py` (calls `me_core/f_njit_functions.py`) | new loop, UPDAPSAC transfer functions |
| 4 Reliability | `nartfem/apd/me_core/f_calc_distress_atrel.py` | UPDAPSAC code, unchanged |

`nartfem/apd/me_core/` holds the 17 files of the UPDAPSAC code that the procedure needs, copied on
December 5, 2026 with only their imports changed (relative imports, `boto3` optional) plus the two
numpy >= 2.3 one-line patches (`f_calc_freqMatrix.py`: `Zeff = float(np.sum(...))`;
`f_lin_interp1.py`: `n = int(Idxo[-1][0])`). Later changes for the Pavement ME comparison (option
`round_daily_axles` in `f_rawTraf_to_AXL2.py`) are behind options. The original folder
`_UPDAPSAC_MinersLaw/` (legacy entry point `UPDAPSACPY.py`, legacy example inputs) now exists only
as `_UPDAPSAC_MinersLaw.zip`.

Other packages in the repository: `nartfem/lea` (layered elastic solver `MatLEA`, moved from
`strain_app/`; `from nartfem.lea import MatLEA`; original algorithm with `scaled=False`,
overflow-safe path with `scaled=True`, optional low-m quadrature refinement `extra_m`),
`nartfem/axi` (axisymmetric nonlinear FE engine, a verified port of the MATLAB MatFEA),
`nartfem/solid3d` (3D reference engine), `strain_app/` (strain calculator GUI using `nartfem.axi`
and `nartfem.lea`). Units everywhere: in, psi, lb, pcf, deg F, mph, kN/m.

## 2. How a run works

### Stage 1, preprocessing
1. Traffic: AADTT, class distribution, growth, monthly factors, axles per truck and axle load
   spectra give the number of single, tandem, tridem and quad axle passes per load bin for every
   month of the design life. Each month is split into 5 equal temperature quintiles. By default
   the axles per day of every class and load bin are rounded to integers (see `round_daily_axles`).
2. Sublayering: AC into 0.5, 0.5, 1, 1 ... in sublayers; unbound layers into 2 in sublayers
   (or `sublayers_in`).
3. Analysis depths: 0.99 x AC thickness (bottom-up), 0.5 in (top-down), sublayer mid-depths
   (rutting), subgrade top and 6 in below.
4. Analysis points: 10 transverse positions from the dual-tire centre outward, and along the
   traffic direction at 0, half and full axle spacing for axle groups.
5. Loading frequency per depth from vehicle speed (Odemark effective depth), and a pass-count
   correction for axle groups.
6. Climate: hourly air temperature, wind, sunshine, precipitation and humidity drive a finite
   difference heat model; result is 5 temperature quintiles per sublayer per month (normal
   distribution assumed).
7. AC modulus: |E*|(T, f) from a sigmoidal master curve with global aging, per AC sublayer, month
   and quintile. Unbound moduli are constant all year unless `E_monthly_psi` is given (no moisture
   or freeze-thaw model).
8. Thermal cracking, computed here and independent of the structural engine.

### Stage 2, structural responses
For every month x quintile (1200 cases for 20 years) the structure is solved under one reference
tire: contact pressure = tire pressure, contact radius from a 4500 lb tire (3.455 in at 120 psi).
Axle groups are built by superposition of identical tires: dual tires at +/- dual spacing / 2,
axles at multiples of the axle spacing. Reference axle loads are 18, 36, 54 and 72 kip. Other
load bins are obtained by scaling the strains linearly with load (option `load_scaling`).

| Engine | Method | Use |
|---|---|---|
| `matlea` | Burmister layered elastic (`nartfem.lea.MatLEA`, overflow-safe path), one single-tire solution per case, superposition (`ff_superpose_strains`) | all-linear structures; reference. About 1.5 min for 20 years |
| `nartfem` | axisymmetric FE; unbound moduli from the universal or K-theta model, iterated until consistent with the superposed stresses of all tires of the axle group; NCHRP 1-50 geogrid confinement; Anderson mixing; strains recovered as radial profiles (element centres, Lagrange interpolation over element-row mid-heights within one material) | stress-dependent layers, geogrids |

`engine = "auto"` picks `matlea` when all layers are linear and there is no geogrid.

### Stage 3, damage accumulation
Loop over months, quintiles, axle groups and load bins (`distress.run_miners`).

| Distress | Strain used | Model |
|---|---|---|
| Bottom-up cracking | max of transverse / longitudinal strain at 0.99 h_AC | Nf = b1 k1 C CH eps^-(b2 k2) E^-(b3 k3); Miner's sum with wheel wander (damage profile shifted to 5 wander positions); sigmoid to % |
| Top-down cracking | max principal strain at z <= 0.5 in | same Nf form, CH = 5; sigmoid to ft/mile |
| AC rutting | vertical strain per AC sublayer | eps_p = eps kz b1 10^k1 T^(b2 k2) N^(b3 k3), strain hardening; no wander unless `rut_wander` |
| Base, subgrade rutting | vertical strain per sublayer; subgrade top and 6 in below, exponential with depth | Tseng-Lytton, water content from modulus and ground water depth |
| IRI | all distresses | IRI0 + C1 rut + C2 cracking + C3 thermal + C4 site factor |

`rut_monotone` (default true) keeps plastic strain from decreasing when the strain-hardening update
would lower it (the legacy update let it reset each winter).

### Stage 4, reliability
Standard deviation equations (strings in the input) give each distress at its reliability level.

## 3. Input format `nartfem-apd-1`

One JSON file (`*.apd.json`). Full specification: docstring of `nartfem/apd/schema.py`. Working
examples: `examples/apd/*.apd.json` inside `examples.zip`, and the converted Pavement ME inputs in
`/Users/Kutay/Documents/_Pavement_ME_runs_local/Flexible/Inputs_apd_json/`. A converter should
start from one of those and replace values.

### 3.1 `structure`

`layers` is a list, top to bottom; the last layer is the subgrade (no thickness).

| Field | Layers | Meaning |
|---|---|---|
| `name` | all | free text |
| `type` | all | `ac`, `elastic`, `universal` (k = [k1, k2, k3], k1 dimensionless, NCHRP 1-37A form), `ktheta` (k = [k1_psi, k2]), `elastic_depth` |
| `role` | all | `AC`, `BASE` or `SUB` (optional; derived when absent) |
| `thickness_in` | all but last | layer thickness |
| `nu`, `unit_weight_pcf` | all | Poisson's ratio, unit weight |
| `E_psi` | unbound, subgrade | resilient modulus. Not allowed on an AC layer (AC is viscoelastic: modulus only from the `ac` block). For a `universal` layer it is the value the `matlea` engine uses and the seed of the FE solve |
| `k`, `K0`, `residual_psi`, `Mr_min_psi` | `universal`, `ktheta` | nonlinear constants; defaults 0.5, 3 psi, 1000 psi |
| `geogrids` | unbound | list; `l_in` (height above layer bottom), `delta_in`, `M_kNm`, `vg`, `phi_deg`, `c_psi`, `eps0`, `rho`, `beta`, `m`, `n`, `N` |
| `thermal` | all | `conductivity` (BTU/hr-ft-F), `heat_capacity` (BTU/lb-F) |
| `ac` | AC | see below |
| `p4_pct`, `p200_pct` | subgrade | percent passing No. 4 and No. 200 |
| `role: "SUB"` with a `thickness_in` | layer directly on the subgrade | finite subgrade layer (compacted subgrade): sublayered like a base, rutting with `briS`, reported as subgrade rutting |
| `sublayers_in` | unbound, subgrade | explicit sublayer thicknesses instead of the 2-in rule. On the last layer: finite sublayers of the subgrade (e.g. 24, 24, 24) above the semi-infinite rest; rutting by sublayer there, the exponential only below |
| `E_monthly_psi` | unbound, subgrade | modulus of every month (month 1 = opening month) for the structural analysis; one list, or one list per sublayer of `sublayers_in` (last layer: one more). `matlea` engine only |

`ac` block of an AC layer:

| Field | Meaning |
|---|---|
| `Va_pct`, `Vbeff_pct` | air voids and effective binder content by volume, % |
| `Tref_F` | master curve reference temperature |
| `RTFO` | 0 or 1 flag used by the aging model (one value for all AC layers) |
| `IDT_psi` | indirect tensile strength for thermal cracking |
| `estar` | list of `{temp_F, freq_Hz, estar_psi, phase_deg}`; fitted to the master curve at run time |
| `gstar` | list of `{temp_F, gstar_psi, phase_deg}`; gives the binder A and VTS. Values are in Pa despite the key name (section 6) |
| `mastercurve` | optional, replaces `estar`/`gstar`: `c` = [c1, c2, c3, c4], `aT` = [a1, a2], `A`, `VTS`, optional `phase` (passed on as `PhaseAngCoeff`) |
| `pme_level3` | written by the converter for reference only (Pavement ME Level 3 parameters, fit errors) |

Master curve form used by the code (E in psi, T in deg F, t = 1/f in s):
`log10 E = c1 + c2 / (1 + exp(c3 + c4 log10 tR))`, `log10 tR = log10 t - log10 aT`,
`log10 aT = a1 (T^2 - Tref^2) + a2 (T - Tref)`. With `A` = 0 no aging is applied.

Also in `structure`: `gwt_ft` (ground water depth), `bedrock_depth_in` (1000), optional `domain`
and `solver` (leave `domain` values null).

### 3.2 `traffic`

| Field | Meaning |
|---|---|
| `aadtt` | two-way average annual daily truck traffic, first year |
| `ddf`, `ldf` | directional and lane factors as fractions (0.5, 0.95) |
| `open_month` | month name in capitals, e.g. `"JANUARY"` |
| `speed_mph`, `tire_pressure_psi` | operating speed, tire pressure |
| `dual_spacing_in` | dual tire spacing (12) |
| `axle_spacing_in` | `{tandem, tridem, quad}` |
| `wheel_wander_in` | standard deviation of lateral wander (10) |
| `avg_axle_width_in` | 8.5 |
| `classes`, `class_pct` | 10 names (Class 4 to 13) and percentages summing to 100 |
| `growth` | one `{type: "compound" or "linear", pct}` per class |
| `axles_per_truck` | `{single, tandem, tridem, quad}`, each a list of 10 |
| `mdf` | 12 rows (months, January first) x 10 classes |
| `spectra` | per axle type: `loads_lb` (bin loads), `month_class` (120 pairs [month 1-12, class 4-13], month outer), `pct` (120 rows x number of bins, each row sums to 100, or 0 for a class without that axle type) |

Load bins: single 3000 to 41000 by 1000 lb (39 bins); tandem 6000 to 82000 by 2000 (39); tridem
and quad 12000 to 102000 by 3000 (31).

### 3.3 `climate`

| Field | Meaning |
|---|---|
| `file`, `folder` | hourly climate file. Folder on the owner's Mac: `/Users/Kutay/HCM`, files `CFM-<id>.hcm` on the MERRA-2 grid (MATLAB MAT-files, converted once to a cached `.csv.gz`), or a `.csv.gz` exported by the converter |
| `type` | `MERRA2` (file in deg C, m/s, mm) or `NARR` (deg F, mph, in) |
| `model` | `"Original"` |
| `latitude`, `longitude`, `utc`, `daylight_saving` | station position and time settings |
| `surface_absorptivity` | 0.85 |

File content: 6 columns: date-hour as YYYYMMDDHH, air temperature, wind speed, percent sunshine,
precipitation, relative humidity. Station list: `/Users/Kutay/HCM/MERRA2LIST.csv`; nearest station
by city or coordinates: `/Users/Kutay/HCM/station_finder.html` (generator:
`scripts/make_station_finder.py`; Open-Meteo geocoder and Esri/USGS tiles, since OSM, Nominatim and
CARTO were blocked).

### 3.4 `analysis`

| Field | Meaning |
|---|---|
| `design_life_yr` | integer years |
| `response_engine` | `engine` (auto, nartfem, matlea), `load_scaling` (linear, power), `power_levels`, `shear` (legacy, tensor), `n_phi`, `workers`, `mesh_scale` (1.3), `subgrade_split_in` (6), `warm_start`, `rut_monotone` (true), `strain_recovery` (profile, element), `domain_width` (default, auto), `matlea_scaled` (true), and the comparison options of section 5.2 |
| `thresholds` | list of `{distress, threshold, reliability_pct}`. The ORDER is fixed and read by position: IRI (in/mile); AC Top-Down Fatigue Cracking (ft/mile); AC Bottom-up Fatigue Cracking (%); AC Thermal Cracking (ft/mile); Total Rutting (in); AC Rutting (in); AC Reflective Cracking (%) |
| `stdev_models` | reliability equations as strings; copy from an example |
| `calibration` | `biBu`, `kiBu` (3 each: fatigue b and k), `cTfBu` (3), `biTd`, `kiTd`, `cTfTd`, `briAC`, `kriAC` (3 each: AC rut b and k), `briB`, `briS` (base, subgrade rut), `cIRI` (4), `iriO` (initial IRI), `tCoefK` (thermal cracking). Only these keys are read |

Example values: `biBu` [0.0205, 1.38, 0.88], `kiBu` [3.75, 2.87, 1.46], `cTfBu` [1.31, 2.16, 6000],
`cTfTd` [7.0, 3.5, 1000], `briAC` [0.4, 0.52, 1.36], `kriAC` [-2.45, 3.01, 0.22], `briB` 0.965,
`briS` 0.965, `cIRI` [40, 0.4, 0.008, 0.015], `iriO` 63. The converter takes the values of the
`.dgpx` (bf1 and C2 depend on h_AC; `briS` 0.675 for fine subgrade).

## 4. Running and outputs

| Command | Purpose |
|---|---|
| `python nartfem/apd/run.py` (CONFIG block) or `python -m nartfem.apd.run in.apd.json --engine nartfem --years 20` | one run |
| `python scripts/apd_batch.py --input-dir DIR --engines matlea nartfem --jobs 4 --out DIR/out` | all inputs of a folder, in parallel |
| `python scripts/prep_apd_inputs_v1.py` | sweeps from a template (AC/base thicknesses, `SET_FIELDS`, `SWEEP_FIELDS` with dotted paths such as `traffic.aadtt`, `climate.folder`; names updated by `_rename`) |
| `python scripts/apd_plot_output.py`, `apd_plot_compare.py` | figures with thresholds (IRI 172, BU 20 %, rut 0.5 in, TD 2000 ft/mile, thermal 1000 ft/mile ...); end-of-life bars at mean and reliability; CSV |
| `python scripts/apd_compare_engines.py` | ratio tables between the two engines (`RUN_DIR` = folder with the `-output.json` files; `CASES` without extension) |
| `python scripts/apd_diagnose_cases.py` | per-case strain ratios between two runs from `-cases.json` |
| `python scripts/apd_calc_esal.py` | ESALs of inputs |
| `python scripts/dgpx_to_apd.py`, `apd_compare_pme.py`, `apd_set_climate_folder.py` | Pavement ME comparison (section 5) |

`<name>-<engine>-output.json`: monthly lists (length 12 x years) `FCbu_mo` (%), `FCtd_mo` (ft/mile),
`TC_mo` (ft/mile), `rut_tot_AC_mo`, `rut_tot_BASE_mo`, `rut_tot_SUBG_mo`, `rutTOT_mo` (in), `IRI_mo`
(in/mile); at reliability `fcbuAtRel`, `fctdtAtRel`, `tc_ACAtRel`, `acrutAtRel`, `totrutAtRel`,
`iriAtRel`; `Dbu_cum`, `Dtd_cum` (cumulative damage, 5 values per month); `esal` (AASHTO-93 total,
first year, per year, per axle group, axle totals); `rut_layers_mo` (rutting of every layer);
`options`; `engine`, `engine_stats`; `layer_names`, `sublayer_thickness_in`, `analysis_depths_in`.

`<name>-<engine>-cases.json`: per month x quintile, the AC modulus (top, bottom), the critical
strains per axle group at the reference load (`eps_bu`, `eps_td`, `eps_v_subg`, `eps_v_base`,
`eps_v_ac`), and for `nartfem` the converged layer moduli. Diagnostic only.

Run time on the owner's Mac, 20 years: about 1.5 min with `matlea`, about 3 min linear with
`nartfem`, about 8 min with a stress-dependent base, longer with a geogrid.

## 5. Comparison with Pavement ME

Pavement ME files of the owner: `/Users/Kutay/Documents/_Pavement_ME_runs_local/Flexible/`
(`Inputs_dgpx/`, `Outputs/<case>/` with `Report.json`, `rut.tmp`, `layermodulus.tmp`,
`_modulus.tmp`, `_fatigue.dat` (sublayer temperature quintiles per half month), `*AxleOutput.csv`
(axles per month and load bin), `flexibleResults.txt`, `flexibleESAL.txt`, `.rut`, `.fat` ...;
`Inputs_apd_json/` with `out/` and `out/compare_pme/`). MEPDG documentation PDFs:
`/Users/Kutay/Library/CloudStorage/GoogleDrive-kutay@mtu.edu/My Drive/_Docs/All-Papers-Presentations/Lit-PavementDesign/Lit-MEPDG/MEPDG_Documentation`
(Part 3 Ch. 3 and Appendix GG describe sublayering, subgrade rutting and wander).

### 5.1 Scripts

| Script | Purpose |
|---|---|
| `scripts/dgpx_to_apd.py` | `.dgpx` (XML) to `.apd.json`. New flexible pavements with Level 3 AC over unbound layers; anything else is skipped with a message. CONFIG block: `CLIMATE_SOURCE`, `UNBOUND_SUBLAYERS`, `UNBOUND_MODULI`, `ENGINE_OPTIONS` |
| `scripts/apd_compare_pme.py` | figures and CSV of nartfem-apd output against the Pavement ME run output (`Report.json`, `rut.tmp`, `_modulus.tmp`): distresses, rutting by layer, moduli, trucks, ESALs |
| `scripts/apd_set_climate_folder.py` | rewrites `climate.folder` in a folder of inputs (cluster runs) |

What the converter does: AC master curve = Pavement ME Level 3 curve (delta, alpha, beta, gamma of
the Witczak 1-37A equation, A-VTS of the PG grade, `RTFO` = 1), written as `mastercurve` with a
quadratic fit of the viscosity-based shift factor (|E*| within about 3 to 7 % between 26 and 140 F)
and a phase angle from the slope of the curve; calibration coefficients evaluated for the AC
thickness and MAAT; traffic copied (load bins as above); compacted subgrade kept as a finite `SUB`
layer. The `A` and `vts` fields of a Level 3 dgpx are stale; the PG table is used.
dgpx hourly climate line format: `hour, T (F), precipitation (in), wind (mph), sunshine (%), water
table (ft), humidity (%)`; day header `month day year sunrise sunset radiation`.

### 5.2 Options added for the comparison (defaults = behaviour before December 5)

| Option | Where | Values | Pavement ME equivalent |
|---|---|---|---|
| `round_daily_axles` | `analysis.response_engine` | `true` (default): axles per day of every class and load bin rounded to an integer; `false`: fractional | `false`. At AADTT 387 the rounding removes every tridem and quad and the rare heavy bins (ESALs 652k instead of 810k; bottom-up damage 0.145 -> 0.181 %) |
| `unbound_rut_modulus` | `analysis.response_engine` | `"current"` (default): Tseng-Lytton water content from the modulus of the case; `"input"`: from `E_psi` | `"input"`. With seasonal moduli in both places the higher strain is cancelled by a lower eps0/epsr |
| `rut_wander` | `analysis.response_engine` | `"none"` (default), `"ac"`, `"all"`: mean of the rutting strain profile shifted to the five wander positions | `"ac"` is the closest found (see 5.3); the Pavement ME algorithm itself is not known |
| `sublayers_in` on the last layer | `structure.layers` | finite subgrade sublayers | Pavement ME sublayers the subgrade to about 8 ft (here 8, 4, 24.4, 24.4, 24.4 in), then the exponential. Without it apd's exponential from the subgrade top gives about half the subgrade rutting for the same strains |
| `E_monthly_psi` | `structure.layers` | monthly moduli | the converter copies the Pavement ME moduli (`Report.json`); there is no moisture / frost model in this code |
| climate file from the dgpx | converter, `CLIMATE_SOURCE = "dgpx"` | `climate/PME-<station>-<hash>.csv.gz` next to the inputs, type `NARR`, calendar years kept | the hourly record of the dgpx is the MERRA-2 record with the elevation correction applied (for `1_D`: exactly -6.19 F every hour; wind, rain, sunshine identical) |

Output additions: `rut_layers_mo` (rutting of every layer by month) and `options`.

### 5.3 Result for `1_D__IRI_Rutting` (AC 1.25 + 1.75 + 4 in, base A-1-a 6 in, compacted subgrade A-6 12 in; 20 years, matlea)

| Quantity | Pavement ME | as first converted | all options on | ratio |
|---|---|---|---|---|
| Total rutting (in) | 0.203 | 0.132 | 0.200 | 0.99 |
| AC rutting (in) | 0.026 | 0.065 | 0.021 (0.051 with `rut_wander` none) | 0.79 |
| Base rutting (in) | 0.0194 | 0.0193 | 0.0199 | 1.03 |
| Subgrade rutting (in) | 0.158 | 0.048 | 0.159 | 1.01 |
| Bottom-up damage (%) | 0.192 | 0.145 | 0.218 | 1.14 |
| Bottom-up cracking (%) | 0.0011 | 0.0005 | 0.0016 | 1.46 |
| IRI (in/mile) | 138.1 | 144.4 | 141.6 | 1.03 |
| Thermal cracking (ft/mile) | 56.7 | 0 | 0 | - |
| ESALs | 851k | 652k | 810k | 0.95 |

By layer with all options: AC layers 0.87, 0.78, 0.77; base 1.03; compacted subgrade 1.07; subgrade 1.00.

### 5.4 What still differs

| Topic | Status |
|---|---|
| Wheel wander on AC rutting | Empirical. Without it AC rutting is 1.95 x Pavement ME (2.0-2.2 x even with Pavement ME's own sublayers, temperatures and moduli), with `"ac"` 0.79 x. Pavement ME computes rutting at one transverse position (x = 0 in its `.rut` file) and its algorithm is not reproduced. In the unbound layers Pavement ME shows no wander effect, so `"all"` is not the match |
| Unbound moduli | No moisture or frost model here; the comparison borrows Pavement ME's monthly moduli (subgrade about 5,300 psi most of the year against an input of 8,400; frozen months in the top sublayers). With the constant dgpx value the subgrade strain is about 1.35 x lower |
| Thermal cracking | Not examined; this code gives about zero where Pavement ME gives 57 ft/mile |
| Top-down cracking | Different models (Pavement ME v3: % lane area) |
| Project elevation in the dgpx | `1_D__IRI_Rutting` has 2,549 ft for a station at 782 ft (north-west Ohio); Pavement ME lowered the air temperature by 6.19 F for it. The converter copies that record and prints a warning. Likely an input error in the dgpx; not confirmed |
| AC sublayers | 0.5-0.5-1-1 rule here; Pavement ME: 0.5, 0.75, 1, 0.75, 1, 3 in for this case (see `Report.json`, `_space.dat`) |
| Pavement temperature distribution | normal distribution assumed here, actual distribution in Pavement ME; middle quintiles near the surface 3 to 5 F warmer here |
| ESALs | 5 % lower here with fractional axle counts; formula not compared |
| `nartfem` (FE) engine | `E_monthly_psi` is refused; `sublayers_in` and finite `SUB` layers were tested with `matlea` only |
| IRI site factor | For `MERRA2` climate files the preprocessor passes precipitation in mm and a freezing index in deg C-days to a formula written for inches and deg F-days (`MCLIM_01ReadHCD.ReadHCM`). `NARR`-type files, including the dgpx export, are in the right units. Not changed |
| Other dgpx cases | only `1_D__IRI_Rutting` compared so far |
| Structures | AC over unbound layers only |

### 5.5 Diagnosis notes

`documentation/pme_vs_apd_1_D_IRI_Rutting_diagnosis.md` (also project doc
`claude/pme_vs_apd_1_D_IRI_Rutting_diagnosis.md`) has the step-by-step isolation that led to the
options above: per-step tables (rounding, temperature shift, Pavement ME moduli), the subgrade
reconstruction that matched Pavement ME within 2 to 8 % per layer, and the AC rutting check with
Pavement ME's own sublayers, temperatures and moduli. It was written before the options were
implemented, so its "possible fixes" table is now done except wander (empirical) and thermal
cracking.

## 6. Known issues and open items

| Item | Status |
|---|---|
| FE strain recovery | Fixed December 5. Evaluating eps_z "in the element" returns the element's mid-height value: 3.7 % low at 8 in depth and 5.7 % low at 14 in against the exact half-space solution (MatLEA: within 0.03 %). `strain_recovery = "profile"` (now the default; method of `strain_app`) is within 0.1-0.7 % there. An earlier note blamed a coarse mesh; that was wrong |
| FE offset under a stiff AC layer | Open. With the profile recovery the linear FE solution is still 1 % (soft AC) to 3 % (stiff AC) below MatLEA at base and subgrade depth. Mesh refinement does not change it; widening the domain makes it worse (do not set `structure.domain`, keep `domain_width = "default"`). Probable cause, not confirmed: long thin 4-node elements of the AC layer away from the tire are too stiff in bending. Needs a mesh or element change in `nartfem/axi` |
| Linear case, `nartfem` vs `matlea` (AC 3 in, base 33 ksi, subgrade 4 ksi; 1-year run) | element recovery: bottom-up damage 0.97, top-down 1.01, AC rut 1.01, base rut 0.98, subgrade rut 0.93. Profile recovery: 0.97, 0.94, 1.00, 0.99, 0.97; strain ratios all between 0.96 and 1.01 |
| Wheel wander for AC rutting | legacy `numWander = 1` ("not working properly"); `rut_wander` is an empirical substitute |
| `rut_monotone` guard | added October 11, on by default. Engine comparison of October 10 predates it |
| `gstar_psi` key name | the values are in Pa: the viscosity formula `1000 (G*/10) / sin(d)^4.8628` gives cP only for G* in Pa. Only the key name is wrong |
| `f_construct_EstarMC` with several AC layers | Open. The `layer` dict is created once, outside the loop, so every AC layer gets the master curve of the last one when E* tables are used. The converter avoids it by writing `mastercurve` |
| Shear convention for top-down | `legacy` default; `tensor` is mechanically correct and gives about 45 % lower principal strain where shear dominates |
| `power` load scaling | optional; 1-year test: subgrade rut +13 % |
| `unbGG.a` as geogrid flag in legacy files | assumption, unconfirmed |
| ESAL code, batch and plot scripts | written without a test run by Claude; in use by the owner |
| Transfer functions | legacy calibration; to be recalibrated for `nartfem` strains |
| Stabilized base, existing AC | only in the legacy `UPDAPSACPY.py` (now in `_UPDAPSAC_MinersLaw.zip`); `apd.run` raises `NotImplementedError` |
| References to the deleted folders | `convert_legacy.py`, `apd_make_examples.py`, `strain_app/verification/verify_vs_matlea.py` (section 0) |
| `strain_app/nartfem_build.zip` | stale |
| Git housekeeping | section 0 |

## 7. Suggested next steps (none started)

1. Owner: `git add nartfem/lea`, unstage the stray files, decide whether `examples/` comes back
   (at least a few `.apd.json` test inputs), run one `matlea` and one `nartfem` case.
2. Wander: find Pavement ME's actual algorithm (Appendix GG, Part 3 Ch. 3 only say the response is
   modified for wander) and replace the empirical `rut_wander`.
3. Thermal cracking against Pavement ME (`.tcr`, `thermalCracking.tmp`, `.out` creep compliance).
4. A moisture / frost model for unbound moduli, or keep borrowing Pavement ME's.
5. More dgpx cases through `dgpx_to_apd.py` + `apd_batch.py` + `apd_compare_pme.py`.
6. FE stiff-AC offset in `nartfem/axi`.

## 8. Where things are

| Item | Path |
|---|---|
| Package | `nartfem/apd/` (`schema.py`, `run.py`, `engine_*.py`, `distress.py`, `traffic.py`, `legacy_bridge.py`, `convert_legacy.py`, `README.md`) |
| Preprocessor, climate, materials, transfer functions, reliability | `nartfem/apd/me_core/` |
| Layered elastic solver | `nartfem/lea/matlea_core.py` |
| FE engines | `nartfem/axi/`, `nartfem/solid3d/` |
| Strain calculator app | `strain_app/` (`README.md`, `engines_explained.md`) |
| Example inputs | `examples.zip` (`examples/apd/*.apd.json`); Pavement ME conversions in `_Pavement_ME_runs_local/Flexible/Inputs_apd_json/` |
| Word documentation | `documentation/nartfem-apd_Documentation.docx` (does not yet cover section 5) |
| This file | `documentation/nartfem-apd_STATUS.md`; copy in the claude.ai project "MEAPA" as `claude/nartfem-apd_STATUS.md` |
| Climate files, station list, station finder | `/Users/Kutay/HCM/` |
| Owner's runs | `/Users/Kutay/MEAPARuns/meapa_nartfem/` |
| Pavement ME runs | `/Users/Kutay/Documents/_Pavement_ME_runs_local/Flexible/` |
