# nartfem-apd: description, status and handoff

Updated December 5, 2026. Written for a reader (person or Claude session) who has not seen the
code. Repository: `/Users/Kutay/PycharmProjects/nartfem` (owner: M. Emin Kutay, Michigan Tech CEGE).
Working rules of the owner: he commits himself (never commit), scripts run from PyCharm with a
CONFIG block at the top, verify files written to his folders by checksum, ask before any change
that alters results.

Intended next task: convert AASHTOWare Pavement ME Design inputs (`.dgpx`) to the JSON input of
this code and compare the predictions. Section 5 lists what the converter must produce and where
the two programs differ.

## 1. What the code is

`nartfem.apd` (apd = asphalt pavement distresses) predicts, month by month over the design life:
bottom-up fatigue cracking (% lane area), top-down fatigue cracking (ft/mile), AC, base and
subgrade rutting (in), thermal cracking (ft/mile) and IRI (in/mile), each also at a reliability
level. It is a mechanistic-empirical procedure of the NCHRP 1-37A type. Only AC over granular base
over subgrade is supported by the new code.

| Stage | Code | Origin |
|---|---|---|
| 1 Preprocessing | `_UPDAPSAC_MinersLaw/UPDAPSAC_STEP1.py`, called through `nartfem/apd/legacy_bridge.py` | legacy, unchanged |
| 2 Structural responses | `nartfem/apd/engine_nartfem.py` or `engine_matlea.py` | new |
| 3 Damage accumulation | `nartfem/apd/distress.py` (calls legacy `f_njit_functions.py`) | new loop, legacy transfer functions |
| 4 Reliability | `_UPDAPSAC_MinersLaw/f_calc_distress_atrel.py` | legacy, unchanged |

Other packages in the repository: `nartfem/axi` (axisymmetric nonlinear FE engine, a verified port
of the MATLAB MatFEA), `nartfem/solid3d` (3D reference engine). Units everywhere: in, psi, lb, pcf,
deg F, mph, kN/m.

## 2. How a run works

### Stage 1, preprocessing
1. Traffic: AADTT, class distribution, growth, monthly factors, axles per truck and axle load
   spectra give the number of single, tandem, tridem and quad axle passes per load bin for every
   month of the design life. Each month is split into 5 equal temperature quintiles.
2. Sublayering: AC into 0.5, 0.5, 1, 1 ... in sublayers; unbound layers into 2 in sublayers.
3. Analysis depths: 0.99 x AC thickness (bottom-up), 0.5 in (top-down), sublayer mid-depths
   (rutting), subgrade top and 6 in below.
4. Analysis points: 10 transverse positions from the dual-tire centre outward, and along the
   traffic direction at 0, half and full axle spacing for axle groups.
5. Loading frequency per depth from vehicle speed (Odemark effective depth), and a pass-count
   correction for axle groups.
6. Climate: hourly air temperature, wind, sunshine, precipitation and humidity drive a finite
   difference heat model; result is 5 temperature quintiles per sublayer per month.
7. AC modulus: |E*|(T, f) from a sigmoidal master curve with global aging, per AC sublayer, month
   and quintile. Unbound moduli are constant all year (no moisture or freeze-thaw adjustment).
8. Thermal cracking, computed here and independent of the structural engine.

### Stage 2, structural responses
For every month x quintile (1200 cases for 20 years) the structure is solved under one reference
tire: contact pressure = tire pressure, contact radius from a 4500 lb tire (4.886 in at 120 psi).
Axle groups are built by superposition of identical tires: dual tires at +/- dual spacing / 2,
axles at multiples of the axle spacing. Reference axle loads are 18, 36, 54 and 72 kip. Other
load bins are obtained by scaling the strains linearly with load (option `load_scaling`).

| Engine | Method | Use |
|---|---|---|
| `matlea` | Burmister layered elastic, one single-tire solution per case, superposition | all-linear structures; reference |
| `nartfem` | axisymmetric FE; unbound moduli from the universal or K-theta model, iterated until consistent with the superposed stresses of all tires of the axle group; NCHRP 1-50 geogrid confinement; strains evaluated inside the elements | stress-dependent layers, geogrids |

`engine = "auto"` picks `matlea` when all layers are linear and there is no geogrid.

### Stage 3, damage accumulation
Loop over months, quintiles, axle groups and load bins.

| Distress | Strain used | Model |
|---|---|---|
| Bottom-up cracking | max of transverse / longitudinal strain at 0.99 h_AC | Nf = b1 k1 C CH eps^-(b2 k2) E^-(b3 k3); Miner's sum with wheel wander; sigmoid to % |
| Top-down cracking | max principal strain at z <= 0.5 in | same Nf form, CH = 5; sigmoid to ft/mile |
| AC rutting | vertical strain per AC sublayer | eps_p = eps kz b1 10^k1 T^(b2 k2) N^(b3 k3), strain hardening |
| Base, subgrade rutting | vertical strain per sublayer; subgrade top and 6 in below | Tseng-Lytton, water content from modulus and ground water depth |
| IRI | all distresses | IRI0 + C1 rut + C2 cracking + C3 thermal + C4 site factor |

### Stage 4, reliability
Standard deviation equations (strings in the input) give each distress at its reliability level.

## 3. Input format `nartfem-apd-1`

One JSON file. Full specification: docstring of `nartfem/apd/schema.py`. Working examples:
`examples/apd/*.apd.json`. A converter should start from one of those and replace values.

### 3.1 `structure`

`layers` is a list, top to bottom; the last layer is the subgrade (no thickness).

| Field | Layers | Meaning |
|---|---|---|
| `name` | all | free text |
| `type` | all | `ac`, `elastic`, `universal` (k = [k1, k2, k3], k1 dimensionless, NCHRP 1-37A form), `ktheta` (k = [k1_psi, k2]), `elastic_depth` |
| `role` | all | `AC`, `BASE` or `SUB` (optional; derived when absent) |
| `thickness_in` | all but last | layer thickness |
| `nu`, `unit_weight_pcf` | all | Poisson's ratio, unit weight |
| `E_psi` | unbound, subgrade | resilient modulus. Not allowed on an AC layer. For a `universal` layer it is the value the `matlea` engine uses and the seed of the FE solve |
| `k`, `K0`, `residual_psi`, `Mr_min_psi` | `universal`, `ktheta` | nonlinear constants; defaults 0.5, 3 psi, 1000 psi |
| `geogrids` | unbound | list; `l_in` (height above layer bottom), `delta_in`, `M_kNm`, `vg`, `phi_deg`, `c_psi`, `eps0`, `rho`, `beta`, `m`, `n`, `N` |
| `thermal` | all | `conductivity` (BTU/hr-ft-F), `heat_capacity` (BTU/lb-F) |
| `ac` | AC | see below |
| `p4_pct`, `p200_pct` | subgrade | percent passing No. 4 and No. 200 |

`ac` block of an AC layer:

| Field | Meaning |
|---|---|
| `Va_pct`, `Vbeff_pct` | air voids and effective binder content by volume, % |
| `Tref_F` | master curve reference temperature |
| `RTFO` | 0 or 1 flag used by the aging model (one value for all AC layers) |
| `IDT_psi` | indirect tensile strength for thermal cracking |
| `estar` | list of `{temp_F, freq_Hz, estar_psi, phase_deg}`; fitted to the master curve at run time |
| `gstar` | list of `{temp_F, gstar_psi, phase_deg}`; gives the binder A and VTS. The numbers in the examples are of Pa magnitude (1.4e7 at 40 F); the key name says psi. Unit not verified, see section 6 |
| `mastercurve` | optional, replaces `estar`/`gstar`: `c` = [c1, c2, c3, c4], `aT` = [a1, a2], `A`, `VTS` |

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
| `classes`, `class_pct` | 10 names (Class 4 to 13) and percentages summing to 100 |
| `growth` | one `{type: "compound" or "linear", pct}` per class |
| `axles_per_truck` | `{single, tandem, tridem, quad}`, each a list of 10 |
| `mdf` | 12 rows (months, January first) x 10 classes |
| `spectra` | per axle type: `loads_lb` (bin loads), `month_class` (120 pairs [month 1-12, class 4-13], month outer), `pct` (120 rows x number of bins, each row sums to 100) |

Load bins in the examples: single 3000 to 41000 by 1000 lb (39 bins); tandem 6000 to 82000 by 2000
(39); tridem and quad 12000 to 102000 by 3000 (31).

### 3.3 `climate`

| Field | Meaning |
|---|---|
| `file`, `folder` | hourly climate file. Folder on the owner's Mac: `/Users/Kutay/HCM`, files `CFM-<id>.hcm` on the MERRA-2 grid |
| `type` | `MERRA2` (file in deg C, m/s, mm) or `NARR` (deg F, mph, in) |
| `model` | `"Original"` |
| `latitude`, `longitude`, `utc`, `daylight_saving` | station position and time settings |
| `surface_absorptivity` | 0.85 |

File content: 6 columns: date-hour as YYYYMMDDHH, air temperature, wind speed, percent sunshine,
precipitation, relative humidity. The `.hcm` files are MATLAB MAT-files; the code converts them to
`.csv.gz` once and caches them. Station list: `/Users/Kutay/HCM/MERRA2LIST.csv`; nearest station
by city or coordinates: `/Users/Kutay/HCM/station_finder.html`.

### 3.4 `analysis`

| Field | Meaning |
|---|---|
| `design_life_yr` | integer years |
| `response_engine` | `engine` (auto, nartfem, matlea), `load_scaling` (linear, power), `shear` (legacy, tensor), `n_phi`, `workers`, `mesh_scale` (1.3), `subgrade_split_in` (6), `warm_start`, `rut_monotone` (true) |
| `thresholds` | list of `{distress, threshold, reliability_pct}`. The ORDER is fixed and read by position: IRI (in/mile); AC Top-Down Fatigue Cracking (ft/mile); AC Bottom-up Fatigue Cracking (%); AC Thermal Cracking (ft/mile); Total Rutting (in); AC Rutting (in); AC Reflective Cracking (%) |
| `stdev_models` | reliability equations as strings; copy from an example |
| `calibration` | `biBu`, `kiBu` (3 each: fatigue b and k), `cTfBu` (3), `biTd`, `kiTd`, `cTfTd`, `briAC`, `kriAC` (3 each: AC rut b and k), `briB`, `briS` (base, subgrade rut), `cIRI` (4), `iriO` (initial IRI), `tCoefK` (thermal cracking) |

Example values: `biBu` [0.0205, 1.38, 0.88], `kiBu` [3.75, 2.87, 1.46], `cTfBu` [1.31, 2.16, 6000],
`cTfTd` [7.0, 3.5, 1000], `briAC` [0.4, 0.52, 1.36], `kriAC` [-2.45, 3.01, 0.22], `briB` 0.965,
`briS` 0.965, `cIRI` [40, 0.4, 0.008, 0.015], `iriO` 63. These look like Pavement ME global
coefficients; check them against the calibration set of the `.dgpx` file being compared.

## 4. Running and outputs

| Command | Purpose |
|---|---|
| `python nartfem/apd/run.py` or `python -m nartfem.apd.run in.apd.json --engine nartfem --years 20` | one run |
| `python scripts/apd_batch.py --input-dir DIR --engines matlea nartfem --jobs 4 --out DIR/out` | all inputs of a folder |
| `python scripts/prep_apd_inputs_v1.py` | sweeps from a template (thicknesses, `SET_FIELDS`, `SWEEP_FIELDS` with dotted paths) |
| `python scripts/apd_plot_output.py`, `apd_plot_compare.py` | figures with thresholds; end-of-life bars and CSV |
| `python scripts/apd_compare_engines.py` | ratio tables between the two engines |
| `python scripts/apd_diagnose_cases.py` | per-case strain ratios between two runs |
| `python scripts/apd_calc_esal.py` | ESALs of inputs |

`<name>-<engine>-output.json`: monthly lists (length 12 x years) `FCbu_mo` (%), `FCtd_mo` (ft/mile),
`TC_mo` (ft/mile), `rut_tot_AC_mo`, `rut_tot_BASE_mo`, `rut_tot_SUBG_mo`, `rutTOT_mo` (in), `IRI_mo`
(in/mile); at reliability `fcbuAtRel`, `fctdtAtRel`, `tc_ACAtRel`, `acrutAtRel`, `totrutAtRel`,
`iriAtRel`; `Dbu_cum`, `Dtd_cum` (cumulative damage, 5 values per month); `esal` (AASHTO-93 total,
first year, per year, per axle group); `engine`, `engine_stats`.

`<name>-<engine>-cases.json`: per month x quintile, the AC modulus, the critical strains per axle
group at the reference load, and for `nartfem` the converged layer moduli. Diagnostic only.

Run time on the owner's Mac, 20 years: about 3 min linear with `nartfem`, about 8 min with a
stress-dependent base, longer with a geogrid.

## 5. Converting Pavement ME (`.dgpx`) inputs: what is needed

`.dgpx` is an XML file. No converter exists yet. Suggested approach: copy
`examples/apd/FL_AC3_B5_SG4k_noGG.apd.json` and overwrite the fields below.

| Target field | Pavement ME source | Note |
|---|---|---|
| layer thicknesses, `nu`, `unit_weight_pcf`, `thermal` | layer properties | direct |
| AC `Va_pct`, `Vbeff_pct` | volumetrics | direct |
| AC `estar` or `mastercurve` | Level 1: E* table. Level 2/3: no table in the file | for Level 2/3 compute E* (Witczak) or supply `mastercurve` with `A`, `VTS` of the binder grade |
| AC `gstar` | Level 1 binder G* table | or `A`, `VTS` through `mastercurve` |
| AC `IDT_psi`, `tCoefK` | tensile strength, thermal contraction | used for thermal cracking only |
| unbound and subgrade `E_psi` | resilient modulus | constant in this code; Pavement ME adjusts it seasonally |
| `k`, `geogrids` | not in Pavement ME | keep layers `elastic` for a like-for-like comparison |
| `p4_pct`, `p200_pct`, `gwt_ft` | gradation, water table depth | direct |
| `aadtt`, `ddf`, `ldf`, `speed_mph`, `class_pct`, `growth`, `mdf`, `axles_per_truck` | traffic inputs | Pavement ME gives `ddf`, `ldf` in percent; this code wants fractions |
| `spectra` | axle load distribution (ALDF) | same months x classes x load bins layout as the examples; confirm bin limits |
| `tire_pressure_psi`, `dual_spacing_in`, `axle_spacing_in`, `wheel_wander_in` | axle configuration | direct |
| `climate` | station, latitude, longitude | pick the nearest `CFM-*.hcm`; the weather data are not the same source as Pavement ME |
| `design_life_yr`, `open_month`, `iriO`, thresholds, reliability | project and criteria | keep the fixed threshold order |
| `calibration` | calibration coefficients | map b and k values; see example values in 3.4 |

Known differences that will show up in a comparison with Pavement ME:

| Topic | This code | Effect |
|---|---|---|
| Unbound moduli | constant all year | no seasonal softening or freezing |
| Climate | MERRA-2 hourly file and its own heat model | pavement temperatures differ |
| Temperature bins | 5 quintiles per month | same idea as Pavement ME |
| Top-down cracking | principal strain at z <= 0.5 in, legacy shear convention | not the Pavement ME v3 top-down model |
| Wheel wander | applied to damage after the fact; not applied to AC rutting | small |
| Load levels | strains scaled linearly from one reference tire with fixed contact radius | contact area does not change with load |
| Structural engine | `matlea` is the like-for-like choice against Pavement ME (layered elastic); `nartfem` adds stress dependency and geogrid | compare in two steps: Pavement ME vs `matlea`, then `matlea` vs `nartfem` |
| Hourly truck distribution | not used | none on totals |
| Structures | AC over granular base only | no stabilized base, no overlays |

## 6. Known issues and open items

| Item | Status |
|---|---|
| FE mesh too coarse away from the tire | Found December 5. Against the exact half-space solution MatLEA is within 0.03 %; `nartfem` with the default mesh is 3.6 % low in vertical strain at 8 in depth and 5.7 % low at 14 in. Enlarging the domain makes it worse (do not set `domain`). `mesh_scale` 0.4 reduces the error to 1-2 % at about ten times the solve time. Proper fix (better mesh grading) not done; it changes all `nartfem` results |
| Linear case, `nartfem` vs `matlea`, 20 years, default mesh | bottom-up damage 0.97, top-down damage 0.97, AC rut 1.01, base rut 0.98, subgrade rut 0.93, IRI 0.995 |
| `rut_monotone` guard | added October 11, on by default; legacy update let plastic strain reset each winter. Engine comparison of October 10 predates it |
| `gstar_psi` key name | values appear to be in Pa; the legacy viscosity formula has not been checked for the unit |
| Shear convention for top-down | `legacy` default; `tensor` is mechanically correct and gives about 45 % lower principal strain where shear dominates |
| `power` load scaling | optional; 1-year test: subgrade rut +13 % |
| `unbGG.a` as geogrid flag in legacy files | assumption, unconfirmed |
| ESAL code, batch and plot scripts | written without a test run by Claude; in use by the owner |
| Transfer functions | legacy calibration; to be recalibrated for `nartfem` strains |
| Stabilized base, existing AC | still only in the legacy `UPDAPSACPY.py` |
| numpy >= 2.3 | needs the two one-line patches already applied in `f_calc_freqMatrix.py`, `f_lin_interp1.py` |
| Git housekeeping | `documentation/~$rtfem-apd_Documentation.docx` and `examples/meapa/other_runs.md` are staged and should leave the index |

## 7. Where things are

| Item | Path |
|---|---|
| Package | `nartfem/apd/` (`schema.py`, `run.py`, `engine_*.py`, `distress.py`, `traffic.py`, `legacy_bridge.py`, `convert_legacy.py`) |
| Legacy preprocessor and transfer functions | `_UPDAPSAC_MinersLaw/` |
| Example inputs | `examples/apd/*.apd.json` |
| Word documentation | `documentation/nartfem-apd_Documentation.docx` |
| Climate files, station list, station finder | `/Users/Kutay/HCM/` |
| Owner's runs | `/Users/Kutay/MEAPARuns/meapa_nartfem/` |
