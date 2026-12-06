# Pavement ME vs nartfem-apd: why `1_D__IRI_Rutting` differs

Date: 2026-12-05. Case: `Flexible/Inputs_dgpx/1_D__IRI_Rutting.dgpx` (Pavement ME 3.0) vs `Inputs_apd_json/1_D__IRI_Rutting.apd.json` (engine matlea).
All tests below were run in Claude's workspace on a copy of the code (the Mac baseline was reproduced exactly: AC 0.0655, base 0.0193, subgrade 0.0477, BU damage 0.145 %). **No file in the repo was changed.**

## End-of-life values (20 yr, 50 % reliability)

| Run | AC rut (in) | Base rut (in) | Subgrade rut (in) | BU damage (%) |
|---|---|---|---|---|
| Pavement ME | 0.0261 | 0.0194 | 0.1577 | 0.192 |
| apd as converted (X0) | 0.0655 | 0.0193 | 0.0477 | 0.145 |
| X1 = X0 without daily axle-count rounding | 0.0694 | 0.0206 | 0.0509 | 0.181 |
| X2 = X1 with air temperature -6.19 F (PME elevation correction) | 0.0542 | 0.0192 | 0.0496 | 0.150 |
| X3 = X2 with PME monthly base/subgrade moduli | 0.0482 | 0.0198 | 0.0538 | 0.208 |
| apd formulas on PME sublayers, temperatures, moduli (AC, no wander; 10 yr) | 2.0 x PME, constant from month 1 | - | - | - |
| apd formulas, PME subgrade scheme (see cause 4) | - | - | 0.1565 | - |

## Causes

1. **Daily axle counts are rounded to integers** (`me_core/f_rawTraf_to_AXL2.py`, `calc_NAijtw`: `round(N * pct/100/NoDays)` per load bin and class). At AADTT 387 every tridem and quad bin rounds to 0 (PME has about 28,000 tridems and 15,000 quads in 20 years) and the rare heavy single/tandem bins are lost. Effect: BU damage 0.145 -> 0.181 %, all rutting +6 to 7 %, ESALs low (652k vs 851k in PME).
2. **Climate is not the same.** The dgpx hourly record equals `CFM-145307.hcm` minus exactly 6.19 F every hour (wind, rain, sunshine identical). PME applied an elevation correction: dgpx elevation is 2,549 ft, MAAT 44.4 F; the hcm has MAAT 50.1 F. (2,549 ft looks wrong for lat 41.04, lon -83.65, north-west Ohio; worth checking in the dgpx.) apd pavement temperatures were 6 to 10 F warmer than PME in every month.
   After the correction the bottom of the AC matches PME within 1 F; near the surface the coldest and hottest quintiles match but the middle three are 3 to 5 F warmer in apd (apd assumes a normal distribution, PME uses the actual skewed one).
3. **AC rutting: wheel wander is not applied to rutting in apd** (`numWander = 1`, legacy comment "not working properly"). MEPDG Part 3 Ch. 3: for rutting the software "modifies the actual pavement response for the effects of wander". With PME's own sublayers, temperatures and moduli, the apd formula gives 2.0 to 2.2 x PME from the first month on; by layer AC1 2.6, AC2 2.1, AC3 1.5, base and subgrade about 1.0. Smearing the strain profile with a 10-in normal distribution lowers the peak to 0.23-0.33 near the surface, 0.4-0.7 in the lower AC, 0.75 in the base, 0.85 at the subgrade: same trend with depth. The exact PME wander algorithm is not reproduced yet.
4. **Subgrade rutting: depth integration and seasonal modulus.**
   - PME sublayers the subgrade (here 8, 4, 24.4, 24.4, 24.4 in, to about 8 ft) and uses strain at mid-depth x thickness; only the remaining infinite layer (below 98 in) uses the "top and 6 in below" exponential. apd applies the exponential from the top of the subgrade (k about 0.045 /in), which cuts off the deep part: 0.078 instead of 0.157 in for the same strains (factor 2.0).
   - PME's subgrade modulus is about 5,300 psi most of the year (input 8,400 at optimum; frozen 27 of 240 months in the top sublayer), so strains are about 1.35 x higher. The Tseng-Lytton parameters (Wc, beta, rho, e0/er) follow the input modulus 8,400: with that assumption the reconstruction matches PME within 2 to 8 % for both subgrade layers and all ages (SG5 0.0326 vs 0.0310, SG6 0.1239 vs 0.1267). Using 5,300 psi in both places (X3) does not work: the higher strain is cancelled by a lower e0/er. Factor 1.64.
   - The base rutting matches because the base is thin and its mid-depth scheme is the same.
5. **Bottom-up damage**: explained by causes 1 and 2 and the unbound moduli (X3: 0.208 vs 0.192 %).

Not examined: thermal cracking (apd about 0, PME 56.7 ft/mi; the 6 F warmer air is part of it), top-down cracking (different models). IRI agreed only because the rutting errors compensated.

## Possible fixes (each changes results; none applied)

| Fix | Where |
|---|---|
| Remove the rounding of daily axle counts (or make it an option) | `nartfem/apd/me_core/f_rawTraf_to_AXL2.py` |
| Export the hourly climate record of the dgpx (already elevation-corrected) instead of pointing to the hcm; or apply the -3.56 F / 1,000 ft correction | `scripts/dgpx_to_apd.py` |
| Wander on the rutting response (new option) | `nartfem/apd/distress.py` |
| Subgrade rutting option "sublayered" (sublayers to 8 ft, exponential below) | `distress.py`, Step 1 analysis depths |
| Monthly unbound moduli (table input from PME `layermodulus.tmp`, or a moisture/frost model) with Tseng-Lytton parameters from the input modulus | schema + `distress.py` |
| Keep the compacted subgrade as its own layer | `scripts/dgpx_to_apd.py` |

dgpx hourly climate line format: `hour, T (F), precipitation (in), wind (mph), sunshine (%), water table (ft), humidity (%)`; day header `month day year sunrise sunset radiation`.
