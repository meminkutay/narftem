# MatLEA vs nartfem response engine - nartfem-apd distress comparison

* **FL_AC3_B5_SG4k_linear**: FL-131487 AC 3in / base 5in (linear, 11751 psi) / subgrade 4000 psi - all-linear check case (20 yr; AC sublayers [0.5, 0.5, 1.0, 1.0, 3.0, 2.0] in; analysis depths [0.0, 0.25, 0.5, 0.75, 1.5, 2.5, 2.97, 4.5, 7.0, 8.01, 14.0] in)
* **FL_AC3_B5_SG4k_noGG**: FL-131487 AC 3in / base 5in (universal) / subgrade 4000 psi - no geogrid (20 yr; AC sublayers [0.5, 0.5, 1.0, 1.0, 3.0, 2.0] in; analysis depths [0.0, 0.25, 0.5, 0.75, 1.5, 2.5, 2.97, 4.5, 7.0, 8.01, 14.0] in)
* **FL_AC3_B5_SG4k_GG**: FL-131487 AC 3in / base 5in (universal, k=[1650,0.85,-0.15]) / subgrade 4000 psi - geogrid at base bottom (l=0.5 in) (20 yr; AC sublayers [0.5, 0.5, 1.0, 1.0, 3.0, 2.0] in; analysis depths [0.0, 0.25, 0.5, 0.75, 1.5, 2.5, 2.97, 4.5, 7.0, 8.01, 14.0] in)
* **EL_AC4_B8_SG15k_GGmid**: East-Lansing-type AC 4in (E vs depth) / base 8in / subgrade 15000 psi - geogrid at mid-base (20 yr; AC sublayers [0.5, 0.5, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0] in; analysis depths [0.0, 0.25, 0.5, 0.75, 1.5, 2.5, 3.5, 3.96, 5.0, 7.0, 9.0, 11.0, 12.01, 18.0] in)

## FL_AC3_B5_SG4k_linear - distresses (MatLEA | nartfem | ratio nartfem/MatLEA)

| distress | yr 1 | yr 5 | yr 10 | yr 20 |
|---|---|---|---|---|
| Bottom-up cracking (%) | 22.8 / 20.7 (0.91) | 96.8 / 96.3 (1.00) | 99.6 / 99.6 (1.00) | 100.0 / 100.0 (1.00) |
| Top-down cracking (ft/mile) | 3144.5 / 2955.7 (0.94) | 8710.6 / 8528.3 (0.98) | 9865.9 / 9780.1 (0.99) | 1.03e+04 / 1.03e+04 (1.00) |
| AC rut (in) | 0.115 / 0.116 (1.01) | 0.193 / 0.195 (1.01) | 0.242 / 0.244 (1.01) | 0.311 / 0.314 (1.01) |
| Base rut (in) | 0.061 / 0.060 (0.99) | 0.073 / 0.072 (0.99) | 0.079 / 0.078 (0.99) | 0.086 / 0.085 (0.99) |
| Subgrade rut (in) | 0.208 / 0.194 (0.93) | 0.274 / 0.255 (0.93) | 0.310 / 0.288 (0.93) | 0.355 / 0.329 (0.93) |
| Total rut (in) | 0.384 / 0.370 (0.96) | 0.541 / 0.522 (0.97) | 0.632 / 0.610 (0.97) | 0.752 / 0.728 (0.97) |
| IRI (in/mile) | 93.8 / 92.1 (0.98) | 144.0 / 142.7 (0.99) | 158.7 / 157.7 (0.99) | 186.8 / 185.8 (0.99) |
| Cum. BU damage (-) | 0.108 / 0.104 (0.96) | 0.512 / 0.491 (0.96) | 1.059 / 1.014 (0.96) | 2.389 / 2.288 (0.96) |
| Cum. TD damage (-) | 0.569 / 0.537 (0.94) | 2.772 / 2.570 (0.93) | 5.732 / 5.279 (0.92) | 12.9 / 11.8 (0.92) |

| at reliability (end of life) | MatLEA | nartfem |
|---|---|---|
| BU cracking @rel (%) | 100.0 | 100.0 |
| TD cracking @rel (ft/mile) | 1.05e+04 | 1.05e+04 |
| Total rut @rel (in) | 0.911 | 0.886 |
| AC rut @rel (in) | 0.433 | 0.437 |
| IRI @rel (in/mile) | 242.4 | 241.2 |

matlea: loop 612 s, engine {'solves': 1200, 'time_s': 99.58432984352112}

nartfem: loop 404 s, engine {'solves': 4800, 'iterations': 0, 'time_s': 321.3052017688751, 'not_converged': 0}

## FL_AC3_B5_SG4k_noGG - distresses (MatLEA | nartfem | ratio nartfem/MatLEA)

| distress | yr 1 | yr 5 | yr 10 | yr 20 |
|---|---|---|---|---|
| Bottom-up cracking (%) | 22.8 / 9.305 (0.41) | 96.8 / 91.7 (0.95) | 99.6 / 99.0 (0.99) | 100.0 / 99.9 (1.00) |
| Top-down cracking (ft/mile) | 3144.5 / 2346.4 (0.75) | 8710.6 / 8023.0 (0.92) | 9865.9 / 9560.1 (0.97) | 1.03e+04 / 1.02e+04 (0.99) |
| AC rut (in) | 0.115 / 0.118 (1.03) | 0.193 / 0.197 (1.02) | 0.242 / 0.246 (1.02) | 0.311 / 0.315 (1.01) |
| Base rut (in) | 0.061 / 0.047 (0.77) | 0.073 / 0.057 (0.78) | 0.079 / 0.062 (0.78) | 0.086 / 0.067 (0.78) |
| Subgrade rut (in) | 0.208 / 0.183 (0.88) | 0.274 / 0.241 (0.88) | 0.310 / 0.273 (0.88) | 0.355 / 0.312 (0.88) |
| Total rut (in) | 0.384 / 0.348 (0.91) | 0.541 / 0.495 (0.92) | 0.632 / 0.581 (0.92) | 0.752 / 0.695 (0.92) |
| IRI (in/mile) | 93.8 / 85.5 (0.91) | 144.0 / 138.8 (0.96) | 158.7 / 155.9 (0.98) | 186.8 / 184.3 (0.99) |
| Cum. BU damage (-) | 0.108 / 0.076 (0.70) | 0.512 / 0.366 (0.71) | 1.059 / 0.764 (0.72) | 2.389 / 1.739 (0.73) |
| Cum. TD damage (-) | 0.569 / 0.439 (0.77) | 2.772 / 2.133 (0.77) | 5.732 / 4.416 (0.77) | 12.9 / 9.960 (0.77) |

| at reliability (end of life) | MatLEA | nartfem |
|---|---|---|
| BU cracking @rel (%) | 100.0 | 100.0 |
| TD cracking @rel (ft/mile) | 1.05e+04 | 1.04e+04 |
| Total rut @rel (in) | 0.911 | 0.850 |
| AC rut @rel (in) | 0.433 | 0.438 |
| IRI @rel (in/mile) | 242.4 | 239.5 |

matlea: loop 615 s, engine {'solves': 1200, 'time_s': 98.1776671409607}

nartfem: loop 1265 s, engine {'solves': 14226, 'iterations': 9426, 'time_s': 1182.866786956787, 'not_converged': 0}

## FL_AC3_B5_SG4k_GG - distresses (MatLEA | nartfem | ratio nartfem/MatLEA)

| distress | yr 1 | yr 5 | yr 10 | yr 20 |
|---|---|---|---|---|
| Bottom-up cracking (%) | 22.8 / 7.741 (0.34) | 96.8 / 90.0 (0.93) | 99.6 / 98.8 (0.99) | 100.0 / 99.9 (1.00) |
| Top-down cracking (ft/mile) | 3144.5 / 2310.3 (0.73) | 8710.6 / 7982.1 (0.92) | 9865.9 / 9540.9 (0.97) | 1.03e+04 / 1.02e+04 (0.99) |
| AC rut (in) | 0.115 / 0.115 (1.00) | 0.193 / 0.192 (1.00) | 0.242 / 0.240 (0.99) | 0.311 / 0.308 (0.99) |
| Base rut (in) | 0.061 / 0.045 (0.74) | 0.073 / 0.054 (0.74) | 0.079 / 0.059 (0.74) | 0.086 / 0.064 (0.75) |
| Subgrade rut (in) | 0.208 / 0.180 (0.86) | 0.274 / 0.237 (0.87) | 0.310 / 0.269 (0.87) | 0.355 / 0.307 (0.87) |
| Total rut (in) | 0.384 / 0.340 (0.89) | 0.541 / 0.484 (0.90) | 0.632 / 0.568 (0.90) | 0.752 / 0.680 (0.90) |
| IRI (in/mile) | 93.8 / 84.4 (0.90) | 144.0 / 137.6 (0.96) | 158.7 / 155.3 (0.98) | 186.8 / 183.7 (0.98) |
| Cum. BU damage (-) | 0.108 / 0.071 (0.65) | 0.512 / 0.342 (0.67) | 1.059 / 0.715 (0.68) | 2.389 / 1.628 (0.68) |
| Cum. TD damage (-) | 0.569 / 0.433 (0.76) | 2.772 / 2.103 (0.76) | 5.732 / 4.356 (0.76) | 12.9 / 9.807 (0.76) |

| at reliability (end of life) | MatLEA | nartfem |
|---|---|---|
| BU cracking @rel (%) | 100.0 | 100.0 |
| TD cracking @rel (ft/mile) | 1.05e+04 | 1.04e+04 |
| Total rut @rel (in) | 0.911 | 0.833 |
| AC rut @rel (in) | 0.433 | 0.429 |
| IRI @rel (in/mile) | 242.4 | 238.7 |

matlea: loop 625 s, engine {'solves': 1200, 'time_s': 100.18603849411011}

nartfem: loop 2459 s, engine {'solves': 13293, 'iterations': 8493, 'time_s': 2376.811241865158, 'not_converged': 0}

## EL_AC4_B8_SG15k_GGmid - distresses (MatLEA | nartfem | ratio nartfem/MatLEA)

| distress | yr 1 | yr 5 | yr 10 | yr 20 |
|---|---|---|---|---|
| Bottom-up cracking (%) | 0.139 / 0.023 (0.16) | 9.100 / 1.628 (0.18) | 43.2 / 11.0 (0.25) | 86.6 / 51.9 (0.60) |
| Top-down cracking (ft/mile) | 761.6 / 449.1 (0.59) | 5084.5 / 3665.4 (0.72) | 7939.4 / 6699.1 (0.84) | 9632.9 / 9040.4 (0.94) |
| AC rut (in) | 0.063 / 0.063 (1.00) | 0.101 / 0.101 (1.00) | 0.130 / 0.130 (1.00) | 0.163 / 0.163 (1.00) |
| Base rut (in) | 0.060 / 0.034 (0.57) | 0.074 / 0.042 (0.57) | 0.083 / 0.047 (0.57) | 0.091 / 0.051 (0.57) |
| Subgrade rut (in) | 0.098 / 0.084 (0.86) | 0.119 / 0.102 (0.86) | 0.129 / 0.111 (0.86) | 0.140 / 0.121 (0.86) |
| Total rut (in) | 0.220 / 0.181 (0.82) | 0.294 / 0.246 (0.83) | 0.342 / 0.288 (0.84) | 0.393 / 0.335 (0.85) |
| IRI (in/mile) | 73.8 / 71.6 (0.97) | 94.0 / 86.4 (0.92) | 125.8 / 108.5 (0.86) | 179.2 / 161.9 (0.90) |
| Cum. BU damage (-) | 0.013 / 0.00676 (0.50) | 0.068 / 0.034 (0.51) | 0.147 / 0.074 (0.50) | 0.332 / 0.168 (0.51) |
| Cum. TD damage (-) | 0.186 / 0.129 (0.69) | 0.952 / 0.660 (0.69) | 2.073 / 1.437 (0.69) | 4.665 / 3.232 (0.69) |

| at reliability (end of life) | MatLEA | nartfem |
|---|---|---|
| BU cracking @rel (%) | 88.1 | 53.4 |
| TD cracking @rel (ft/mile) | 9812.2 | 9219.8 |
| Total rut @rel (in) | 0.496 | 0.430 |
| AC rut @rel (in) | 0.236 | 0.236 |
| IRI @rel (in/mile) | 233.5 | 212.9 |

matlea: loop 850 s, engine {'solves': 1200, 'time_s': 165.0924732685089}

nartfem: loop 1959 s, engine {'solves': 11438, 'iterations': 6638, 'time_s': 1863.6970763206482, 'not_converged': 0}

## FL_AC3_B5_SG4k_linear - critical strains per climate case, nartfem / MatLEA ratio (single | tandem axle)

| response | mean ratio | min | max | MatLEA mean (1e-6) | nartfem mean (1e-6) |
|---|---|---|---|---|---|
| AC-bottom tensile strain (si) | 0.987 | 0.982 | 0.993 | 324 | 320 |
| AC-bottom tensile strain (ta) | 0.993 | 0.991 | 0.995 | 306 | 304 |
| Near-surface max principal strain (si) | 0.949 | 0.907 | 1.061 | 144 | 139 |
| Near-surface max principal strain (ta) | 0.956 | 0.914 | 1.064 | 141 | 137 |
| AC vertical strain (max sublayer) (si) | 0.991 | 0.988 | 0.999 | 139 | 137 |
| AC vertical strain (max sublayer) (ta) | 0.993 | 0.988 | 1.000 | 136 | 135 |
| Base-top vertical strain (si) | 0.978 | 0.970 | 0.989 | 841 | 824 |
| Base-top vertical strain (ta) | 0.978 | 0.969 | 0.990 | 839 | 822 |
| Subgrade-top vertical strain (si) | 0.959 | 0.954 | 0.965 | 1515 | 1454 |
| Subgrade-top vertical strain (ta) | 0.958 | 0.952 | 0.966 | 1517 | 1455 |

nartfem layer moduli (geometric mean over the layer, single-axle state), psi: min / mean / max per layer:
* layer 1: 534415 / 2182908 / 3615558
* layer 2: 475200 / 2009700 / 3564256
* layer 3: 454040 / 1872990 / 3510668
* layer 4: 463326 / 1769240 / 3457476
* layer 5: 11751 / 11751 / 11751
* layer 6: 4000 / 4000 / 4000
* layer 7: 4000 / 4000 / 4000

Implied by the strain ratios alone: BU fatigue damage ratio ~ mean((eps_nf/eps_lea)^3.9) = 0.95; subgrade rut ratio ~ mean((eps_nf/eps_lea)^1.35) = 0.94

## FL_AC3_B5_SG4k_noGG - critical strains per climate case, nartfem / MatLEA ratio (single | tandem axle)

| response | mean ratio | min | max | MatLEA mean (1e-6) | nartfem mean (1e-6) |
|---|---|---|---|---|---|
| AC-bottom tensile strain (si) | 0.943 | 0.817 | 0.965 | 324 | 302 |
| AC-bottom tensile strain (ta) | 0.944 | 0.811 | 0.972 | 306 | 286 |
| Near-surface max principal strain (si) | 0.923 | 0.884 | 0.997 | 144 | 134 |
| Near-surface max principal strain (ta) | 0.927 | 0.887 | 0.999 | 141 | 132 |
| AC vertical strain (max sublayer) (si) | 0.969 | 0.964 | 0.980 | 139 | 134 |
| AC vertical strain (max sublayer) (ta) | 0.966 | 0.962 | 0.978 | 136 | 132 |
| Base-top vertical strain (si) | 0.797 | 0.639 | 0.835 | 841 | 661 |
| Base-top vertical strain (ta) | 0.785 | 0.628 | 0.824 | 839 | 651 |
| Subgrade-top vertical strain (si) | 0.963 | 0.946 | 0.969 | 1515 | 1457 |
| Subgrade-top vertical strain (ta) | 0.962 | 0.943 | 0.968 | 1517 | 1457 |

nartfem layer moduli (geometric mean over the layer, single-axle state), psi: min / mean / max per layer:
* layer 1: 534415 / 2182908 / 3615558
* layer 2: 475200 / 2009700 / 3564256
* layer 3: 454040 / 1872990 / 3510668
* layer 4: 463326 / 1769240 / 3457476
* layer 5: 14411 / 14993 / 17268
* layer 6: 4000 / 4000 / 4000
* layer 7: 4000 / 4000 / 4000

Implied by the strain ratios alone: BU fatigue damage ratio ~ mean((eps_nf/eps_lea)^3.9) = 0.80; subgrade rut ratio ~ mean((eps_nf/eps_lea)^1.35) = 0.95

## FL_AC3_B5_SG4k_GG - critical strains per climate case, nartfem / MatLEA ratio (single | tandem axle)

| response | mean ratio | min | max | MatLEA mean (1e-6) | nartfem mean (1e-6) |
|---|---|---|---|---|---|
| AC-bottom tensile strain (si) | 0.930 | 0.805 | 0.956 | 324 | 298 |
| AC-bottom tensile strain (ta) | 0.931 | 0.801 | 0.962 | 306 | 282 |
| Near-surface max principal strain (si) | 0.915 | 0.869 | 0.995 | 144 | 133 |
| Near-surface max principal strain (ta) | 0.919 | 0.873 | 0.997 | 141 | 131 |
| AC vertical strain (max sublayer) (si) | 0.956 | 0.945 | 0.966 | 139 | 132 |
| AC vertical strain (max sublayer) (ta) | 0.953 | 0.943 | 0.963 | 136 | 129 |
| Base-top vertical strain (si) | 0.781 | 0.627 | 0.814 | 841 | 648 |
| Base-top vertical strain (ta) | 0.771 | 0.622 | 0.802 | 839 | 639 |
| Subgrade-top vertical strain (si) | 0.973 | 0.951 | 0.979 | 1515 | 1471 |
| Subgrade-top vertical strain (ta) | 0.970 | 0.947 | 0.976 | 1517 | 1469 |

nartfem layer moduli (geometric mean over the layer, single-axle state), psi: min / mean / max per layer:
* layer 1: 534415 / 2182908 / 3615558
* layer 2: 475200 / 2009700 / 3564256
* layer 3: 454040 / 1872990 / 3510668
* layer 4: 463326 / 1769240 / 3457476
* layer 5: 14998 / 15294 / 16837
* layer 6: 4000 / 4000 / 4000
* layer 7: 4000 / 4000 / 4000

Implied by the strain ratios alone: BU fatigue damage ratio ~ mean((eps_nf/eps_lea)^3.9) = 0.76; subgrade rut ratio ~ mean((eps_nf/eps_lea)^1.35) = 0.96

## EL_AC4_B8_SG15k_GGmid - critical strains per climate case, nartfem / MatLEA ratio (single | tandem axle)

| response | mean ratio | min | max | MatLEA mean (1e-6) | nartfem mean (1e-6) |
|---|---|---|---|---|---|
| AC-bottom tensile strain (si) | 0.892 | 0.729 | 0.922 | 138 | 120 |
| AC-bottom tensile strain (ta) | 0.899 | 0.728 | 0.931 | 130 | 114 |
| Near-surface max principal strain (si) | 0.881 | 0.838 | 0.956 | 98 | 88 |
| Near-surface max principal strain (ta) | 0.884 | 0.841 | 0.959 | 96 | 86 |
| AC vertical strain (max sublayer) (si) | 0.915 | 0.833 | 0.934 | 99 | 90 |
| AC vertical strain (max sublayer) (ta) | 0.915 | 0.834 | 0.934 | 97 | 88 |
| Base-top vertical strain (si) | 0.642 | 0.541 | 0.661 | 575 | 365 |
| Base-top vertical strain (ta) | 0.633 | 0.540 | 0.649 | 577 | 362 |
| Subgrade-top vertical strain (si) | 1.113 | 1.059 | 1.120 | 317 | 352 |
| Subgrade-top vertical strain (ta) | 1.106 | 1.061 | 1.113 | 319 | 352 |

nartfem layer moduli (geometric mean over the layer, single-axle state), psi: min / mean / max per layer:
* layer 1: 524690 / 2836376 / 3615558
* layer 2: 495226 / 2728997 / 3590624
* layer 3: 500009 / 2643220 / 3568674
* layer 4: 513515 / 2573222 / 3548155
* layer 5: 489296 / 2487110 / 3517303
* layer 6: 18319 / 18946 / 21251
* layer 7: 15000 / 15000 / 15000
* layer 8: 15000 / 15000 / 15000

Implied by the strain ratios alone: BU fatigue damage ratio ~ mean((eps_nf/eps_lea)^3.9) = 0.65; subgrade rut ratio ~ mean((eps_nf/eps_lea)^1.35) = 1.16

## Geogrid effect: FL_AC3_B5_SG4k_noGG -> FL_AC3_B5_SG4k_GG (ratio with/without), end of design life

| distress | matlea | nartfem |
|---|---|---|
| Bottom-up cracking (%) | 100.0 -> 100.0 (1.000) | 99.9 -> 99.9 (1.000) |
| Top-down cracking (ft/mile) | 1.03e+04 -> 1.03e+04 (1.000) | 1.02e+04 -> 1.02e+04 (0.999) |
| AC rut (in) | 0.311 -> 0.311 (1.000) | 0.315 -> 0.308 (0.978) |
| Base rut (in) | 0.086 -> 0.086 (1.000) | 0.067 -> 0.064 (0.952) |
| Subgrade rut (in) | 0.355 -> 0.355 (1.000) | 0.312 -> 0.307 (0.984) |
| Total rut (in) | 0.752 -> 0.752 (1.000) | 0.695 -> 0.680 (0.978) |
| IRI (in/mile) | 186.8 -> 186.8 (1.000) | 184.3 -> 183.7 (0.997) |
| Cum. BU damage (-) | 2.389 -> 2.389 (1.000) | 1.739 -> 1.628 (0.936) |
| Cum. TD damage (-) | 12.9 -> 12.9 (1.000) | 9.960 -> 9.807 (0.985) |
* matlea strain ratios with/without geogrid (single axle, mean over cases): AC-bottom 1.000; Near-surface 1.000; AC 1.000; Base-top 1.000; Subgrade-top 1.000
* nartfem strain ratios with/without geogrid (single axle, mean over cases): AC-bottom 0.987; Near-surface 0.991; AC 0.986; Base-top 0.980; Subgrade-top 1.010