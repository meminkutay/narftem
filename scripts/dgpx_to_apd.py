"""Convert AASHTOWare Pavement ME Design inputs (.dgpx, XML) to nartfem-apd-1 JSON inputs.

Run from PyCharm (CONFIG block below) or:
    python scripts/dgpx_to_apd.py --dgpx FILE_OR_FOLDER --out DIR [--hcm DIR] [--pme-out DIR]

Supported: new flexible pavement, AC layer(s) with Level 3 |E*| (Witczak NCHRP 1-37A viscosity
model, PG binder grade) over unbound base / subgrade.  Anything else (Level 1/2 |E*|, stabilized
base, existing AC, PCC, bedrock) stops with a message instead of being approximated.

What is computed, not copied (details in the "conversion" block of each JSON):
  * |E*| master curve of each AC layer = the Pavement ME Level 3 curve (delta, alpha, beta, gamma;
    A-VTS of the PG grade, RTFO flag 1 because these A-VTS are the mix/laydown values).  The
    viscosity-based shift factor is fitted with the quadratic form of nartfem-apd; the mix phase
    angle (thermal cracking only) comes from the slope of the master curve.
  * calibration coefficients that depend on AC thickness or mean annual air temperature.
  * a compacted subgrade layer with the same modulus and Poisson's ratio as the subgrade is
    merged into the subgrade (identical in a layered elastic analysis).
Needs only numpy.
"""
from __future__ import annotations
import argparse
import ast
import csv
import glob
import json
import math
import os
import sys
import xml.etree.ElementTree as ET

import numpy as np

# ----------------------------------------------------------------------------- CONFIG
CONFIG = dict(
    DGPX="/Users/Kutay/Documents/_Pavement_ME_runs_local/Flexible/Inputs_dgpx/1_D__IRI_Rutting.dgpx",  # file or folder
    OUT_DIR="/Users/Kutay/Documents/_Pavement_ME_runs_local/Flexible/Inputs_apd_json",
    HCM_DIR="/Users/Kutay/HCM",  # climate files and MERRA2LIST.csv (looked up at conversion)
    CLIMATE_FOLDER_IN_JSON="/Users/Kutay/HCM",  # written to climate.folder (path used at run time)
    PME_OUTPUT_DIR="/Users/Kutay/Documents/_Pavement_ME_runs_local/Flexible/Outputs",  # optional check; None = skip
    TEMPLATE="examples/apd/FL_AC3_B5_SG4k_linear.apd.json",  # repo-relative; source of solver / stdev defaults
    ENGINE="matlea",  # like-for-like against Pavement ME (layered elastic)
)
# -------------------------------------------------------------------------------------

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MONTHS = ["JANUARY", "FEBRUARY", "MARCH", "APRIL", "MAY", "JUNE", "JULY", "AUGUST", "SEPTEMBER",
          "OCTOBER", "NOVEMBER", "DECEMBER"]
ETA_MAX_CP = 2.7e12  # viscosity cap of Pavement ME and nartfem-apd, cP

# A and VTS (RTFO / mix-laydown condition) by Superpave PG grade, NCHRP 1-37A Table 2.2.10
PG_AVTS = {
    "46-34": (11.504, -3.901), "46-40": (10.101, -3.393), "46-46": (8.755, -2.905),
    "52-10": (13.386, -4.570), "52-16": (13.305, -4.541), "52-22": (12.755, -4.342),
    "52-28": (11.840, -4.012), "52-34": (10.707, -3.602), "52-40": (9.496, -3.164),
    "52-46": (8.310, -2.736),
    "58-10": (12.316, -4.172), "58-16": (12.248, -4.147), "58-22": (11.787, -3.981),
    "58-28": (11.010, -3.701), "58-34": (10.035, -3.350), "58-40": (8.976, -2.968),
    "64-10": (11.432, -3.842), "64-16": (11.375, -3.822), "64-22": (10.980, -3.680),
    "64-28": (10.312, -3.440), "64-34": (9.461, -3.134), "64-40": (8.524, -2.798),
    "70-10": (10.690, -3.566), "70-16": (10.641, -3.548), "70-22": (10.299, -3.426),
    "70-28": (9.715, -3.217), "70-34": (8.965, -2.948), "70-40": (8.129, -2.648),
    "76-10": (10.059, -3.331), "76-16": (10.015, -3.315), "76-22": (9.715, -3.208),
    "76-28": (9.200, -3.024), "76-34": (8.532, -2.785),
    "82-10": (9.514, -3.128), "82-16": (9.475, -3.114), "82-22": (9.209, -3.019),
    "82-28": (8.750, -2.856), "82-34": (8.151, -2.642),
}
AXLE_OF = {1: "single", 2: "tandem", 3: "tridem", 4: "quad"}
BIN_LB = {"single": (3000.0, 1000.0), "tandem": (6000.0, 2000.0), "tridem": (12000.0, 3000.0),
          "quad": (12000.0, 3000.0)}  # first bin load, increment (Pavement ME ALDF bins)


class Unsupported(Exception):
    pass


# ----------------------------------------------------------------------------- small helpers
def _f(e, tag):
    t = e.findtext(tag)
    if t is None or t.strip() == "":
        raise KeyError("missing <%s>" % tag)
    return float(t)


def _formula(expr, **var):
    """Evaluate a Pavement ME calibration formula such as '(5.014 * Pow(hac,-3.416)) * 1 + 0'."""
    fn = {"pow": math.pow, "ln": math.log, "exp": math.exp, "log10": math.log10}
    var = {k.lower(): v for k, v in var.items()}

    def ev(n):
        if isinstance(n, ast.Expression):
            return ev(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            return float(n.value)
        if isinstance(n, ast.Name) and n.id.lower() in var:
            return var[n.id.lower()]
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            return -ev(n.operand) if isinstance(n.op, ast.USub) else ev(n.operand)
        if isinstance(n, ast.BinOp) and isinstance(n.op, (ast.Add, ast.Sub, ast.Mult, ast.Div)):
            a, b = ev(n.left), ev(n.right)
            return {ast.Add: a + b, ast.Sub: a - b, ast.Mult: a * b, ast.Div: a / b if b else float("nan")}[type(n.op)]
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id.lower() in fn:
            return fn[n.func.id.lower()](*[ev(a) for a in n.args])
        raise ValueError("cannot evaluate calibration formula %r" % expr)

    return ev(ast.parse(expr.strip(), mode="eval"))


class Calib:
    """calibrationCoef list of the dgpx: name -> (value, formula string)."""

    def __init__(self, root):
        self.d = {}
        for c in root.find("designProject/calibrationMain/calibrationCoef"):
            self.d[c.findtext("calibrationName")] = (float(c.findtext("calibrationValue") or 0),
                                                     (c.findtext("calibrationFactor") or "").strip())

    def num(self, name, **var):
        v, f = self.d[name]
        if f not in ("", "0"):  # a formula (of hac, MAAT, ...) takes the place of the value
            return _formula(f, **var)
        return v

    def text(self, name):
        return self.d[name][1]


# ----------------------------------------------------------------------------- AC (Level 3)
def log_eta_cP(T_F, A, VTS):
    """log10 of the binder viscosity (cP) from A-VTS, capped at 2.7e12 cP."""
    le = 10.0 ** (A + VTS * np.log10(np.asarray(T_F, float) + 459.67))
    return np.minimum(le, math.log10(ETA_MAX_CP))


def witczak_level3(asph, A, VTS, Tref):
    """Pavement ME Level 3 master curve (NCHRP 1-37A viscosity-based Witczak equation):
    log10 E(psi) = delta + alpha / (1 + exp(beta + gamma log10 tr)),
    log10 tr = log10 t - c (log10 eta(T) - log10 eta(Tref))."""
    r34, r38, r4 = 100 - _f(asph, "p3_4"), 100 - _f(asph, "p3_8"), 100 - _f(asph, "p4")  # cumulative % retained
    p200 = _f(asph, "p200");
    Va = _f(asph, "airVoids");
    Vbe = _f(asph, "binderContent")
    delta = (3.750063 + 0.02932 * p200 - 0.001767 * p200 ** 2 - 0.002841 * r4 - 0.058097 * Va
             - 0.802208 * Vbe / (Vbe + Va))
    alpha = 3.871977 - 0.0021 * r4 + 0.003958 * r38 - 0.000017 * r38 ** 2 + 0.00547 * r34
    leta_ref = float(log_eta_cP(Tref, A, VTS)) - 8.0  # log10 of viscosity in 10^6 poise
    beta = -0.603313 - 0.393532 * leta_ref
    gamma = 0.313351
    c = 0.393532 / 0.313351
    return {"delta": delta, "alpha": alpha, "beta": beta, "gamma": gamma, "c": c}


def ac_block(asph, layer_no, notes):
    lvl = int(_f(asph, "analysisLevel"))
    if lvl != 3:
        raise Unsupported("AC layer %d: |E*| input Level %d (only Level 3 is converted so far)" % (layer_no, lvl))
    grade = (asph.findtext("binderType") or "").strip()
    if grade not in PG_AVTS:
        raise Unsupported("AC layer %d: binder %r is not a Superpave PG grade of the A-VTS table" % (layer_no, grade))
    A, VTS = PG_AVTS[grade]
    Tref = _f(asph, "refTemp")
    mc = witczak_level3(asph, A, VTS, Tref)
    Va, Vbe = _f(asph, "airVoids"), _f(asph, "binderContent")

    def logaT(T):
        return mc["c"] * (log_eta_cP(T, A, VTS) - log_eta_cP(Tref, A, VTS))

    def estar(T, f):
        x = mc["beta"] + mc["gamma"] * (-math.log10(f) - logaT(T))
        E = 10 ** (mc["delta"] + mc["alpha"] / (1 + math.exp(x)))
        phase = 90.0 * mc["alpha"] * mc["gamma"] * math.exp(x) / (1 + math.exp(x)) ** 2  # 90 dlogE/dlogf
        return E, phase

    # temperature where the viscosity reaches its cap: nartfem-apd never uses the shift factor below it
    Tcap = 10 ** ((math.log10(math.log10(ETA_MAX_CP)) - A) / VTS) - 459.67
    T_lo = max(math.ceil(Tcap), 14.0)
    # quadratic shift factor of the nartfem-apd master curve form, least squares over [T_lo, 140 F]
    Tg = np.linspace(T_lo, 140.0, 200)
    B = np.vstack((Tg ** 2 - Tref ** 2, Tg - Tref)).T
    a, *_ = np.linalg.lstsq(B, logaT(Tg), rcond=None)
    err = float(np.max(np.abs(B @ a - logaT(Tg))))
    errE = 0.0  # resulting |E*| difference, 0.1 to 25 Hz
    for T, la in zip(Tg, B @ a):
        for f in (0.1, 1.0, 10.0, 25.0):
            x = mc["beta"] + mc["gamma"] * (-math.log10(f) - la)
            errE = max(errE, abs(10 ** (mc["delta"] + mc["alpha"] / (1 + math.exp(x))) / estar(T, f)[0] - 1))
    # mix phase angle (not a Level 3 input): 90 dlog|E*|/dlog f of the master curve, fitted with the
    # nartfem-apd form d1 exp(-(d2 - log10 fR)^2 / (2 d3^2)); used by the thermal cracking model only
    lf = np.linspace(-12.0, 12.0, 481)
    ex = np.exp(mc["beta"] - mc["gamma"] * lf)
    ph = 90.0 * mc["alpha"] * mc["gamma"] * ex / (1 + ex) ** 2
    d2 = mc["beta"] / mc["gamma"]
    best = None
    for d3 in np.linspace(2.0, 12.0, 2001):
        g = np.exp(-(d2 - lf) ** 2 / (2 * d3 ** 2))
        d1 = float(g @ ph / (g @ g))
        r = float(np.sum((d1 * g - ph) ** 2))
        if best is None or r < best[0]:
            best = (r, d1, float(d3))
    phase = [round(best[1], 4), round(d2, 4), round(best[2], 4)]
    tc = asph.find("thermalCracking")
    blk = {"Va_pct": Va, "Vbeff_pct": Vbe, "Tref_F": Tref, "RTFO": 1,
           "IDT_psi": round(_f(asph, "IdtMaxValue"), 2),
           "mastercurve": {"c": [round(mc[k], 9) for k in ("delta", "alpha", "beta", "gamma")],
                           "aT": [float("%.8g" % a[0]), float("%.8g" % a[1])], "A": A, "VTS": VTS, "phase": phase},
           "pme_level3": {"binder": grade, "A": A, "VTS": VTS, **{k: round(v, 9) for k, v in mc.items()},
                          "mix_contraction_per_F": float(
                              tc.findtext("mixContraction") or "nan") if tc is not None else None,
                          "T_viscosity_cap_F": round(Tcap, 2), "shift_fit_range_F": [T_lo, 140.0],
                          "max_abs_err_log_aT": round(err, 4), "max_err_Estar_pct": round(100 * errE, 2)}}
    notes.append(
        "AC layer %d: Level 3, PG %s (A %.3f, VTS %.3f); master curve = Pavement ME's, except the shift factor: "
        "quadratic fit of the viscosity-based shift between %.0f and 140 F, |E*| within %.1f %%"
        % (layer_no, grade, A, VTS, T_lo, 100 * errE))
    return blk, mc, (A, VTS)


# ----------------------------------------------------------------------------- structure
def structure(root, notes):
    dp = root.find("designProject")
    L = sorted(dp.find("designLayer"), key=lambda e: int(e.findtext("layerLevel")))
    types = [int(e.findtext("layerType")) for e in L]
    if 0 in types:
        raise Unsupported("PCC layer")
    if 2 in types:
        raise Unsupported("chemically stabilized layer (semi-rigid): not in nartfem.apd")
    if 6 in types:
        raise Unsupported("bedrock layer")
    if types[0] != 1:
        raise Unsupported("first layer is not asphalt")
    layers, mcs = [], []
    seen_unbound = False
    for i, (e, t) in enumerate(zip(L, types)):
        th = float(e.findtext("thickness"))
        if t == 1:
            if seen_unbound:
                raise Unsupported("asphalt layer below an unbound layer")
            if (e.findtext("existingLayer") or "").lower() == "true":
                raise Unsupported("existing AC layer (rehabilitation)")
            a = e.find("asphalt")
            blk, mc, avts = ac_block(a, i + 1, notes)
            mcs.append((i + 1, mc, avts))
            layers.append({"name": "AC%d %s" % (i + 1, blk["pme_level3"]["binder"]), "type": "ac", "role": "AC",
                           "thickness_in": th, "nu": _f(a, "poisson"), "unit_weight_pcf": _f(a, "totalWeight"),
                           "ac": blk,
                           "thermal": {"conductivity": _f(a, "thermalConductivity"),
                                       "heat_capacity": _f(a, "heatCapacity")}})
        elif t in (3, 4, 5):
            seen_unbound = True
            u = e.find("unbound")
            uv = u.findall("unboundVariable/UnboundVariable")
            if len(uv) != 1:
                raise Unsupported(
                    "layer %d: %d modulus values (monthly input) - one annual value expected" % (i + 1, len(uv)))
            lay = {"name": (u.findtext("displayName") or "").strip(), "type": "elastic",
                   "role": "SUB" if i == len(L) - 1 else "BASE",
                   "thickness_in": th, "E_psi": _f(uv[0], "unbValue"), "nu": _f(u, "poisson"),
                   "unit_weight_pcf": round(_f(u, "unitWeight"), 2),
                   "thermal": {"conductivity": _f(u, "thermalConductivity"), "heat_capacity": _f(u, "heatCapacity")},
                   "_pme_type": t, "_p4": _f(u, "pass4"), "_p200": _f(u, "pass200")}
            layers.append(lay)
        else:
            raise Unsupported("layer type %d" % t)
    if types[-1] != 5 or layers[-1]["thickness_in"] > 0:
        raise Unsupported("last layer is not a semi-infinite subgrade")
    # compacted subgrade layer(s) on top of the subgrade
    while len(layers) > 2 and layers[-2].get("_pme_type") == 5:
        up, sub = layers[-2], layers[-1]
        if up["E_psi"] == sub["E_psi"] and up["nu"] == sub["nu"]:
            notes.append("compacted subgrade layer '%s' (%.4g in, %.0f psi) merged into the subgrade: same modulus and "
                         "Poisson's ratio, so identical in the structural analysis; its rutting is then part of the "
                         "subgrade rutting" % (up["name"], up["thickness_in"], up["E_psi"]))
            del layers[-2]
        else:
            notes.append(
                "WARNING: subgrade-type layer '%s' (%.4g in, %.0f psi) above the subgrade is kept as a BASE-role "
                "layer: its rutting uses the granular base coefficient (briB)" % (up["name"], up["thickness_in"],
                                                                                  up["E_psi"]))
            break
    sub = layers[-1]
    sub.pop("thickness_in")
    sub["p4_pct"], sub["p200_pct"] = sub["_p4"], sub["_p200"]
    hac = sum(l["thickness_in"] for l in layers if l["role"] == "AC")
    sub_class = sub["name"]
    for l in layers:
        for k in ("_pme_type", "_p4", "_p200"):
            l.pop(k, None)
    return layers, hac, sub_class, mcs


# ----------------------------------------------------------------------------- traffic
def traffic(root, dp):
    t = root.find("traffic")
    vcd = sorted(t.iter("VehicleClassDistribution"), key=lambda e: int(e.findtext("classNumber")))
    classes = [int(e.findtext("classNumber")) for e in vcd]
    if classes != list(range(4, 14)):
        raise Unsupported("vehicle classes %s (4 to 13 expected)" % classes)
    ci = {c: i for i, c in enumerate(classes)}
    growth = [None] * 10
    for g in t.iter("TrafficGrowthByClass"):
        gt = int(g.findtext("growthType"));
        pct = float(g.findtext("percentGrowthRate"))
        if gt not in (0, 1, 2):
            raise Unsupported("growth type %d" % gt)
        growth[ci[int(g.findtext("classNumber"))]] = {"type": "linear" if gt == 1 else "compound",
                                                      "pct": 0.0 if gt == 0 else pct}
    mdf = np.full((12, 10), np.nan)
    for m in t.iter("TrafficMonthlyAdjustment"):
        mdf[int(m.findtext("month")) - 1, ci[int(m.findtext("classNumber"))]] = float(m.findtext("adjustmentFactor"))
    apt = {a: [0.0] * 10 for a in AXLE_OF.values()}
    for a in t.iter("AxlesPerTruck"):
        apt[AXLE_OF[int(a.findtext("numberAxle"))]][ci[int(a.findtext("classNumber"))]] = float(
            a.findtext("truckAxleConfig"))
    nb = {"single": 39, "tandem": 39, "tridem": 31, "quad": 31}
    pct = {a: np.full((120, nb[a]), np.nan) for a in nb}
    for x in root.find("axleLoadMain").iter("AxleLoadDistribution"):
        a = AXLE_OF[int(x.findtext("numberAxle"))]
        row = (int(x.findtext("month")) - 1) * 10 + ci[int(x.findtext("classNumber"))]
        pct[a][row, int(x.findtext("axleLoad")) - 1] = float(x.findtext("percentTrucksPerLoad"))
    spectra = {}
    for a in nb:
        if np.isnan(pct[a]).any() or np.isnan(mdf).any():
            raise Unsupported("incomplete axle load distribution or monthly adjustment table (%s)" % a)
        p0, dp_ = BIN_LB[a]
        spectra[a] = {"loads_lb": [p0 + dp_ * k for k in range(nb[a])],
                      "month_class": [[m, c] for m in range(1, 13) for c in classes],
                      "pct": pct[a].tolist()}
    p_si, p_du = _f(t, "singleTirePressure"), _f(t, "dualTirePressure")
    return {"aadtt": _f(t, "aadt"), "ddf": _f(t, "percentTrucksDesignDirection") / 100.0,
            "ldf": _f(t, "percentTrucksDesignLane") / 100.0,
            "open_month": MONTHS[int(dp.findtext("openTrafficMonth")) - 1],
            "speed_mph": _f(t, "trafficSpeed"), "tire_pressure_psi": (p_si + p_du) / 2.0,
            "dual_spacing_in": _f(t, "dualTireSpacing"),
            "axle_spacing_in": {"tandem": _f(t, "dualAxleSpacing"), "tridem": _f(t, "tripleAxleSpacing"),
                                "quad": _f(t, "quadAxleSpacing")},
            "wheel_wander_in": _f(t, "trafficWander"), "avg_axle_width_in": _f(t, "axleWidth"),
            "classes": ["Class %d" % c for c in classes],
            "class_pct": [float(e.findtext("percentTrucksPerClass")) for e in vcd],
            "growth": growth, "axles_per_truck": apt, "mdf": mdf.tolist(), "spectra": spectra}


# ----------------------------------------------------------------------------- climate
def climate(root, dp, hcm_dir, folder_in_json):
    co = root.find("climateObject")
    st = co.findall("climateStation/ClimateStation")
    if len(st) != 1:
        raise Unsupported("%d climate stations (one expected)" % len(st))
    sid = int(st[0].findtext("stationId"))
    fname = "CFM-%d.hcm" % sid
    row = None
    with open(os.path.join(hcm_dir, "MERRA2LIST.csv"), newline="") as f:
        for r in csv.DictReader(f):
            if int(float(r["MERRA_ID"])) == sid:
                row = r
                break
    if row is None or not os.path.exists(os.path.join(hcm_dir, fname)):
        raise Unsupported("climate station %d: %s or its MERRA2LIST.csv row not found in %s" % (sid, fname, hcm_dir))
    lat, lon = float(st[0].findtext("Latitude")), float(st[0].findtext("Longitude"))
    if abs(lat - float(row["LATITUDE"])) > 1e-6 or abs(lon - float(row["LONGITUDE"])) > 1e-6:
        raise Unsupported("climate station %d: coordinates differ between the dgpx and MERRA2LIST.csv" % sid)
    cd = co.find("climateData")
    return ({"file": fname, "folder": folder_in_json, "type": "MERRA2", "model": "Original",
             "latitude": lat, "longitude": lon, "utc": float(row["UTC_standard_time"]),
             "daylight_saving": float(row["daylight_savings_diff"]),
             "surface_absorptivity": _f(dp, "absorptivity")},
            _f(cd, "annualWaterTable"), _f(cd, "annualTemp"))


# ----------------------------------------------------------------------------- analysis
def analysis(root, dp, tpl, hac, maat, sub_class, sub_p200, th_level, engine, notes):
    cal = Calib(root)
    if not (dp.findtext("hma/is137ARutt") or "true").lower() == "true":
        notes.append("WARNING: the dgpx does not use the NCHRP 1-37A AC rutting model")
    if (dp.findtext("useMultiLayerRutting") or "").lower() == "true":
        raise Unsupported("multi-layer AC rutting calibration")
    rng = "ls5" if hac < 5 else ("5to12" if hac <= 12 else "gt12")
    bf1 = cal.num("ACFatigueBf_" + rng, hac=hac)
    c2 = cal.num("BottomC2_" + rng, hac=hac)
    # subgrade rutting k by soil class (fine: A-4 to A-7, or more than 35 % passing No. 200)
    cls = sub_class.upper().replace(" ", "")
    if cls.startswith("A-3"):
        ks, kind = cal.num("SubgradeA3K"), "A-3"
    elif cls[:3] in ("A-1", "A-2"):
        ks, kind = cal.num("SubgradeCoarseK"), "coarse"
    elif cls[:3] in ("A-4", "A-5", "A-6", "A-7"):
        ks, kind = cal.num("SubgradeFineK"), "fine"
    else:
        fine = sub_p200 > 35
        ks, kind = cal.num("SubgradeFineK" if fine else "SubgradeCoarseK"), "fine" if fine else "coarse"
        notes.append(
            "subgrade '%s' has no AASHTO class in its name; taken as %s from P200 = %.1f %%" % (sub_class, kind,
                                                                                                sub_p200))
    kt = cal.num("ThermalK%d_%s" % (th_level, "lse57" if maat <= 57 else "gt57"), MAAT=maat)
    calibration = {
        "biBu": [bf1, cal.num("CFatigueBf"), cal.num("FatigueBf")],
        "kiBu": [cal.num("ACFatigueK"), cal.num("CFatigueK"), cal.num("FatigueK")],
        "cTfBu": [cal.num("BottomC1"), c2, cal.num("BottomC4")],
        "biTd": [bf1, cal.num("CFatigueBf"), cal.num("FatigueBf")],
        "kiTd": [cal.num("ACFatigueK"), cal.num("CFatigueK"), cal.num("FatigueK")],
        "cTfTd": list(tpl["analysis"]["calibration"]["cTfTd"]),
        "briAC": [cal.num("ACRuttingBr"), cal.num("CRuttingBr"), cal.num("RuttingBr")],
        "kriAC": [cal.num("ACRuttingK"), cal.num("CRuttingK"), cal.num("RuttingK")],
        "briB": cal.num("GranularBs") * cal.num("GranularK"),
        "briS": cal.num("SubgradeBs") * ks,
        "cIRI": [cal.num("IRI_GBC%d" % k) for k in (1, 2, 3, 4)],
        "iriO": _f(dp, "initialIRI"), "tCoefK": kt}
    notes.append(
        "calibration from the dgpx: bf1 = %.6g and C2 = %.6g for h_AC = %.4g in; subgrade rutting k = %.4g (%s soil); "
        "thermal cracking K = %.6g (Level %d, MAAT %.2f F)" % (bf1, c2, hac, ks, kind, kt, th_level, maat))
    notes.append(
        "top-down cracking: Pavement ME v3 model (% lane area) has no equivalent here; nartfem-apd model with the "
        "template transfer coefficients cTfTd and the bottom-up Nf coefficients - not comparable")
    sd = dict(tpl["analysis"]["stdev_models"])  # variable names must be those of the template
    sd["acbufcstdev"] = cal.text("AlphaBottom")
    sd["acrutstdev"] = cal.text("AlphaRutAC").replace("(RUT,", "(ACRUT,")
    sd["baserutstdev"] = cal.text("BaseSTD")
    sd["subgrutstdev"] = cal.text("SubgradeSTD")
    sd["actcstdev"] = cal.text("ThermalSTD%d_%s" % (th_level, "lse57" if maat <= 57 else "gt57"))
    for k, v in (("acbufcstdev", "BOTTOM"), ("acrutstdev", "ACRUT"), ("baserutstdev", "BASERUT"),
                 ("subgrutstdev", "SUBRUT"), ("actcstdev", "THERMAL")):
        if v not in sd[k]:
            raise Unsupported("standard deviation equation %s = %r has no variable %s" % (k, sd[k], v))
    r_iri = _f(dp, "reliabilityIRI")
    rel = {k: _f(dp, k) for k in ("reliabilityFatigueTop", "reliabilityFatigueBottom", "reliabilityThermalFracture",
                                  "reliabilityRuttingTotal", "reliabilityRuttingAC")}
    if max(rel.values()) > r_iri:
        notes.append("WARNING: nartfem-apd reports IRI at the highest reliability of the other distresses (%.0f %%), "
                     "the dgpx asks for %.0f %%" % (max(rel.values()), r_iri))
    td_thr = tpl["analysis"]["thresholds"][1]["threshold"]
    thresholds = [
        {"distress": "IRI (in/mile)", "threshold": _f(dp, "iRI"), "reliability_pct": r_iri},
        {"distress": "AC Top-Down Fatigue Cracking (ft/mile)", "threshold": td_thr,
         "reliability_pct": rel["reliabilityFatigueTop"]},
        {"distress": "AC Bottom-up Fatigue Cracking (%)", "threshold": _f(dp, "fatigueBottom"),
         "reliability_pct": rel["reliabilityFatigueBottom"]},
        {"distress": "AC Thermal Cracking (ft/mile)", "threshold": _f(dp, "thermalFracture"),
         "reliability_pct": rel["reliabilityThermalFracture"]},
        {"distress": "Total Rutting (in)", "threshold": _f(dp, "ruttingTotal"),
         "reliability_pct": rel["reliabilityRuttingTotal"]},
        {"distress": "AC Rutting (in)", "threshold": _f(dp, "ruttingAC"),
         "reliability_pct": rel["reliabilityRuttingAC"]},
        # not computed for this structure; its reliability is set to that of IRI because the
        # legacy reliability code takes the IRI reliability as the maximum of entries 2 to 7
        {"distress": "AC Reflective Cracking (%)", "threshold": _f(dp, "reflectiveCrack"), "reliability_pct": r_iri}]
    an = {k: v for k, v in tpl["analysis"].items() if k not in ("calibration", "thresholds", "stdev_models",
                                                                "design_life_yr", "response_engine")}
    re_ = dict(tpl["analysis"].get("response_engine", {}));
    re_["engine"] = engine
    return {"design_life_yr": int(_f(dp, "designLifeYear")), "response_engine": re_, "thresholds": thresholds,
            "stdev_models": sd, "calibration": calibration, **an}


# ----------------------------------------------------------------------------- check against Pavement ME output
def check_pme_output(folder, mcs, notes, log):
    """Compare the master curve parameters with HMA<n>Input_MC.csv / HMA<n>Input.tmp of a Pavement ME run."""
    worst = 0.0
    for n, mc, (A, VTS) in mcs:
        f = os.path.join(folder, "HMA%dInput_MC.csv" % n)
        if not os.path.exists(f):
            return None
        got = {}
        with open(f) as fh:
            for line in fh:
                p = [s.strip() for s in line.split(",")]
                if len(p) == 2 and p[0] in ("Delta", "Alpha", "Beta", "Gamma", "c"):
                    got[p[0].lower()] = float(p[1])
        with open(os.path.join(folder, "HMA%dInput.tmp" % n)) as fh:
            v = [s.strip() for s in fh.read().split("\n")]
        got["A"], got["VTS"] = float(v[12]), float(v[13])
        mine = dict(mc);
        mine["A"], mine["VTS"] = A, VTS
        for k in ("delta", "alpha", "beta", "gamma", "c", "A", "VTS"):
            worst = max(worst, abs(mine[k] - got[k]))
            if abs(mine[k] - got[k]) > 2e-6:
                log("   MISMATCH AC layer %d %s: converter %.8g, Pavement ME %.8g" % (n, k, mine[k], got[k]))
    notes.append("master curve parameters and A-VTS of %d AC layer(s) checked against the Pavement ME run output: "
                 "largest difference %.1e" % (len(mcs), worst))
    return worst


# ----------------------------------------------------------------------------- one file
def convert(dgpx, hcm_dir, folder_in_json, tpl, engine="matlea", pme_out=None, log=print):
    root = ET.parse(dgpx).getroot()
    dp = root.find("designProject")
    if (dp.findtext("isUSCustomary") or "true").lower() != "true":
        raise Unsupported("SI units")
    notes = []
    layers, hac, sub_class, mcs = structure(root, notes)
    clim, gwt, maat = climate(root, dp, hcm_dir, folder_in_json)
    top = sorted(dp.find("designLayer"), key=lambda e: int(e.findtext("layerLevel")))[0]
    th_level = int(top.findtext("asphalt/thermalCracking/analysisLevel") or 3)
    an = analysis(root, dp, tpl, hac, maat, sub_class, layers[-1]["p200_pct"], th_level, engine, notes)
    name = os.path.splitext(os.path.basename(dgpx))[0]
    if pme_out and os.path.isdir(os.path.join(pme_out, name)):
        check_pme_output(os.path.join(pme_out, name), mcs, notes, log)
    notes.append("unbound moduli are the single dgpx values, constant all year (Pavement ME adjusts them by month)")
    notes.append(
        "climate: MERRA-2 file of the same station id; pavement temperatures come from the nartfem-apd heat model")
    st = {"layers": layers, "gwt_ft": gwt, "bedrock_depth_in": tpl["structure"].get("bedrock_depth_in", 1000.0)}
    for k in ("domain", "solver"):
        if k in tpl["structure"]:
            st[k] = tpl["structure"][k]
    d = {"format": "nartfem-apd-1",
         "name": "%s | Pavement ME %s" % (name, " / ".join(
             "%s %.4g in" % (l["name"], l["thickness_in"]) for l in layers[:-1])),
         "structure": st, "traffic": traffic(root, dp), "climate": clim, "analysis": an,
         "conversion": {"source": os.path.basename(dgpx), "pavement_me_version": root.findtext("VersionNumber"),
                        "converter": "scripts/dgpx_to_apd.py", "MAAT_F": round(maat, 3), "h_AC_in": hac,
                        "open_to_traffic": "%s %s" % (dp.findtext("openTrafficMonth"), dp.findtext("openTrafficYear")),
                        "notes": notes}}
    return d


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--dgpx", default=CONFIG["DGPX"]);
    p.add_argument("--out", default=CONFIG["OUT_DIR"])
    p.add_argument("--hcm", default=CONFIG["HCM_DIR"]);
    p.add_argument("--pme-out", default=CONFIG["PME_OUTPUT_DIR"])
    p.add_argument("--climate-folder", default=CONFIG["CLIMATE_FOLDER_IN_JSON"])
    p.add_argument("--template", default=CONFIG["TEMPLATE"]);
    p.add_argument("--engine", default=CONFIG["ENGINE"])
    a = p.parse_args(argv)
    tpl_path = a.template if os.path.isabs(a.template) else os.path.join(REPO, a.template)
    with open(tpl_path) as f:
        tpl = json.load(f)
    files = sorted(glob.glob(os.path.join(a.dgpx, "*.dgpx"))) if os.path.isdir(a.dgpx) else [a.dgpx]
    os.makedirs(a.out, exist_ok=True)
    import importlib.util  # schema.py alone (the nartfem package itself needs scipy)
    spec = importlib.util.spec_from_file_location("apd_schema", os.path.join(REPO, "nartfem", "apd", "schema.py"))
    schema = importlib.util.module_from_spec(spec);
    spec.loader.exec_module(schema)
    done, skipped = 0, []
    for fn in files:
        base = os.path.splitext(os.path.basename(fn))[0]
        try:
            d = convert(fn, a.hcm, a.climate_folder, tpl, a.engine, a.pme_out)
        except Unsupported as e:
            skipped.append((base, str(e)))
            print("SKIPPED  %s: %s" % (base, e))
            continue
        schema.validate(d)
        out = os.path.join(a.out, base + ".apd.json")
        with open(out, "w") as f:
            json.dump(d, f, indent=1)
        done += 1
        print("WROTE    %s" % out)
        for n in d["conversion"]["notes"]:
            print("   - " + n)
    print("%d converted, %d skipped" % (done, len(skipped)))
    return done, skipped


if __name__ == "__main__":
    main()
