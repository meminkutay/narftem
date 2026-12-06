"""Compare nartfem-apd results with the AASHTOWare Pavement ME run of the same project.

Run from PyCharm (CONFIG block below) or:
    python scripts/apd_compare_pme.py --apd-out DIR --pme-out DIR [--apd-in DIR] [--engine matlea]

For every <name>-<engine>-output.json in APD_OUT_DIR that has a Pavement ME output folder
PME_OUTPUT_DIR/<name>/, writes to OUT_DIR:
    <name>-<engine>-vs-pme_distress.png   monthly distresses, both programs
    <name>-<engine>-vs-pme_modulus.png    AC and unbound sublayer moduli, both programs
    <name>-<engine>-vs-pme_rut_layers.png rutting of every layer (when the output has "rut_layers_mo")
    <name>-<engine>-vs-pme.csv            end-of-life values and ratios
and for the whole batch:
    summary-<engine>-vs-pme.csv           one row per project: structure, traffic, options, then
                                          Pavement ME value, nartfem-apd value and ratio of every quantity
    summary_stats-<engine>-vs-pme.csv     per quantity: number of projects, median / mean / percentiles of the ratio
    summary-<engine>-vs-pme_scatter.png   nartfem-apd against Pavement ME, one point per project
    summary-<engine>-vs-pme_ratios.png    distribution of the ratio nartfem-apd / Pavement ME per quantity
    failed-<engine>-vs-pme.csv            projects that could not be compared, with the reason
PER_PROJECT_FIGURES = False skips the three figures per project (a batch of 141 then takes seconds).

Pavement ME files used (all in the run's output folder):
    Report.json    distresses by month (mean and at reliability), bottom-up damage, base and subgrade
                   rutting, cumulative trucks and ESALs, sublayer moduli by month and quintile
    rut.tmp        rutting of every layer by month (compared with "rut_layers_mo" of nartfem-apd)
    _modulus.tmp   loading frequency and temperature of every AC sublayer by month and quintile
Month 1 of both programs is the month the road opens to traffic.  Needs numpy and matplotlib.
"""
from __future__ import annotations
import argparse
import csv
import glob
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------------- CONFIG
BASE = "/Users/Kutay/Documents/_Pavement_ME_runs_local/Flexible"
CONFIG = dict(
    APD_OUT_DIR=f"{BASE}/Inputs_apd_json/out",     # nartfem-apd outputs (<name>-<engine>-output.json)
    APD_IN_DIR=f"{BASE}/Inputs_apd_json",          # the .apd.json inputs (truck count check); None = skip
    PME_OUTPUT_DIR=f"{BASE}/Outputs",              # Pavement ME output folders, one per project
    OUT_DIR=None,                                  # None -> APD_OUT_DIR/compare_pme
    ENGINE="matlea",
    NAMES=None,                                    # None = every project found; or ["1_D__IRI_Rutting", ...]
    PER_PROJECT_FIGURES=False,                      # False: only the CSVs and the batch figures
    MODULUS_MONTHS=60,                             # months shown in the modulus figure
    DPI=130,
)
# -------------------------------------------------------------------------------------

C_PME, C_APD = "#257de0", "#f47230"       # validated pair (colour-vision safe); line style differs as well
DAYS = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
MONTHS = ["JANUARY", "FEBRUARY", "MARCH", "APRIL", "MAY", "JUNE", "JULY", "AUGUST", "SEPTEMBER",
          "OCTOBER", "NOVEMBER", "DECEMBER"]


# ----------------------------------------------------------------------------- Pavement ME
def read_pme(folder):
    with open(os.path.join(folder, "Report.json")) as f:
        R = json.load(f)
    if R.get("DesignType") != "FLEXIBLE" or not R.get("UsingUSUnits", True):
        raise ValueError("not a flexible design in US units")

    def series(key, rel=False):
        k = "DistressAtSpecifiedReliability" if rel else "DistressAtFiftyPercentReliability"
        return np.array([x[k] for x in R[key]["DistressData"]], float) if key in R else None

    A = R["AnalysisOutputData"]
    ac = [a.get("ACOutput", {}) for a in A]
    p = {"n_months": len(A),
         "IRI": series("IRI"), "rut_total": series("TotalRutting"), "rut_AC": series("ACRutting"),
         "FCbu": series("ACBottomUpCracking"), "FCtd_pct": series("ACTopDownCracking"),
         "TC": series("ACThermalFracture"),
         "IRI_rel": series("IRI", True), "rut_total_rel": series("TotalRutting", True),
         "rut_AC_rel": series("ACRutting", True), "FCbu_rel": series("ACBottomUpCracking", True),
         "TC_rel": series("ACThermalFracture", True),
         "Dbu_pct": np.array([a.get("BottomUpDamageIndex", np.nan) for a in ac], float),
         "rut_base": np.array([a.get("UnboundRuttingSubtotals", {}).get("Base", np.nan) for a in ac], float),
         "rut_subg": np.array([a.get("UnboundRuttingSubtotals", {}).get("Subgrade", np.nan) for a in ac], float),
         "trucks": np.array([a["CumulativeHeavyTrucks"] for a in A], float),
         "esal": np.array([a["ESALsInMillions"] for a in A], float) * 1e6,
         "reliability": {k: R[k]["TargetReliabilityPercentage"] for k in
                         ("IRI", "TotalRutting", "ACRutting", "ACBottomUpCracking", "ACThermalFracture") if k in R},
         "MAAT_F": R.get("MeanAnnualAirTemperature"), "freezing_index": R.get("FreezingIndex"),
         "precip_in": R.get("MeanAnnualPrecipitation")}
    # sublayers: AC moduli [month, quintile], unbound moduli [month]
    subs, z = [], 0.0
    for s in R["SublayerModulusData"]["sublayers"]:
        q = np.array(s["modulus_per_subseason_per_month"], float)
        m = np.array(s["modulus_per_month"], float)
        subs.append({"kind": s["material_kind"], "layer": s["position_number_of_containing_layer"],
                     "h": s["thickness"], "top": z, "E_q": q if q.size else None, "E_m": m if m.size else None})
        z += s["thickness"]
    p["sublayers"] = subs
    # rut.tmp: rutting of every layer
    f = os.path.join(folder, "rut.tmp")
    if os.path.exists(f):
        with open(f) as fh:
            rows = list(csv.reader(fh))
        hdr, dat = rows[0], np.array([[float(x) for x in r] for r in rows[1:] if r], float)
        p["rut_layers"] = {h: dat[:, i] for i, h in enumerate(hdr)
                           if h[:2] in ("AC", "GB", "SG") and h[2:].isdigit()}
    # _modulus.tmp: frequency (Hz) and temperature (F) of the AC sublayers, first sub-season of each month
    f = os.path.join(folder, "_modulus.tmp")
    nAC = sum(1 for s in subs if s["kind"] == "AC")
    if os.path.exists(f) and nAC:
        freq = np.full((p["n_months"], 5, nAC), np.nan); temp = freq.copy()
        with open(f) as fh:
            lines = fh.read().split("\n")
        nsub = int(lines[0].split()[0])
        for ln in lines[1 + nsub:]:
            v = ln.split()
            if len(v) < 3 + 4 * nAC or int(v[1]) != 1:
                continue
            mo, q = int(v[0]) - 1, int(v[2]) - 1
            if mo < p["n_months"]:
                for k in range(nAC):
                    freq[mo, q, k] = float(v[3 + 4 * k + 2]); temp[mo, q, k] = float(v[3 + 4 * k + 3])
        p["freq_Hz"], p["temp_F"] = freq, temp
    return p


# ----------------------------------------------------------------------------- nartfem-apd
def read_apd(out_json, in_dir=None):
    with open(out_json) as f:
        o = json.load(f)
    a = {k: np.array(o[k], float) for k in ("IRI_mo", "rutTOT_mo", "rut_tot_AC_mo", "rut_tot_BASE_mo",
                                             "rut_tot_SUBG_mo", "FCbu_mo", "FCtd_mo", "TC_mo", "iriAtRel",
                                             "totrutAtRel", "acrutAtRel", "fcbuAtRel", "tc_ACAtRel")}
    n = len(a["IRI_mo"])
    a["Dbu_pct"] = 100 * np.array(o["Dbu_cum"], float).reshape(n, -1)[:, -1]      # end of each month, %
    e = o.get("esal", {})
    a["esal"] = np.repeat(np.cumsum(e["ESAL_per_year"]), 12)[:n] if "ESAL_per_year" in e else None
    a["esal_total"] = e.get("ESAL_total")
    a["TH_sub"] = np.array(o.get("sublayer_thickness_in", []), float)
    a["name"], a["engine"] = o.get("name", ""), o.get("engine", "")
    a["options"] = o.get("options", {})
    # rutting per layer; the two parts of a sublayered subgrade are added (Pavement ME reports them as one layer)
    rl = []
    for r in o.get("rut_layers_mo", []):
        v = np.array(r["rut_in"], float)
        if r["name"].endswith("(below the sublayers)") and rl and rl[-1][0].endswith("(sublayers)"):
            rl[-1] = (rl[-1][0].replace(" (sublayers)", ""), rl[-1][1] + v)
        else:
            rl.append((r["name"], v))
    a["rut_layers"] = rl
    cf = out_json.replace("-output.json", "-cases.json")
    if os.path.exists(cf):
        with open(cf) as f:
            c = json.load(f)
        a["E_top"] = np.array([x["E_AC_top"] for x in c], float).reshape(n, -1)
        a["E_bot"] = np.array([x["E_AC_bot"] for x in c], float).reshape(n, -1)
    src = None
    if in_dir:
        base = os.path.basename(out_json).rsplit("-", 2)[0]
        src = os.path.join(in_dir, base + ".apd.json")
    if src and os.path.exists(src):
        with open(src) as f:
            d = json.load(f)
        a["input"] = d
        a["trucks"] = trucks_from_input(d, n)
    return a


def trucks_from_input(d, n):
    """Cumulative trucks in the design lane from the .apd.json traffic block (growth per year of service)."""
    t = d["traffic"]
    m0 = MONTHS.index(t["open_month"].upper())
    pct, mdf = np.array(t["class_pct"], float) / 100, np.array(t["mdf"], float)
    out = np.zeros(n)
    for i in range(n):
        cal, yr = (m0 + i) % 12, i // 12
        gf = np.array([(1 + g["pct"] / 100) ** yr if g["type"] == "compound" else 1 + g["pct"] / 100 * yr
                       for g in t["growth"]])
        out[i] = t["aadtt"] * t["ddf"] * t["ldf"] * DAYS[cal] * float(np.sum(pct * mdf[cal] * gf))
    return np.cumsum(out)


# ----------------------------------------------------------------------------- table
def end_of_life(p, a):
    n = min(p["n_months"], len(a["IRI_mo"]))
    i = n - 1
    rows = [("IRI (in/mile)", p["IRI"][i], a["IRI_mo"][i]),
            ("Total rutting (in)", p["rut_total"][i], a["rutTOT_mo"][i]),
            ("AC rutting (in)", p["rut_AC"][i], a["rut_tot_AC_mo"][i]),
            ("Base rutting (in)", p["rut_base"][i], a["rut_tot_BASE_mo"][i]),
            ("Subgrade rutting (in)", p["rut_subg"][i], a["rut_tot_SUBG_mo"][i]),
            ("Bottom-up cracking (%)", p["FCbu"][i], a["FCbu_mo"][i]),
            ("Bottom-up damage (%)", p["Dbu_pct"][i], a["Dbu_pct"][i]),
            ("Thermal cracking (ft/mile)", p["TC"][i], a["TC_mo"][i]),
            ("IRI at reliability (in/mile)", p["IRI_rel"][i], a["iriAtRel"][i]),
            ("Total rutting at reliability (in)", p["rut_total_rel"][i], a["totrutAtRel"][i]),
            ("AC rutting at reliability (in)", p["rut_AC_rel"][i], a["acrutAtRel"][i]),
            ("Bottom-up cracking at reliability (%)", p["FCbu_rel"][i], a["fcbuAtRel"][i]),
            ("Cumulative ESALs", p["esal"][i], a["esal"][i] if a.get("esal") is not None else np.nan),
            ("Cumulative trucks, design lane", p["trucks"][i], a["trucks"][i] if "trucks" in a else np.nan)]
    for lab, yp, ya in layer_pairs(p, a):
        rows.append(("Rutting of %s (in)" % lab, yp[i], ya[i]))
    m = modulus_pairs(p, a)
    if m:
        for lab, Ep, Ea in m["ac"]:
            rows.append(("Mean %s, all months and quintiles (psi)" % lab, float(np.mean(Ep[:n])), float(np.mean(Ea[:n]))))
        for lab, Ep, Ea in m["unbound"]:
            rows.append(("Median %s (psi)" % lab, float(np.median(Ep[:n])),
                         float(np.median(Ea[:n])) if np.ndim(Ea) else Ea))       # median: frozen months excluded
    return [(lab, float(x), float(y), (float(y) / float(x)) if x not in (0, 0.0) and np.isfinite(x) else float("nan"))
            for lab, x, y in rows]


def layer_pairs(p, a):
    """Rutting by layer: Pavement ME rut.tmp columns (AC1, GB4, SG5 ...) paired with "rut_layers_mo" by order.
    Empty when the layer counts differ (e.g. a compacted subgrade merged into the subgrade)."""
    pl = sorted(p.get("rut_layers", {}).items(), key=lambda kv: int(kv[0][2:]))
    al = a.get("rut_layers", [])
    if not pl or len(pl) != len(al):
        return []
    return [("%s / %s" % (k, nm), yp, ya) for (k, yp), (nm, ya) in zip(pl, al)]


def _top_modulus(L):
    """Modulus used by nartfem-apd in the top sublayer of an unbound layer: monthly array or the constant E_psi."""
    t = L.get("E_monthly_psi")
    if not t:
        return float(L["E_psi"])
    return np.array(t[0] if isinstance(t[0], list) else t, float)


def modulus_pairs(p, a):
    """Pavement ME sublayers matched to what nartfem-apd reports: AC modulus of its top sublayer
    and of its bottom AC sublayer (cases.json), and the constant unbound moduli of the input."""
    if "E_top" not in a:
        return None
    acs = [s for s in p["sublayers"] if s["kind"] == "AC"]
    hac = sum(s["h"] for s in acs)
    z_top = a["TH_sub"][0] / 2 if a["TH_sub"].size else 0.25
    top = next((s for s in acs if s["top"] <= z_top < s["top"] + s["h"]), acs[0])
    out = {"ac": [("AC modulus near the surface (PME %.2g-%.2g in, nartfem 0-%.3g in)"
                   % (top["top"], top["top"] + top["h"], 2 * z_top), top["E_q"], a["E_top"]),
                  ("AC modulus at the bottom (PME %.2g-%.2g in of %.3g in)"
                   % (acs[-1]["top"], acs[-1]["top"] + acs[-1]["h"], hac), acs[-1]["E_q"], a["E_bot"])],
           "unbound": []}
    lay = a.get("input", {}).get("structure", {}).get("layers")
    if lay:
        base = next((L for L in lay if L.get("role") == "BASE"), None)
        ub = [s for s in p["sublayers"] if s["kind"] == "unbound_base"]
        sg = [s for s in p["sublayers"] if s["kind"] == "subgrade"]
        if base and ub:
            out["unbound"].append(("base modulus, top sublayer", ub[0]["E_m"], _top_modulus(base)))
        if sg:
            sgl = next((L for L in lay if L.get("role") == "SUB"), lay[-1])      # compacted subgrade if there is one
            out["unbound"].append(("subgrade modulus, top sublayer", sg[0]["E_m"], _top_modulus(sgl)))
    return out


# ----------------------------------------------------------------------------- figures
def _style(ax, title):
    ax.set_title(title, fontsize=9.5, loc="left")
    ax.grid(True, color="#e3e3e3", lw=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#9c9c9c")
    ax.tick_params(labelsize=8, colors="#444444")
    ax.set_xlabel("Pavement age (years)", fontsize=8, color="#444444")


def plot_distress(p, a, name, engine, fout, dpi):
    n = min(p["n_months"], len(a["IRI_mo"]))
    t = np.arange(1, n + 1) / 12
    panels = [("IRI (in/mile)", p["IRI"], a["IRI_mo"]),
              ("Total rutting (in)", p["rut_total"], a["rutTOT_mo"]),
              ("AC rutting (in)", p["rut_AC"], a["rut_tot_AC_mo"]),
              ("Base rutting (in)", p["rut_base"], a["rut_tot_BASE_mo"]),
              ("Subgrade rutting (in)", p["rut_subg"], a["rut_tot_SUBG_mo"]),
              ("Bottom-up cracking (% lane area)", p["FCbu"], a["FCbu_mo"]),
              ("Bottom-up fatigue damage (%)", p["Dbu_pct"], a["Dbu_pct"]),
              ("Thermal cracking (ft/mile)", p["TC"], a["TC_mo"]),
              ("Cumulative ESALs", p["esal"], a.get("esal"))]
    fig, axs = plt.subplots(3, 3, figsize=(12, 9))
    for ax, (title, yp, ya) in zip(axs.ravel(), panels):
        hp, = ax.plot(t, yp[:n], color=C_PME, lw=2, label="Pavement ME")
        ha = None
        if ya is not None:
            ha, = ax.plot(t, ya[:n], color=C_APD, lw=2, ls="--", label="nartfem-apd (%s)" % engine)
        _style(ax, title)
        ax.set_ylim(bottom=min(0, ax.get_ylim()[0]) if "IRI" not in title else None)
    fig.legend(handles=[h for h in (hp, ha) if h], loc="upper right", ncol=2, frameon=False, fontsize=9)
    fig.suptitle("%s: mean predictions (50 %% reliability)" % name, x=0.01, ha="left", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(fout, dpi=dpi); plt.close(fig)


def plot_layers(p, a, name, engine, fout, dpi):
    pairs = layer_pairs(p, a)
    if not pairs:
        return False
    n = min(p["n_months"], len(a["IRI_mo"]))
    t = np.arange(1, n + 1) / 12
    ncol = min(3, len(pairs)); nrow = int(np.ceil(len(pairs) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.1 * nrow), squeeze=False)
    for ax in axs.ravel()[len(pairs):]:
        ax.axis("off")
    for ax, (lab, yp, ya) in zip(axs.ravel(), pairs):
        hp, = ax.plot(t, yp[:n], color=C_PME, lw=2, label="Pavement ME")
        ha, = ax.plot(t, ya[:n], color=C_APD, lw=2, ls="--", label="nartfem-apd (%s)" % engine)
        _style(ax, lab + ", rutting (in)")
        ax.set_ylim(bottom=0)
    fig.legend(handles=[hp, ha], loc="upper right", ncol=2, frameon=False, fontsize=9)
    fig.suptitle("%s: rutting by layer" % name, x=0.01, ha="left", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(fout, dpi=dpi); plt.close(fig)
    return True


def plot_modulus(p, a, name, engine, fout, dpi, nshow):
    m = modulus_pairs(p, a)
    if not m:
        return False
    n = min(p["n_months"], len(a["IRI_mo"]), nshow)
    t = np.arange(1, n + 1) / 12
    npan = len(m["ac"]) + len(m["unbound"])
    fig, axs = plt.subplots(1, npan, figsize=(5.2 * npan, 3.9), squeeze=False)
    hp = ha = None
    for ax, (lab, Ep, Ea) in zip(axs[0], m["ac"]):
        hp, = ax.plot(t, Ep[:n, 2] / 1e6, color=C_PME, lw=2, label="Pavement ME")
        ha, = ax.plot(t, Ea[:n, 2] / 1e6, color=C_APD, lw=2, ls="--", label="nartfem-apd (%s)" % engine)
        ax.fill_between(t, Ep[:n, 4] / 1e6, Ep[:n, 0] / 1e6, color=C_PME, alpha=0.12, lw=0)
        ax.fill_between(t, Ea[:n, 4] / 1e6, Ea[:n, 0] / 1e6, color=C_APD, alpha=0.12, lw=0)
        _style(ax, lab[0].upper() + lab[1:] + "\nmiddle quintile (line), coldest to hottest quintile (band), million psi")
        ax.set_ylim(bottom=0)
    for ax, (lab, Ep, Ea) in zip(axs[0][len(m["ac"]):], m["unbound"]):
        ax.plot(t, Ep[:n] / 1e3, color=C_PME, lw=2)
        ax.plot(t, (Ea[:n] if np.ndim(Ea) else np.full(n, Ea)) / 1e3, color=C_APD, lw=2, ls="--")
        _style(ax, lab[0].upper() + lab[1:] + ", thousand psi (log scale)")
        ax.set_yscale("log")
    fig.legend(handles=[hp, ha], loc="upper right", ncol=2, frameon=False, fontsize=9)
    fig.suptitle("%s: layer moduli, first %d months" % (name, n), x=0.01, ha="left", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(fout, dpi=dpi); plt.close(fig)
    return True


# ----------------------------------------------------------------------------- main
# quantities of the batch summary: (label of end_of_life, short title, log axes in the scatter)
SUMMARY = [("IRI (in/mile)", "IRI (in/mile)", False),
           ("Total rutting (in)", "Total rutting (in)", False),
           ("AC rutting (in)", "AC rutting (in)", False),
           ("Base rutting (in)", "Base rutting (in)", False),
           ("Subgrade rutting (in)", "Subgrade rutting (in)", False),
           ("Bottom-up cracking (%)", "Bottom-up cracking (% lane area)", True),
           ("Bottom-up damage (%)", "Bottom-up fatigue damage (%)", True),
           ("Thermal cracking (ft/mile)", "Thermal cracking (ft/mile)", False),
           ("Cumulative ESALs", "Cumulative ESALs", True),
           ("Cumulative trucks, design lane", "Cumulative trucks, design lane", True),
           ("IRI at reliability (in/mile)", "IRI at reliability (in/mile)", False),
           ("Total rutting at reliability (in)", "Total rutting at reliability (in)", False),
           ("AC rutting at reliability (in)", "AC rutting at reliability (in)", False),
           ("Bottom-up cracking at reliability (%)", "Bottom-up cracking at reliability (%)", True)]
N_SCATTER = 9                    # the first N_SCATTER quantities of SUMMARY are drawn


def project_info(a):
    """Structure, traffic and options of a project from its .apd.json input (empty without the input)."""
    d = a.get("input")
    if not d:
        return {}
    L = d["structure"]["layers"]
    ac = [x for x in L if x.get("role") == "AC" or "ac" in x]
    base = [x for x in L[:-1] if x.get("role") == "BASE"]
    csg = [x for x in L[:-1] if x.get("role") == "SUB"]
    cv = d.get("conversion", {})
    opt = a.get("options") or {}
    return {"design life (yr)": d["analysis"]["design_life_yr"],
            "AC layers": len(ac), "AC thickness (in)": sum(x["thickness_in"] for x in ac),
            "base thickness (in)": sum(x["thickness_in"] for x in base),
            "base modulus (psi)": base[0]["E_psi"] if base else "",
            "compacted subgrade (in)": sum(x["thickness_in"] for x in csg),
            "subgrade modulus (psi)": L[-1].get("E_psi", ""),
            "AADTT": d["traffic"]["aadtt"], "speed (mph)": d["traffic"]["speed_mph"],
            "MAAT (F)": cv.get("MAAT_F", ""), "climate file": d["climate"].get("file", ""),
            "monthly unbound moduli": int(any("E_monthly_psi" in x for x in L)),
            "subgrade sublayers": int(bool(L[-1].get("sublayers_in"))),
            "round_daily_axles": opt.get("round_daily_axles", ""), "rut_wander": opt.get("rut_wander", ""),
            "unbound_rut_modulus": opt.get("unbound_rut_modulus", "")}


def compare_one(name, engine, apd_out, pme_out, apd_in, out_dir, dpi, nshow, log=print, figures=True, verbose=True):
    p = read_pme(os.path.join(pme_out, name))
    a = read_apd(os.path.join(apd_out, "%s-%s-output.json" % (name, engine)), apd_in)
    if p["n_months"] != len(a["IRI_mo"]):
        log("   NOTE %s: %d months in Pavement ME, %d in nartfem-apd; the common part is compared"
            % (name, p["n_months"], len(a["IRI_mo"])))
    rows = end_of_life(p, a)
    stem = os.path.join(out_dir, "%s-%s-vs-pme" % (name, engine))
    with open(stem + ".csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["quantity (end of design life)", "Pavement ME", "nartfem-apd", "nartfem / PME"])
        for lab, x, y, r in rows:
            w.writerow([lab, "%.6g" % x, "%.6g" % y, "%.3f" % r])
    if figures:
        plot_distress(p, a, name, engine, stem + "_distress.png", dpi)
        plot_modulus(p, a, name, engine, stem + "_modulus.png", dpi, nshow)
        plot_layers(p, a, name, engine, stem + "_rut_layers.png", dpi)
    if verbose:
        log("%s  (%s)" % (name, engine))
        for lab, x, y, r in rows:
            log("   %-62s %12.5g %12.5g   ratio %6.3f" % (lab[:62], x, y, r))
    return rows, project_info(a)


# ----------------------------------------------------------------------------- batch summary
def batch_table(summary):
    """{label: (names, PME values, nartfem values)} for the SUMMARY quantities, finite pairs only."""
    T = {}
    for lab, _, _ in SUMMARY:
        nm, x, y = [], [], []
        for name, rows, _ in summary:
            r = next((q for q in rows if q[0] == lab), None)
            if r is not None and np.isfinite(r[1]) and np.isfinite(r[2]):
                nm.append(name); x.append(r[1]); y.append(r[2])
        T[lab] = (nm, np.array(x, float), np.array(y, float))
    return T


def batch_stats(T, fout):
    """Ratio nartfem-apd / Pavement ME per quantity (projects with a Pavement ME value of zero are left out)."""
    stats = []
    with open(fout, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["quantity", "projects", "projects with PME = 0", "median ratio", "mean ratio", "P10", "P90", "min", "max",
                    "share within +/- 20 %", "PME median", "nartfem median"])
        for lab, _, _ in SUMMARY:
            nm, x, y = T[lab]
            ok = x != 0
            r = y[ok] / x[ok]
            if r.size:
                row = [np.median(r), np.mean(r), np.percentile(r, 10), np.percentile(r, 90), r.min(), r.max(),
                       np.mean(np.abs(r - 1) <= 0.2), np.median(x), np.median(y)]
            else:
                row = [np.nan] * 9
            stats.append((lab, len(x), int((~ok).sum()), r))
            w.writerow([lab, len(x), int((~ok).sum())] + ["%.4g" % v for v in row])
    return stats


def plot_scatter(T, engine, fout, dpi):
    items = SUMMARY[:N_SCATTER]
    fig, axs = plt.subplots(3, 3, figsize=(12, 11.5))
    for ax, (lab, title, logax) in zip(axs.ravel(), items):
        nm, x, y = T[lab]
        _style(ax, title)
        ax.set_xlabel("Pavement ME", fontsize=8, color="#444444")
        ax.set_ylabel("nartfem-apd (%s)" % engine, fontsize=8, color="#444444")
        if not x.size:
            continue
        pos = (x > 0) & (y > 0)
        uselog = logax and pos.sum() >= 2
        xs, ys = (x[pos], y[pos]) if uselog else (x, y)
        lo, hi = min(xs.min(), ys.min()), max(xs.max(), ys.max())
        if uselog:
            lo, hi = lo / 1.5, hi * 1.5
            ax.set_xscale("log"); ax.set_yscale("log")
        else:
            pad = 0.05 * (hi - lo) if hi > lo else 0.05 * abs(hi) + 1e-12
            lo, hi = lo - pad, hi + pad
        ax.plot([lo, hi], [lo, hi], color="#9c9c9c", lw=1, zorder=1)                 # line of equality
        ax.scatter(xs, ys, s=22, color=C_PME, edgecolor="white", linewidth=0.6, zorder=2)
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal", adjustable="box")
        ok = x != 0
        note = "%d projects" % len(x)
        if ok.any():
            note += ", median ratio %.2f" % np.median(y[ok] / x[ok])
        if uselog and (~pos).any():
            note += "\n%d with a zero not shown" % int((~pos).sum())
        ax.text(0.04, 0.96, note, transform=ax.transAxes, va="top", fontsize=8, color="#444444")
    fig.suptitle("End of design life, one point per project; grey line = equal values", x=0.01, ha="left", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(fout, dpi=dpi); plt.close(fig)


def plot_ratios(stats, engine, fout, dpi, lo=0.1, hi=10.0):
    """One row per quantity; ratios outside [lo, hi] are drawn at the edge and counted in the label."""
    rows = [(lab, r) for (lab, n, nz, r) in stats[:N_SCATTER] if r.size]
    if not rows:
        return
    fig, ax = plt.subplots(figsize=(10, 0.55 * len(rows) + 1.9))
    rng = np.random.default_rng(0)
    for i, (lab, r) in enumerate(rows):
        yy = len(rows) - 1 - i
        rc = np.clip(r, lo, hi)
        ax.scatter(rc, yy + rng.uniform(-0.16, 0.16, rc.size), s=14, color=C_PME, alpha=0.55, linewidth=0, zorder=2)
        q10, med, q90 = np.percentile(r, [10, 50, 90])
        ax.plot(np.clip([q10, q90], lo, hi), [yy, yy], color="#222222", lw=2, zorder=3)
        ax.plot([min(max(med, lo), hi)], [yy], marker="|", ms=16, mew=2.5, color="#222222", zorder=4)
        out = int((r < lo).sum()), int((r > hi).sum())
        note = "median %.2f" % med
        if out[0]:
            note += ", %d below %g" % (out[0], lo)
        if out[1]:
            note += ", %d above %g" % (out[1], hi)
        ax.text(1.01, yy, note, transform=ax.get_yaxis_transform(), va="center", fontsize=8, color="#444444")
    ax.axvline(1.0, color="#9c9c9c", lw=1, zorder=1)
    ax.set_xscale("log"); ax.set_xlim(lo / 1.08, hi * 1.08)
    ax.set_xticks([0.1, 0.2, 0.5, 1, 2, 5, 10]); ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "2", "5", "10"])
    ax.minorticks_off()
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([lab for lab, _ in rows][::-1], fontsize=9)
    _style(ax, "nartfem-apd (%s) / Pavement ME at the end of design life, %d projects" % (engine, max(r.size for _, r in rows)))
    ax.set_xlabel("ratio (log scale): one dot per project, bar = 10th to 90th percentile, tick = median",
                  fontsize=8, color="#444444")
    ax.grid(axis="y", visible=False)
    fig.tight_layout(rect=(0, 0, 0.84, 1))
    fig.savefig(fout, dpi=dpi); plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--apd-out", default=CONFIG["APD_OUT_DIR"]); ap.add_argument("--pme-out", default=CONFIG["PME_OUTPUT_DIR"])
    ap.add_argument("--apd-in", default=CONFIG["APD_IN_DIR"]); ap.add_argument("--out", default=CONFIG["OUT_DIR"])
    ap.add_argument("--engine", default=CONFIG["ENGINE"]); ap.add_argument("--names", nargs="*", default=CONFIG["NAMES"])
    ap.add_argument("--no-project-figures", action="store_true", default=not CONFIG["PER_PROJECT_FIGURES"])
    a = ap.parse_args(argv)
    out_dir = a.out or os.path.join(a.apd_out, "compare_pme")
    os.makedirs(out_dir, exist_ok=True)
    suffix = "-%s-output.json" % a.engine
    names = a.names or sorted(os.path.basename(f)[:-len(suffix)] for f in glob.glob(os.path.join(a.apd_out, "*" + suffix)))
    verbose = len(names) <= 3
    summary, failed = [], []
    for k, nm in enumerate(names):
        if not os.path.exists(os.path.join(a.pme_out, nm, "Report.json")):
            failed.append((nm, "no Pavement ME Report.json")); print("SKIPPED %s: no Pavement ME Report.json" % nm); continue
        try:
            rows, info = compare_one(nm, a.engine, a.apd_out, a.pme_out, a.apd_in, out_dir, CONFIG["DPI"],
                                     CONFIG["MODULUS_MONTHS"], figures=not a.no_project_figures, verbose=verbose)
        except Exception as e:                        # one bad project must not stop the batch; it is listed
            failed.append((nm, "%s: %s" % (type(e).__name__, e))); print("FAILED  %s: %s: %s" % (nm, type(e).__name__, e))
            continue
        summary.append((nm, rows, info))
        if not verbose:
            d = {r[0]: r[3] for r in rows}
            print("%4d/%d %-40s ratios: total rut %.2f, AC %.2f, base %.2f, subgrade %.2f, BU damage %.2f, IRI %.2f"
                  % (k + 1, len(names), nm[:40], d["Total rutting (in)"], d["AC rutting (in)"], d["Base rutting (in)"],
                     d["Subgrade rutting (in)"], d["Bottom-up damage (%)"], d["IRI (in/mile)"]))
    with open(os.path.join(out_dir, "failed-%s-vs-pme.csv" % a.engine), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["project", "reason"]); w.writerows(failed)
    if summary:
        labs = [lab for lab, _, _ in SUMMARY]
        icol = list(dict.fromkeys(k for _, _, info in summary for k in info))
        with open(os.path.join(out_dir, "summary-%s-vs-pme.csv" % a.engine), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["project"] + icol + [x for lab in labs for x in (lab + " | PME", lab + " | nartfem", lab + " | ratio")])
            for nm, rows, info in summary:
                d = {r[0]: r for r in rows}
                w.writerow([nm] + [info.get(k, "") for k in icol]
                           + [("%.6g" % v if np.isfinite(v) else "") for lab in labs
                              for v in (d[lab][1:] if lab in d else (np.nan,) * 3)])
        T = batch_table(summary)
        stats = batch_stats(T, os.path.join(out_dir, "summary_stats-%s-vs-pme.csv" % a.engine))
        if len(summary) > 1:
            plot_scatter(T, a.engine, os.path.join(out_dir, "summary-%s-vs-pme_scatter.png" % a.engine), CONFIG["DPI"])
            plot_ratios(stats, a.engine, os.path.join(out_dir, "summary-%s-vs-pme_ratios.png" % a.engine), CONFIG["DPI"])
        print("\n%-40s %9s %8s %8s %8s" % ("quantity", "projects", "median", "P10", "P90"))
        for lab, n, nz, r in stats:
            if r.size:
                print("%-40s %9d %8.3f %8.3f %8.3f" % (lab[:40], n, np.median(r), np.percentile(r, 10), np.percentile(r, 90)))
    print("%d compared, %d skipped or failed; results in %s" % (len(summary), len(failed), out_dir))


if __name__ == "__main__":
    main()
