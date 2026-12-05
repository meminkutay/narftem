"""Diagnose the difference between two runs of the same input (normally matlea vs nartfem) from
their -cases.json files: per climate case, the ratio B/A of every critical strain, for every axle
group, against the AC modulus of the case.

    python scripts/apd_diagnose_cases.py                       (CONFIG block)
    python scripts/apd_diagnose_cases.py A-cases.json B-cases.json [--out DIR] [--noplot]

Output: a table (mean, min, max ratio; ratio in the softest and stiffest 10 % of the cases; the
correlation of the ratio with log E_AC; the damage-weighted effect) and, unless --noplot, one PNG
per response with ratio vs E_AC and ratio vs time.

Reading the table:
  * a ratio that is constant over E_AC and over the axle groups is a systematic offset of the
    response evaluation (domain size, mesh, point evaluation);
  * a ratio that changes with E_AC is a stiffness-contrast effect (warm cases = soft AC);
  * a ratio that changes from single to tandem/tridem/quad comes from the superposition of the
    far tires (strains at large radius);
  * 'damage effect' is mean(ratio^n) with n = 3.9 for the fatigue strains and 1.35 for the
    vertical strains: what the strain difference alone does to the damage / rutting.
"""
from __future__ import annotations
import json
import os
import sys
import numpy as np

# ----------------------------------------------------------------------------- CONFIG
BASE = "/Users/Kutay/MEAPARuns/meapa_nartfem/MDOT_WBT_Study/out"
CONFIG = dict(
    A=f"{BASE}/FL_AC3_B5_SG4k_linear_finer-matlea-cases.json",      # reference
    B=f"{BASE}/FL_AC3_B5_SG4k_linear_finer-nartfem-cases.json",     # compared; ratios are B / A
    OUT_DIR=f"{BASE}/diagnose",
    PLOT=True,
)
# -------------------------------------------------------------------------------------

RESP = [("eps_bu", "AC-bottom tensile strain", 3.9), ("eps_td", "near-surface principal strain", 3.9),
        ("eps_v_ac", "AC vertical strain", 1.35), ("eps_v_base", "base-top vertical strain", 1.35),
        ("eps_v_subg", "subgrade-top vertical strain", 1.35)]
AXLES = [("si", "single"), ("ta", "tandem"), ("tr", "tridem"), ("qd", "quad")]


def diagnose(pa, pb, out_dir=None, plot=True):
    with open(pa) as f:
        A = json.load(f)
    with open(pb) as f:
        B = json.load(f)
    if len(A) != len(B):
        raise SystemExit("the two files have a different number of cases (%d vs %d): not the same input / design life" % (len(A), len(B)))
    E = np.array([r["E_AC_bot"] for r in A]); Eb = np.array([r["E_AC_bot"] for r in B])
    if not np.allclose(E, Eb, rtol=1e-9):
        print("WARNING: E_AC differs between the two files (max rel. diff %.2e) - different input?" % np.max(np.abs(E / Eb - 1)))
    order = np.argsort(E); n10 = max(1, len(E) // 10)
    soft, stiff = order[:n10], order[-n10:]
    lines = []
    P = lines.append
    P("A = %s" % os.path.basename(pa)); P("B = %s" % os.path.basename(pb))
    P("%d climate cases; E_AC at the bottom-up depth: %.0f to %.0f psi (median %.0f)" % (len(E), E.min(), E.max(), np.median(E)))
    P("")
    P("%-30s %-7s %7s %7s %7s %9s %9s %7s %8s" % ("response (ratio B/A)", "axle", "mean", "min", "max", "soft 10%", "stiff 10%", "corr", "damage"))
    ratios = {}
    for key, lab, n in RESP:
        for ax, axn in AXLES:
            a = np.array([r[key][ax] for r in A]); b = np.array([r[key][ax] for r in B])
            m = a > 0
            rr = np.full(a.size, np.nan); rr[m] = b[m] / a[m]
            ratios[(key, ax)] = rr
            ok = np.isfinite(rr)
            corr = np.corrcoef(np.log(E[ok]), rr[ok])[0, 1] if ok.sum() > 2 and np.nanstd(rr) > 0 else 0.0
            P("%-30s %-7s %7.3f %7.3f %7.3f %9.3f %9.3f %+7.2f %8.3f" % (lab, axn, np.nanmean(rr), np.nanmin(rr), np.nanmax(rr),
              np.nanmean(rr[soft]), np.nanmean(rr[stiff]), corr, np.nanmean(rr ** n)))
        P("")
    lm = [r.get("layer_moduli") for r in B if r.get("layer_moduli")]
    if lm:
        lm = np.array(lm)
        P("layer moduli of B (geometric mean per FE layer, single-axle solve), psi  min / mean / max:")
        for j in range(lm.shape[1]):
            P("  layer %d: %.0f / %.0f / %.0f" % (j + 1, lm[:, j].min(), lm[:, j].mean(), lm[:, j].max()))
    txt = "\n".join(lines)
    print(txt)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, "diagnose.txt"), "w") as f:
            f.write(txt + "\n")
        print("->", os.path.join(out_dir, "diagnose.txt"))
    if plot and out_dir:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        t = (np.arange(len(E)) + 0.5) / 60.0                       # years (5 quintiles x 12 months)
        marks = {"si": "o", "ta": "s", "tr": "^", "qd": "x"}
        for key, lab, n in RESP:
            fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8))
            for ax, axn in AXLES:
                rr = ratios[(key, ax)]
                a1.semilogx(E, rr, marks[ax], ms=3, alpha=.6, label=axn)
                a2.plot(t, rr, marks[ax], ms=2.5, alpha=.6, label=axn)
            for a in (a1, a2):
                a.axhline(1.0, color="k", lw=0.8); a.grid(alpha=.3); a.set_ylabel("ratio B / A"); a.legend(fontsize=8)
            a1.set_xlabel("E_AC at the bottom-up depth (psi)"); a2.set_xlabel("years")
            fig.suptitle("%s: %s / %s" % (lab, os.path.basename(pb).replace("-cases.json", ""), os.path.basename(pa).replace("-cases.json", "")), fontsize=10)
            fig.tight_layout(rect=(0, 0, 1, 0.95))
            p = os.path.join(out_dir, "diagnose_%s.png" % key)
            fig.savefig(p, dpi=130); plt.close(fig)
            print("->", p)
    return ratios


if __name__ == "__main__":
    a = sys.argv[1:]
    out = CONFIG["OUT_DIR"]; plot = CONFIG["PLOT"]
    if "--noplot" in a:
        a.remove("--noplot"); plot = False
    if "--out" in a:
        i = a.index("--out"); out = a[i + 1]; a = a[:i] + a[i + 2:]
    diagnose(a[0] if a else CONFIG["A"], a[1] if len(a) > 1 else CONFIG["B"], out, plot)
