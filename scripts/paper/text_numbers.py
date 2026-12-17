"""Every number in the RA paper's text, generated from released result files (D106).
Writes docs/papers/ra/numbers.tex: one \\newcommand per number, with its source as a comment. The text uses only these
macros for measured values; tests/test_paper_numbers.py regenerates the file and fails if it differs or if main.tex uses
an undefined macro. Derived numbers are computed here, in the open, from the same files."""
from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from common import ROOT, get, load  # noqa: E402

G = lambda g: f"results/gates/{g}.json"
F2 = "{:.2f}"; F3 = "{:.3f}"; F1 = "{:.1f}"; D = "{:d}"; P0 = "{:.0%}"

REG = [  # (macro, source, path, fmt)
    # threshold (claims 1, 2)
    ("aOne", G("G1"), ["rows", {"K": 1.0}, "alpha"], F2), ("aOneLo", G("G1"), ["rows", {"K": 1.0}, "ci", 0], F2),
    ("aOneHi", G("G1"), ["rows", {"K": 1.0}, "ci", 1], F2), ("aOneFive", G("G1"), ["rows", {"K": 1.5}, "alpha"], F2),
    ("aOneFiveLo", G("G1"), ["rows", {"K": 1.5}, "ci", 0], F2), ("aTwo", G("G1"), ["rows", {"K": 2.0}, "alpha"], F2),
    ("aZero", G("G1"), ["rows", {"K": 0}, "alpha"], F2), ("aHalf", G("G1"), ["rows", {"K": 0.5}, "alpha"], F2),
    ("surOneFive", G("G1r"), ["rows", {"K": 1.5}, "alpha_sur"], F2), ("surFour", G("G1r"), ["rows", {"K": 4.0}, "alpha_sur"], F2),
    ("KcHalf", G("G2"), ["rows", {"sigma": 0.5}, "K_c"], F2),
    ("ewChi", G("G2eF"), ["checks", "chi", "early_ratio"], F2), ("ewTau", G("G2eF"), ["checks", "tau", "early_ratio"], F2),
    ("ewK", G("G2eF"), ["checks", "chi", "early_K"], F2), ("ewKc", G("G2eF"), ["K_c"], F2),
    ("ewChiPeak", G("G2eF"), ["checks", "chi", "peak_K"], F2), ("ewTauPeak", G("G2eF"), ["checks", "tau", "peak_K"], F2),
    # difference and the ceiling (claims 3, 4)
    ("KsLo", G("G2"), ["rows", 0, "K_c_over_sigma"], F2), ("KsHi", G("G2"), ["rows", -1, "K_c_over_sigma"], F2),
    ("sLo", G("G2"), ["rows", 0, "sigma"], "{:g}"), ("sHi", G("G2"), ["rows", -1, "sigma"], "{:g}"),
    ("plNineLow", G("PL9a"), ["rows", 0, "robust_frac"], F2), ("plNineHigh", G("PL9a"), ["rows", 1, "robust_frac"], F2),
    ("plTwelveBest", G("PL12a"), ["cells_cost", {"K": 1.1875}, "robust_frac"], F3), ("plTwelveFirst", G("PL12a"), ["cells_cost", {"K": 1.0}, "robust_frac"], F2),
    ("plTwelveNMax", G("PL12a"), ["cells_cost", {"K": 1.1875}, "best_N"], D), ("plTwelveNMin", G("PL12a"), ["cells_cost", {"K": 1.0}, "best_N"], D),
    ("plTwelveRep", G("PL12b"), ["cells", {"K": 1.0}, "robust_frac"], F3),
    # mosaic (claims 5-8)
    ("starAlpha", "results/p3/summary.json", ["table", 1, "alpha"], F2),
    ("zTwoTop", G("Z2"), ["rows", 0, "top_oci"], F2), ("zTwoPeer", G("Z2"), ["rows", 0, "peer_oci"], F2),
    ("zOneYc", G("Z1"), ["rows", 1, "yc_ratio"], F2), ("zOneOci", G("Z1"), ["rows", 1, "oci"], F2),
    ("zFourTop", G("Z4"), ["rows", 1, "mean"], F3), ("zFourFlat", G("Z4"), ["rows", 0, "mean"], F3),
    ("zFiveLost", G("Z5"), ["lost_top", 0, "within_rel"], F3),
    ("mOneSwing", G("M1"), ["rows", 0, "swing_held"], F2), ("mOneFrozen", G("M1"), ["rows", 0, "frozen_held"], F2),
    ("mFourTwo", G("M4"), ["rows", 0, "two_part_locked"], F2), ("mFourCen", G("M4"), ["rows", 0, "centroid_locked"], F2),
    ("vFrac", G("V"), ["resolved_frac"], F3), ("bxFourRho", G("BX4a"), ["rho_pooled"], F2),
    # coordinator (claims 9-12)
    ("xThreeFrac", G("X3"), ["frac"], F2), ("xFiveRho", G("X5"), ["rho"], F2), ("xSixRho", G("X6F"), ["rho"], F2),
    ("bxSevenC", G("BX7c"), ["rho", "pooled"], F3), ("bxSevenCglob", G("BX7c"), ["reported", "r", "pooled"], F2),
    ("wallFrac", G("BX10a"), ["frac"], F3), ("wallN", G("BX10a"), ["n"], D), ("throttleMax", G("BX10b"), ["max_pace_err"], F3),
    ("throttleMean", G("BX10b"), ["mean_pace_err"], F3),
    # clock (claims 13-16)
    ("staleRhoA", G("BX6b"), ["rows_ii", {"N": 128}, "spearman"], F2), ("staleRhoB", G("BX6b"), ["rows_ii", {"N": 256}, "spearman"], F2),
    ("bxNineHeld", G("BX9a"), ["held"], D), ("bxNineN", G("BX9a"), ["n"], D),
    ("bfOneIdeal", G("BF1a"), ["ideal_locked"], D), ("bfOneRho", G("BF1b"), ["rho"], F2),
    ("bfTwoDiffA", G("BF2a"), ["rows", 0, "diff"], F2), ("bfTwoDiffB", G("BF2a"), ["rows", 1, "diff"], F2),
    ("bfTwoShB", G("BF2a"), ["rows", 1, "shared"], F2), ("bfTwoAsB", G("BF2a"), ["rows", 1, "async"], F2),
    ("bfFiveHub", G("BF5a"), ["rows", 4, "scores", 0], F2),
    ("gTwoeChi", G("G2e"), ["checks", "chi", "early_ratio"], F2), ("gTwoeTau", G("G2e"), ["checks", "tau", "early_ratio"], F2),
    ("gFourOcells", G("G4o"), ["cells_positive"], D),
    ("predN", "results/studies/bridge/bx5/predictions.json", ["n_sealed"], D), ("predInf", "results/studies/bridge/bx5/predictions.json", ["n_g6n_informative"], D),
    ("predChan", "results/studies/bridge/bx5/predictions.json", ["by_family", "channel", "sealed"], D),
    ("predCentre", "results/studies/bridge/bx5/predictions.json", ["by_family", "centre", "sealed"], D),
    ("predPairs", "results/studies/bridge/bx5/predictions.json", ["rows"], None),
]


def computed():
    """Derived numbers, each computed from released files in plain view."""
    out = {}
    cs = [c for f in ("results/p3/cells_0.json", "results/p3/cells_1.json") for c in load(f)["cells"]]
    h = np.concatenate([c["hhi"] for c in cs]); r2 = np.concatenate([np.square(c["r"]) for c in cs])
    out["concRho"] = (f"{np.corrcoef(h, r2)[0, 1]:.2f}", "corr(HHI, r^2) over all P3.1 runs, results/p3/cells_*.json")
    out["concRuns"] = (f"{len(h):,}".replace(",", "{,}"), "number of P3.1 runs")
    t = load("results/p3/summary.json")["table"]; a = {x["K"]: x for x in t if x["topo"] == "all_to_all"}; s = {x["K"]: x for x in t if x["topo"] == "star"}
    rat = [s[K]["y_by_N"][-1] / a[K]["y_by_N"][-1] for K in (2.0, 3.0, 4.0)]
    out["starLo"] = (f"{min(rat):.0%}".replace("%", r"\%"), "star / all-to-all output at N 256, K 2-4, results/p3/summary.json")
    out["starHi"] = (f"{max(rat):.0%}".replace("%", r"\%"), "same")
    hy = load("results/p1/hysteresis.json")["runs"]; K = np.array(hy[0]["K"]); i = int(np.argmin(abs(K - 1.25)))
    out["hyUp"] = (f"{np.mean([r['r_up'] for r in hy], 0)[i]:.2f}", "mean r_up at K 1.25 over hysteresis runs, results/p1/hysteresis.json")
    out["hyDown"] = (f"{np.mean([r['r_down'] for r in hy], 0)[i]:.2f}", "mean r_down at K 1.25")
    m2 = [c for c in load(G("M2"))["cells"] if c["ok"]]
    out["mTwoLo"] = (f"{min(c['preferred'] for c in m2):.0%}".replace("%", r"\%"), "M2 passing cells: preferred share, min")
    out["mTwoHi"] = (f"{max(c['preferred'] for c in m2):.0%}".replace("%", r"\%"), "M2 passing cells: preferred share, max")
    rows = load(G("BX9b"))["rows"]; rh = [r["rho"] for r in rows if r["contrast"] != "M1"]
    out["timeRhoLo"] = (f"{min(rh):.2f}", "BX9b rho, rules with a centre of their own"); out["timeRhoHi"] = (f"{max(rh):.2f}", "same")
    rat7 = [r["ratio"] for r in load(G("BX7a"))["rows"]]
    out["bxSevenDev"] = (f"{max(abs(1 - x) for x in rat7):.0%}".replace("%", r"\%"), "BX7a max |1 - measured/predicted|")
    six = [r["ratio"] for r in load(G("BX6a"))["rows"]]
    out["bxSixDev"] = (f"{max(abs(1 - x) for x in six):.1%}".replace("%", r"\%"), "BX6a max |1 - Kc(1-q)/Kc0|")
    t4 = load(G("X4F"))["table"]; hub = [t4[k]["jitter"] / t4[k]["drag"] for k in ("H", "H10", "HP")]
    out["jitLo"] = (f"{min(hub):.1f}", "X4F jitter/drag, hub arms H, H10, HP"); out["jitHi"] = (f"{max(hub):.1f}", "same")
    out["zThreeErr"] = (f"{max(x['median_err'] for x in load(G('Z3'))['precision']):.3f}", "Z3 largest median role error (rad)")
    out["xThreeN"] = (str(len(load(G("X3"))["rows"])), "X3 number of cells")
    b4 = load(G("BX4b"))["rows"]; out["bxFourBok"] = (str(sum(r["ok"] for r in b4)), "BX4b cells passing"); out["bxFourBn"] = (str(len(b4)), "BX4b cells")
    m2 = load(G("M2"))["cells"]; out["mTwoCtl"] = (f"{np.mean([c['control'] for c in m2]):.2f}", "M2 mean control preferred share")
    bx3 = {(c["N"], c["name"]): c for c in load("results/studies/bridge/bx3/summary.json")["cells"] if c["tempo"] == 1.0}
    unev = bx3[(256, "hold_q0.5_d1")]["Kc"] / bx3[(256, "hold_t1.5")]["Kc"] - 1
    out["unevenMax"] = (f"{unev:.0%}".replace("%", r"\%"), "BX.3: Kc(hold_q0.5_d1)/Kc(hold_t1.5) - 1 at tempo 1, N 256 (equal tempo x mean age 1.5; not gated)")
    import re
    scope = r"^(G1|G1r|G2|G2c|G2cF|G2e|G2eF|G4[a-z]*|X\d+F?|Y\d|Z\d|M\d|V|BX\d+[a-c]?|BF\d[a-b]|PL9[ab]|PL12[ab])\.json$"  # = ra_export GATES
    gs = [os.path.basename(f) for f in glob.glob(os.path.join(ROOT, "results/gates/*.json")) if re.match(scope, os.path.basename(f))]
    fails = sorted(g[:-5] for g in gs if not load(G(g[:-5]))["pass"]); out["gatesN"] = (str(len(gs)), "gates in RA scope")
    out["failN"] = (str(len(fails)), "failed gates in RA scope: " + ", ".join(fails))
    out["wallPct"] = (f"{load(G('BX10a'))['frac']:.1%}".replace("%", r"\%"), "BX10a frac as a percentage")
    from common import seal_list
    inscope = [x for x in seal_list() if x["id"] in ["S1"] + [f"S{i}" for i in range(9, 30)]]  # = ra_export SEALS
    out["sealsN"] = (str(len(inscope)), "seals in RA scope (S1, S9-S29)")
    out["protN"] = (str(sum(1 for x in inscope for f in x["files"] if os.path.basename(f).startswith("protocol_"))), "sealed protocol files in RA scope")
    return out


def name(m):
    return "\\n" + m


def build():
    lines = ["% generated by scripts/paper/text_numbers.py from released result files; do not edit"]
    for m, src, path, fmt in REG:
        v = get(src, path)
        if fmt is None:
            v, fmt = len(v), D
        lines.append(f"\\newcommand{{{name(m)}}}{{{fmt.format(v)}}} % {src} {json.dumps(path, ensure_ascii=False)}")
    for m, (v, how) in computed().items():
        lines.append(f"\\newcommand{{{name(m)}}}{{{v}}} % {how}")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    open(os.path.join(ROOT, "docs/papers/ra/numbers.tex"), "w", encoding="utf-8", newline="\n").write(build())
    print("numbers.tex written")
