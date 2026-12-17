"""Fig 4: difference raises the threshold (C3; G2) and the three phases with link cost (C4; PL9, PL12)."""
import numpy as np
from common import S1, S2, S3, INK2, Caption, load, plt

cap = Caption(4); g2 = load("results/gates/G2.json")["rows"]
fig, ax = plt.subplots(1, 2, figsize=(7.4, 2.9))
s = [r["sigma"] for r in g2]; kr = [r["K_c_over_sigma"] for r in g2]
lo = [r["K_c_ci"][0] / r["sigma"] for r in g2]; hi = [r["K_c_ci"][1] / r["sigma"] for r in g2]
ax[0].fill_between(s, lo, hi, color=S1, alpha=0.18, lw=0); ax[0].plot(s, kr, "-o", color=S1)
ax[0].set_xlabel("spread of natural paces σ (jaggedness)"); ax[0].set_ylabel("threshold / spread (K_c / σ)")
ax[0].set_title("difference costs more than proportionally", loc="left", fontsize=9)
ph = {"solo": 0, "bounded": 1, "unbounded": 2}; col = {0: INK2, 1: S2, 2: S1}
rowsy = {("PL9", 0.02): 0, ("PL12", 0.02): 1, ("PL9", 0.1): 2.6, ("PL12", 0.1): 3.6}
for study in ("PL9", "PL12"):
    for c in load(f"results/gates/{study}b.json")["cells"]:
        if 0.7 <= c["K"] <= 1.6:
            y = rowsy[(study, c["cost"])]; ok = c["robust_frac"] >= 0.90
            ax[1].scatter(c["K"], y, s=70, color=col[ph[c["phase"]]] if ok else "white", edgecolor=col[ph[c["phase"]]], linewidth=1.5)
ax[1].set_yticks(list(rowsy.values())); ax[1].set_yticklabels(["cost 0.02 · PL9", "cost 0.02 · PL12", "cost 0.1 · PL9", "cost 0.1 · PL12"])
ax[1].set_ylim(-0.7, 4.6); ax[1].set_xlim(0.62, 1.62); ax[1].grid(axis="y", visible=False)
ax[1].set_xlabel("coupling K"); ax[1].set_title("phase by coupling (filled = robust ≥ 0.90)", loc="left", fontsize=9)
for lab, cc, xx in (("solo", INK2, 0.68), ("bounded", S2, 0.98), ("unbounded", S1, 1.34)):
    ax[1].text(xx, 4.25, lab, color=INK2, fontsize=8); ax[1].scatter(xx - 0.018, 4.33, s=30, color=cc)
k1 = cap.num("Kc_sigma_lo", "results/gates/G2.json", ["rows", 0, "K_c_over_sigma"]); k2 = cap.num("Kc_sigma_hi", "results/gates/G2.json", ["rows", -1, "K_c_over_sigma"])
b = cap.num("pl12_best", "results/gates/PL12a.json", ["cells_cost", {"K": 1.1875}, "robust_frac"], "{:.3f}")
text = (f"Left: the threshold grows faster than the spread of natural paces, from {k1} to {k2} times it (G2; 95% CI shaded). Right: phase of net "
        f"output with a per-link cost, from PL9 (step 0.125) and PL12 (step 0.0625), 40 fresh seeds each; filled markers are bootstrap-robust (≥ 0.90), open markers are not. At the "
        f"low cost every phase is robust somewhere; at the higher cost the bounded band is contiguous but its best cell reaches {b}, short of the "
        "sealed 0.90 (PL9a, PL9b, PL12a failed; Section 4).")
cap.save(fig, text, "The price of difference, and the Coasean ceiling")
