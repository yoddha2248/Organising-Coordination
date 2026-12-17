"""Fig 10: errors of value are buffered, errors of time are not; a shared board helps emergent order (claims 14, 15)."""
import numpy as np
from common import S1, S2, S3, S4, INK2, Caption, load, plt

cap = Caption(10)
cells = load("results/studies/bridge/bx6/summary.json")["cells"]
rules = ["X3", "Z1", "Z4", "M1"]; names = {"G4c": "coordinator", "X3": "hub", "Z1": "top of nest", "Z4": "containment", "M1": "emergent mosaic"}; cols = {"G4c": S4, "X3": S2, "Z1": S3, "Z4": INK2, "M1": S1}
fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.9), gridspec_kw={"wspace": 0.35})
bf = load("results/gates/BF1a.json")
vals = [("ideal", bf["ideal_locked"] / 20)] + [(r["kind"], r["locked"] / 20) for r in bf["rows"]]
ax[0].bar(range(len(vals)), [v for _, v in vals], color=[INK2] + [S4] * 3)
ax[0].set_xticks(range(len(vals))); ax[0].set_xticklabels([k for k, _ in vals], fontsize=7); ax[0].set_ylim(0, 1.05)
ax[0].set_ylabel("share of runs holding"); ax[0].set_title("value errors", loc="left", fontsize=9)
for name in ["G4c"] + rules:
    pts = sorted([(c["age"], c["score"]) for c in cells if c["contrast"] == name and c["age"] is not None])
    if pts:
        ax[1].plot([p[0] for p in pts], [p[1] for p in pts], "o", ms=3.5, color=cols[name], label=names[name])
ax[1].set_xlabel("mean age of information (tu)"); ax[1].set_title("time errors", loc="left", fontsize=9); ax[1].set_ylim(-0.05, 1.5); ax[1].set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0]); ax[1].legend(fontsize=6.5, ncol=2, loc="upper center", bbox_to_anchor=(0.5, 1.0))
b2 = load("results/gates/BF2a.json")["rows"]; x = np.arange(len(b2)); w = 0.38
ax[2].bar(x - w / 2, [r["shared"] for r in b2], w, color=S1, label="shared board")
ax[2].bar(x + w / 2, [r["async"] for r in b2], w, color=S2, label="uneven views")
ax[2].set_xticks(x); ax[2].set_xticklabels([f"mean age {r['level']:g}" for r in b2], fontsize=7); ax[2].set_ylim(0, 1.05); ax[2].set_ylim(0, 1.3); ax[2].legend(fontsize=7, loc="upper right")
ax[2].set_title("shared vs uneven lag", loc="left", fontsize=9)
d2 = cap.num("bf2_diff_2", "results/gates/BF2a.json", ["rows", 1, "diff"], "{:+.2f}"); rho = cap.num("bf1b_rho", "results/gates/BF1b.json", ["rho"])
text = (f"Left: the coordinator rule on a robust cell holds as often under coarse, noisy and biased reports as on a perfect channel (BF1a). Middle: "
        f"for every rule with a coordinator of its own, the share of runs holding falls with the age of the information (BX9b; for the coordinator "
        f"cell ρ {rho}, BF1b); the emergent mosaic is untouched by delay shared across the team, which is why BX9b failed as sealed. Right: "
        f"where order emerges among the members, a late board everyone reads at once beats uneven private views of the same mean age "
        f"(difference {d2} at mean age 2; BF2a); for teams with a coordinator of their own it gives no advantage (6/6 cells, reported).")
cap.save(fig, text, "Errors of time, not errors of value")
