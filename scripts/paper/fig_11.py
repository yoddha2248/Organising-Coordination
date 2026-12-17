"""Fig 11: freshness against precision at an equal information budget (C16; BF5a, BF5b)."""
from common import S1, S2, S3, INK2, Caption, load, plt

cap = Caption(11); rows = load("results/gates/BF5a.json")["rows"]
import yaml, os
from common import ROOT
# the sealed BF protocol (S28): docs/studies/ra/ in the repository, docs/prereg/ in the public export
_bf = next(p for p in (os.path.join(ROOT, "docs/studies/ra/protocol_bf.yaml"), os.path.join(ROOT, "docs/prereg/protocol_bf.yaml")) if os.path.exists(p))
B = yaml.safe_load(open(_bf, encoding="utf-8"))["BF5"]["budgets"]
names = {"G4c_robust": "coordinator (G4c)", "X3": "hub (X3)", "Z1": "top of a nest (Z1)"}; cols = {"G4c_robust": S1, "X3": S2, "Z1": S3}
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.7), sharey=True)
for i, bud in enumerate(("4", "2")):
    arms = B[int(bud)]
    for r in rows:
        if str(r["budget"]) == bud:
            ax[i].plot([a[0] for a in arms], r["scores"], "-o", color=cols[r["rule"]], label=names[r["rule"]])
    ax[i].set_xscale("log", base=2); ax[i].set_xticks([a[0] for a in arms]); ax[i].set_xticklabels([f"{a[0]:g} tu\n{a[1]} lv" for a in arms], fontsize=7)
    ax[i].set_title(f"{bud} bits per time unit", loc="left", fontsize=9); ax[i].set_xlabel("report interval and resolution")
ax[0].set_ylabel("share of runs holding"); ax[0].legend(fontsize=7, loc="lower left")
ax[1].annotate("2 levels per cycle:\ntoo coarse to steer", xy=(0.5, 0.15), xytext=(0.75, 0.45), fontsize=7, color=INK2, arrowprops={"arrowstyle": "->", "color": INK2})
x3 = cap.num("x3_b2_first", "results/gates/BF5a.json", ["rows", 4, "scores", 0])
text = (f"Holding score against report interval at a fixed budget of bits (BF5; 20 seeds per arm). Frequent coarse reports beat rare precise ones "
        f"in all three rules at 4 bits per time unit and two of three at 2 (BF5b). The exception marks a floor: at 2 levels per cycle the hub "
        f"holds in only {x3} of runs (BF5a failed on this row).")
cap.save(fig, text, "Freshness beats precision, down to a floor")
