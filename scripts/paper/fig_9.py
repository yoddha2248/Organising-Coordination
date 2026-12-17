"""Fig 9: the staleness law (C13; BX6a-c)."""
from common import S1, S2, S3, INK2, Caption, load, plt

cap = Caption(9); cells = [c for c in load("results/studies/bridge/bx3/summary.json")["cells"] if c["N"] == 256]
ideal = {c["tempo"]: c["Kc_capped"] for c in cells if c["name"] == "ideal"}
pts = next(r for r in load("results/gates/BX6b.json")["rows_ii"] if r["N"] == 256)["points"]
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8), sharey=True)
h0 = [c for c in cells if c["semantics"] == "hold" and c["tempo"] == 0.0]
ax[0].plot([0.0] * len(h0), [c["Kc_capped"] / ideal[0.0] for c in h0], "o", color=INK2, label="tempo 0 (any age)")
for t, colr in ((0.5, S3), (1.0, S1)):
    p = [q for q in pts if q["tempo"] == t]
    ax[0].plot([q["x"] for q in p], [q["Kc"] / ideal[t] for q in p], "o", color=colr, label=f"tempo {t:g}")
ax[0].set_xlabel("tempo × age of the view"); ax[0].set_ylabel("threshold / ideal channel"); ax[0].legend(fontsize=8)
ax[0].set_title("acting on the last view: cost ∝ tempo × age", loc="left", fontsize=9)
import numpy as np
z = sorted([c for c in cells if c["semantics"] == "zero" and c["tempo"] == 0.5 and c["delta"] == 0.1], key=lambda c: c["q"])
f = np.linspace(0.3, 1.0, 50); ax[1].plot(f, 1 / f, color=INK2, lw=1, ls="--", label="1 / fidelity")
ax[1].plot([1.0], [1.0], "o", color=S2)
for c in z:
    capped = c["Kc"] is None
    ax[1].plot(1 - c["q"], c["Kc_capped"] / ideal[0.5], "^" if capped else "o", color=S2, mfc="white" if capped else S2,
               label=None if capped else ("act alone without news" if c["q"] == 0.25 else None))
    if capped:
        ax[1].annotate("no lock by K 4", (1 - c["q"], c["Kc_capped"] / ideal[0.5]), xytext=(6, -3), textcoords="offset points", fontsize=7, color=INK2)
ax[1].set_xlabel("fidelity (share of news delivered)"); ax[1].legend(fontsize=8)
ax[1].set_title("going silent: cost ∝ 1 / fidelity", loc="left", fontsize=9)
rho = cap.num("rho_hold_256", "results/gates/BX6b.json", ["rows_ii", {"N": 256}, "spearman"])
text = (f"Left: threshold under the hold semantics, relative to an ideal channel, against tempo × information age (N 256). At tempo 0 age costs "
        f"nothing; otherwise the cost ranks with tempo × age (Spearman {rho}, BX6b). Right: agents that act alone when news is missing pay in "
        "proportion to the news lost (BX6a). Holding beats going alone under loss (BX6c).")
cap.save(fig, text, "The staleness law")
