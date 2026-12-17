"""Fig 5: peers scale only by merging; a star gets most of the output with one link per member (claim 5; G4 family, N63)."""
import numpy as np
from common import S1, S2, INK2, Caption, load, plt

cap = Caption(5)
cs = [c for f in ("results/p3/cells_0.json", "results/p3/cells_1.json") for c in load(f)["cells"]]
h = np.concatenate([c["hhi"] for c in cs]); r2 = np.concatenate([np.square(c["r"]) for c in cs])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 2.8))
ax[0].scatter(h, r2, s=4, color=S1, alpha=0.25, edgecolor="none")
rho = float(np.corrcoef(h, r2)[0, 1])
ax[0].set_xlabel("concentration of members into one block (HHI)"); ax[0].set_ylabel("coherent output per member ⟨r²⟩")
ax[0].set_title(f"coherence tracks concentration", loc="left", fontsize=9)
t = load("results/p3/summary.json")["table"]
for topo, col, lab in (("all_to_all", S2, "everyone linked to everyone"), ("star", S1, "star: one link per member")):
    rows = sorted([x for x in t if x["topo"] == topo], key=lambda x: x["K"])
    ax[1].plot([x["K"] for x in rows], [x["y_by_N"][-1] for x in rows], "-o", color=col, label=lab)
ax[1].set_xlabel("coupling K"); ax[1].set_ylabel("output at N 256"); ax[1].legend(fontsize=8)
ax[1].set_title("a star: most of the output, N − 1 links", loc="left", fontsize=9)
alpha_star = cap.num("alpha_star_K1", "results/p3/summary.json", ["table", 1, "alpha"])
text = (f"Left: across all {len(h):,} runs of the sealed P3.1 study (N 16 to 256), coherent output per member rises only with concentration into "
        f"one block (correlation {rho:.2f}; examined after the fact, not a gate). Peer federation never beat separate modules (G4n failed): gains "
        f"came only where modules merged. Right: a star, with N − 1 links, reaches most of all-to-all output and is already convex at K 1.0 "
        f"(α {alpha_star}), where all-to-all is still below the threshold.")
cap.save(fig, text, "Peers merge; a centre does not need to")
