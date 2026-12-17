"""Fig 7: a mosaic of held preferences, and the body-and-reflection coordinator (claim 8; M1, M4)."""
import numpy as np
from common import S1, S2, INK2, Caption, load, plt

cap = Caption(7)
m1 = load("results/gates/M1.json")["rows"]; m4 = load("results/gates/M4.json")["rows"]
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.7))
lab = [f"N {r['N']}\nD {r['D']:g}" for r in m1]; x = np.arange(len(m1)); w = 0.38
ax[0].bar(x - w / 2, [r["swing_held"] for r in m1], w, color=S1, label="held as a preferred side")
ax[0].bar(x + w / 2, [r["frozen_held"] for r in m1], w, color=S2, label="fixed setting")
ax[0].set_xticks(x); ax[0].set_xticklabels(lab, fontsize=7); ax[0].set_ylabel("difference held at lock ≥ 0.9 (rad)"); ax[0].set_ylim(0, 1.75); ax[0].legend(fontsize=8, loc="upper left")
ax[0].set_title("difference held twice over", loc="left", fontsize=9)
lab4 = [f"N {r['N']}\nD {r['D']:g}" for r in m4]; x4 = np.arange(len(m4))
ax[1].bar(x4 - w / 2, [r["two_part_locked"] for r in m4], w, color=S1, label="body-and-reflection coordinator")
ax[1].bar(x4 + w / 2, [r["centroid_locked"] for r in m4], w, color=S2, label="centre = average of members")
ax[1].set_xticks(x4); ax[1].set_xticklabels(lab4, fontsize=7); ax[1].set_ylabel("share of members locked"); ax[1].set_ylim(0, 1.2); ax[1].legend(fontsize=8, loc="upper left")
ax[1].set_title("the frozen mosaic's cliff removed", loc="left", fontsize=9)
s = cap.num("m1_swing", "results/gates/M1.json", ["rows", 0, "swing_held"]); f = cap.num("m1_frozen", "results/gates/M1.json", ["rows", 0, "frozen_held"])
t = cap.num("m4_two", "results/gates/M4.json", ["rows", 0, "two_part_locked"]); c = cap.num("m4_cen", "results/gates/M4.json", ["rows", 0, "centroid_locked"])
text = (f"Left: members that hold their difference as a preferred side they can still leave keep about twice the difference locked as members "
        f"with a fixed setting ({s} against {f} rad at N 128, D 0.05; M1, every cell). Right: for a frozen mosaic, a coordinator with a body and "
        f"a reflection keeps {t} of members locked where a centre that is the average of the members keeps {c} (M4). The recovery instrument "
        "(V) failed narrowly and is reported descriptively (Section 5).")
cap.save(fig, text, "A mosaic of held preferences")
