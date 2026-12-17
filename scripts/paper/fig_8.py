"""Fig 8: the coded coordinator's wall and throttle law (claim 12; BX10a, BX10b)."""
import numpy as np
from common import S1, S2, INK2, Caption, load, plt

cap = Caption(8)
rows = [r for r in load("results/studies/bridge/bx7/summary.json")["rows"] if r["m"] is not None and r["delta"] >= 0.05]
m = np.array([r["m"] for r in rows]); slip = np.array([r["slip"] for r in rows])
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8))
ax[0].scatter(m, slip, s=6, color=S1, alpha=0.35, edgecolor="none")
ax[0].axvspan(m.min() * 0.9, 1, color=S2, alpha=0.08, lw=0); ax[0].axvline(1, color=INK2, lw=0.8); ax[0].axvline(2, color=INK2, lw=0.8, ls="--")
ax[0].set_xscale("log"); ax[0].set_xlabel("margin m = R(K + G) / Δ"); ax[0].set_ylabel("team–centre slip")
ax[0].set_title("the wall: lock iff Δ < R(K + G)", loc="left", fontsize=9)
ok = [r for r in rows if r["m"] > 2]
ax[1].scatter([r["pred_pace"] for r in ok], [r["team_pace"] for r in ok], s=6, color=S1, alpha=0.4, edgecolor="none")
lo, hi = min(r["pred_pace"] for r in ok), max(r["pred_pace"] for r in ok); ax[1].plot([lo, hi], [lo, hi], color=INK2, lw=0.8)
ax[1].set_xlabel("predicted pace Ω − KΔ / (K + G)"); ax[1].set_ylabel("measured team pace")
ax[1].set_title("the throttle: obedience turns ignorance into lost pace", loc="left", fontsize=9)
fr = cap.num("bx10a_frac", "results/gates/BX10a.json", ["frac"], "{:.3f}"); n = cap.num("bx10a_n", "results/gates/BX10a.json", ["n"], "{:d}")
text = (f"Left: slip between a coded coordinator and its discrete workers against the closed-form margin m (cells with Δ ≥ 0.05). Below m = 1 "
        f"(shaded) the coordinator cannot hold the team; above m = 2 it holds. The inequality called {fr} of {n} classified conditions (BX10a). "
        "Right: where it holds, the team's pace follows Ω − KΔ/(K + G) (BX10b), so the more obedient the workers, the more pace is lost to what the "
        "coordinator has not learned.")
cap.save(fig, text, "The coded coordinator's wall and throttle")
