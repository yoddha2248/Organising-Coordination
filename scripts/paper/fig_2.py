"""Fig 2: the coordination exponent jumps across the threshold, with hysteresis (C1; G1, P1)."""
import numpy as np
from common import S1, S2, INK2, Caption, load, plt

cap = Caption(2)
g = load("results/gates/G1.json"); rows = g["rows"]
K = [r["K"] for r in rows]; a = [r["alpha"] for r in rows]; lo = [r["ci"][0] for r in rows]; hi = [r["ci"][1] for r in rows]
h = load("results/p1/hysteresis.json")["runs"]
Kh = np.array(h[0]["K"]); up = np.mean([r["r_up"] for r in h], axis=0); dn = np.mean([r["r_down"] for r in h], axis=0)
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.7))
ax[0].fill_between(K, lo, hi, color=S1, alpha=0.18, lw=0); ax[0].plot(K, a, "-o", color=S1)
ax[0].axhline(0, color=INK2, lw=0.8); ax[0].set_xlabel("coupling K"); ax[0].set_ylabel("coordination exponent α")
ax[0].set_title("α jumps between K 1.0 and 1.5", loc="left", fontsize=9)
ax[1].plot(Kh, up, color=S1, label="coupling raised"); ax[1].plot(Kh, dn, color=S2, label="coupling lowered")
ax[1].set_xlabel("coupling K"); ax[1].set_ylabel("order parameter r"); ax[1].legend(loc="lower right")
ax[1].set_title("crossing back is not the mirror", loc="left", fontsize=9)
a10 = cap.num("alpha_K1.0", "results/gates/G1.json", ["rows", {"K": 1.0}, "alpha"]); a15 = cap.num("alpha_K1.5", "results/gates/G1.json", ["rows", {"K": 1.5}, "alpha"])
text = (f"The coordination exponent α (left; 95% bootstrap CI) is small up to K 1.0 (α {a10} there, CI including 0) and {a15} at K 1.5, the "
        f"jump the threshold claim rests on (G1). Right: mean order parameter over {len(h)} runs as coupling is raised and lowered; the loop "
        "near the threshold is the hysteresis. The surrogate control (G1r) failed for a design reason and is not used here (Section 3).")
cap.save(fig, text, "The coordination threshold, with hysteresis")
