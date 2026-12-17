"""Fig 3: early warning (C2; G2eF)."""
from common import S1, S2, INK2, Caption, load, plt

cap = Caption(3); g = load("results/gates/G2eF.json"); Kc = g["K_c"]
x = [k / Kc for k in g["K"]]; b0c, b0t = g["chi"][0], g["tau"][0]
fig, ax = plt.subplots(figsize=(3.6, 2.7))
ax.plot(x, [c / b0c for c in g["chi"]], "-o", color=S1, label="variance of output (χ)")
ax.plot(x, [t / b0t for t in g["tau"]], "-s", color=S2, label="decorrelation time (τ)")
ax.axvline(0.79, color=INK2, lw=0.8, ls="--"); ax.axvline(1.0, color=INK2, lw=0.8)
ax.axhline(2.0, color=INK2, lw=0.6, ls=":")
ax.set_xlabel("coupling / threshold (K / K_c)"); ax.set_ylabel("multiple of uncoupled baseline"); ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=8)
rc = cap.num("chi_early", "results/gates/G2eF.json", ["checks", "chi", "early_ratio"]); rt = cap.num("tau_early", "results/gates/G2eF.json", ["checks", "tau", "early_ratio"])
ke = cap.num("early_K", "results/gates/G2eF.json", ["checks", "chi", "early_K"], "{:.2f}")
text = (f"Variance of team output and its decorrelation time, as multiples of their uncoupled values, against K/K_c (20 fresh seeds, G2eF). "
        f"At K {ke} (0.79 K_c, dashed) they are already {rc}× and {rt}× baseline; both peak just below the threshold (solid) and fall above it.")
cap.save(fig, text, "The threshold is announced before it arrives")
