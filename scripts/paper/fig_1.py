"""Fig 1: the dilemma (schematic, no data)."""
import numpy as np
from common import S1, S2, S3, S4, INK2, Caption, plt

cap = Caption(1); rng = np.random.default_rng(3)
fig, ax = plt.subplots(1, 4, figsize=(7.4, 2.2))
pal = [S1, S2, S3, S4]
def ring(a, n, r, cols, cx=0, cy=0):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False); a.scatter(cx + r * np.cos(t), cy + r * np.sin(t), s=46, color=cols, edgecolor="white", zorder=3)
    return cx + r * np.cos(t), cy + r * np.sin(t)
x, y = ring(ax[0], 8, 1, [S1] * 8)
for i in range(8):
    for j in range(i + 1, 8):
        ax[0].plot([x[i], x[j]], [y[i], y[j]], color=INK2, lw=0.4, alpha=0.5)
ax[0].set_title("copies: cheap to\ncoordinate, narrow", fontsize=8.5)
ring(ax[1], 8, 1, [pal[i % 4] for i in range(8)]); ax[1].set_title("a mosaic: broad,\ncostly to coordinate", fontsize=8.5)
x, y = ring(ax[2], 8, 0.35, [S1] * 8)
for i in range(8):
    for j in range(i + 1, 8):
        ax[2].plot([x[i], x[j]], [y[i], y[j]], color=INK2, lw=0.4, alpha=0.5)
ax[2].set_title("peers: scale by\nmerging into copies", fontsize=8.5)
x, y = ring(ax[3], 8, 1, [pal[i % 4] for i in range(8)])
for i in range(8):
    ax[3].plot([0, x[i]], [0, y[i]], color=INK2, lw=0.8)
ax[3].scatter([0], [0], s=150, color="white", edgecolor=S1, linewidth=2, zorder=4)
ax[3].set_title("a coordinator: scale\nkeeping the differences", fontsize=8.5)
for a in ax:
    a.set_xlim(-1.4, 1.4); a.set_ylim(-1.4, 1.4); a.set_aspect("equal"); a.axis("off")
text = ("The copies-or-mosaic dilemma (schematic). Colour stands for a member's distinctive skill or pace. Copies coordinate cheaply but add no breadth; "
        "a mosaic has breadth but difference costs coordination; peer coupling scales by merging members into one block; a coordinator that keeps time "
        "lets the mosaic scale while its members stay different (Sections 4 and 5).")
cap.save(fig, text, "The dilemma this paper opens up")
