"""Fig 6: a coordinator federates (claims 6, 7; G4c, Z1, Z2)."""
import numpy as np
from common import S1, S2, INK2, SEQ, Caption, load, plt

cap = Caption(6)
rows = load("results/gates/G4c.json")["rows"]; D = sorted({r["delta"] for r in rows}); L = sorted({r["lam"] for r in rows})
M = np.array([[next(r for r in rows if r["delta"] == d and r["lam"] == l)["oci"] for l in L] for d in D])
fig, ax = plt.subplots(1, 2, figsize=(7.6, 2.9), gridspec_kw={"wspace": 0.55})
im = ax[0].imshow(M, cmap=SEQ, origin="lower", aspect="auto", vmin=0, vmax=0.6)
for i, d in enumerate(D):
    for j, l in enumerate(L):
        r = next(x for x in rows if x["delta"] == d and x["lam"] == l)
        ax[0].text(j, i, f"{r['locked']}/10", ha="center", va="center", fontsize=7, color="white" if M[i, j] > 0.35 else "#0b0b0b",
                   fontweight="bold" if r["pass"] else "normal")
ax[0].set_xticks(range(len(L))); ax[0].set_xticklabels([f"{l:g}" for l in L]); ax[0].set_yticks(range(len(D))); ax[0].set_yticklabels([f"{d:g}" for d in D])
ax[0].set_xlabel("coordinator coupling λ"); ax[0].set_ylabel("tempo spread between firms Δ"); ax[0].grid(False)
ax[0].set_title("offsets kept (shade), runs locked (text)", loc="left", fontsize=9); fig.colorbar(im, ax=ax[0], fraction=0.046, label="OCI")
z = load("results/gates/Z2.json")["rows"]; k = [x["kappa"] for x in z]; w = 0.35; x = np.arange(len(k))
ax[1].bar(x - w / 2, [r["top_oci"] for r in z], w, color=S1, label="top centre over firm centres")
ax[1].bar(x + w / 2, [r["peer_oci"] for r in z], w, color=S2, label="firm centres as peers")
ax[1].set_xticks(x); ax[1].set_xticklabels([f"κ {v:g}" for v in k]); ax[1].set_ylabel("offset index OCI"); ax[1].legend(fontsize=8)
ax[1].set_title("a top keeps identities; peers erase them", loc="left", fontsize=9)
d1 = cap.num("z2_diff_k1", "results/gates/Z2.json", ["rows", 0, "diff"]); yc = cap.num("z1_yc_k1", "results/gates/Z1.json", ["rows", 1, "yc_ratio"])
text = (f"Left: the rhythm-tracking coordinator locks firms of different tempos at their own offsets (G4c; bold = the cell passes its sealed "
        f"criterion). Right: with nested centres, a top keeps more of each firm's identity than peer links between the firm centres (OCI difference "
        f"{d1} at κ 1, Z2), at {yc} of the flat team's coordinated output (Z1).")
cap.save(fig, text, "A coordinator federates")
