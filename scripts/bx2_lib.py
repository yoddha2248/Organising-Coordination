"""BX.2 (D88), DM2: can a centre keep the swinging mosaic balanced by reading its two places as roles? And does a
multistable team return to a structured state after a full scramble? Substrate and centre parameters are DM1's (S18)."""
from __future__ import annotations

import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import verify_seal  # noqa: E402
from mct import mosaic as mo  # noqa: E402

DM1 = verify_seal("S18", ["docs/studies/mosaic/PREREG_DM1.md", "docs/studies/mosaic/protocol_dm1.yaml"])
# The pilot (N119) found that the two-part centre tips the swinging mosaic because the team must push a centre whose
# friction it pays: drag ratio rho = beta_c * tempo / (gamma * K) (gamma in units of K; DM1: 1 * 1 / (0.5 * 2) = 1).
# Arms vary rho by three routes (anchor stiffness gamma, centre friction beta_c, team tempo), so the law can be tested
# for collapse. Readings that do not change the drag (axis, nearest place, assigned role) were tried and did not help.
ARMS = {
    "centroid": dict(centre="centroid"),
    "two_part": dict(centre="two_part"),                            # DM1: rho 1
    "gamma1": dict(centre="two_part", gamma=1.0),                   # rho 0.5
    "gamma2": dict(centre="two_part", gamma=2.0),                   # rho 0.25
    "gamma4": dict(centre="two_part", gamma=4.0),                   # rho 0.125
    "beta0.25": dict(centre="two_part", beta_c=0.25),               # rho 0.25 (friction route)
    "beta0": dict(centre="two_part", beta_c=0.0),                   # rho 0
    "tempo0.5": dict(centre="two_part", tempo=0.5),                 # rho 0.5 (tempo route)
    "tempo2": dict(centre="two_part", tempo=2.0),                   # rho 2
}
PILOT_ONLY = {"axis": dict(centre="two_part", reading="axis"), "nearest": dict(centre="two_part", reading="nearest"),
              "two_place": dict(centre="two_part", reading="roles")}


def rho(arm):
    a = ARMS[arm]
    if a["centre"] == "centroid":
        return None
    K = DM1["substrate"]["K"]; tp = DM1["two_part"]
    return a.get("beta_c", tp["beta_c"]) * a.get("tempo", DM1["substrate"]["tempo"]) / (a.get("gamma", tp["gamma"]) * K)


def balance(o, window):
    """Share of members on the positive side of the centre (phi > 0), averaged over the window, per seed. A balanced
    two-place mosaic with random preferred sides sits at 0.5; a tipped one moves towards 0 or 1."""
    t = o["t"]; m = (t >= window[0]) & (t <= window[1])
    return (o["phi"][m] > 0).mean(axis=(0, 2))


def place_fraction(phi, b, tol=0.5):
    """Share of members within tol rad of either place +-arccos(1/b) (the two-place structure), per record and seed."""
    al = np.arccos(1.0 / b)
    return (np.minimum(np.abs(phi - al), np.abs(phi + al)) < tol).mean(axis=-1)


def return_time(o, kick_at, b, win_tu=50.0, step_tu=5.0, locked_min=0.9, frac=0.9, pre=(300.0, 400.0)):
    """Return to structure (BX5): the first time after the kick at which, over the next win_tu, (i) at least locked_min of
    members make no net 2π slip relative to the centre and (ii) the share of members near one of the two places is at
    least frac x its pre-kick mean. Any arrangement of sides counts. NaN if it never does within the record."""
    t = o["t"]; phi = o["phi"]; dt_rec = t[1] - t[0]
    k = int(round(win_tu / dt_rec)); st = max(int(round(step_tu / dt_rec)), 1)
    pf = place_fraction(phi, b)                                   # (T, S)
    base = pf[(t >= pre[0]) & (t < pre[1])].mean(axis=0)
    idx0 = int(np.searchsorted(t, kick_at + 1e-9))
    out = []
    for j in range(phi.shape[1]):
        res = np.nan
        for i in range(idx0, len(t) - k, st):
            seg = np.unwrap(phi[i:i + k + 1, j], axis=0)
            if (np.abs(seg[-1] - seg[0]) < np.pi).mean() >= locked_min and pf[i:i + k + 1, j].mean() >= frac * base[j]:
                res = float(t[i] - kick_at); break
        out.append(res)
    return np.array(out)


def cell(arm, b, D, N, seeds, tau=0.1, run_tu=700.0, kick_at=400.0, struct_window=(200.0, 400.0), kind="swing", s=0.0):
    sb, tp = DM1["substrate"], DM1["two_part"]
    kw = dict(K=sb["K"], tempo=sb["tempo"], M=tp["M"], beta_c=tp["beta_c"], gamma=tp["gamma"], eta=tp["eta"], k_i=tp["k_i"], obs_tu=tp["obs_tu"])
    kw.update({**ARMS, **PILOT_ONLY}[arm])
    o = mo.run(kind, N, seeds, b=b, tau=tau, D=D, s=s, dt=sb["dt"], run_tu=run_tu, record_every=sb["record_every"],
               kick_at=kick_at, kick=sb["kick"], **kw)
    st = mo.structure(o, struct_window, N)
    post = (kick_at + 150.0, run_tu)
    st2 = mo.structure(o, post, N)
    return {"arm": arm, "kind": kind, "s": s, "rho": rho(arm) if arm in ARMS else None, "b": b, "D": D, "N": N, "tau": tau,
            "balance": [float(x) for x in balance(o, struct_window)], "locked": [float(x) for x in st["locked"]],
            "r": [float(x) for x in st["r"]], "preferred": [float(x) for x in st["preferred"]],
            "balance_after": [float(x) for x in balance(o, post)], "locked_after": [float(x) for x in st2["locked"]],
            "place_fraction": [float(x) for x in place_fraction(o["phi"][(o["t"] >= struct_window[0]) & (o["t"] <= struct_window[1])], b).mean(axis=0)] if kind == "swing" else None,
            "return_time": [None if not np.isfinite(x) else float(x) for x in return_time(o, kick_at, b)] if kind == "swing" else None}
