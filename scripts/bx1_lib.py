"""BX.1 (D88): CE3 (Z1, Z3, Z4) and DM1 (M1, M4) re-asked under changes of scale and shape. Parameters are the sealed
CE3 (S17) and DM1 (S18) protocols; a condition overrides only what it names. Gate logic follows ce3_run.py and
dm1_run.py as sealed."""
from __future__ import annotations

import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import verify_seal  # noqa: E402
from mct import centre as ce  # noqa: E402
from mct import coordination as co  # noqa: E402
from mct import mosaic as mo  # noqa: E402
from mct import nested as ne  # noqa: E402

CE3 = verify_seal("S17", ["docs/studies/centre/PREREG_CE3.md", "docs/studies/centre/protocol_ce3.yaml"])
DM1 = verify_seal("S18", ["docs/studies/mosaic/PREREG_DM1.md", "docs/studies/mosaic/protocol_dm1.yaml"])

CE3_CONDITIONS = {
    "base": {}, "firms": {"m": 8, "n": 256}, "size": {"n": 1024}, "sparse": {"within": "sparse"}, "first_order": {"order": 1},
    "combined": {"m": 8, "n": 1024, "within": "sparse", "order": 1},
}
DM1_CONDITIONS = {"base": {}, "size": {"N": 1024}, "sparse": {"local": 8}, "first_order": {"order": 1}, "combined": {"N": 1024, "local": 8, "order": 1}}


def roles(name, m):
    """CE3's role sets, generalized to m firms with the same span (aligned/reversed 0 to ±0.9; quarter = 2πk/m)."""
    k = np.arange(m)
    return {"none": np.zeros(m), "aligned": 0.9 * k / (m - 1), "reversed": -0.9 * k / (m - 1), "quarter": 2 * np.pi * k / m}[name]


def ce3_cell(cond, mode, kappa, roleset, shock, seeds):
    sb, cc, c_ = dict(CE3["substrate"]), CE3["centres"], CE3["blockC"]
    o_ = CE3_CONDITIONS[cond]; n, m = o_.get("n", sb["n"]), o_.get("m", sb["m"]); lab = np.arange(n) % m
    opts = {k: o_[k] for k in ("within", "order") if k in o_}
    if mode == "flat":
        G = sb["lam"] * sb["K"] * (n - 1) / 2
        cen = {"sensing": "observe", "obs_tu": cc["obs_tu"], "K_P": cc["eta"], "K_I": cc["k_i"], "leak": 0.0,
               "body": {"M": cc["M"], "beta_c": cc["beta_c"], "gamma": cc["flat_gamma"] * G, "dw": 0.0}}
        arr = np.where(lab == c_["shock_firm"], c_["shock_size"], 0.0)
        sched = (lambda t: arr if t >= c_["shock_at"] else 0.0) if shock else None
        o = ce.run(n, sb["K"], sb["lam"], sb["sigma"], sb["tempo"], sb["delta"], seeds, cen, m=m, beta=sb["beta"], dt=sb["dt"],
                   run_tu=sb["run_tu"], window=(0.0, sb["run_tu"]), record_tu=sb["record_tu"], tempo_schedule=sched, **opts)
    else:
        arr = np.zeros(m); arr[c_["shock_firm"]] = c_["shock_size"]
        tf = (lambda t: arr if t >= c_["shock_at"] else np.zeros(m)) if shock else None
        o = ne.run(n, sb["K"], sb["lam"], sb["sigma"], sb["tempo"], sb["delta"], seeds, mode=mode,
                   kappa=kappa * (n / m) * sb["lam"] * sb["K"] * (n - 1) / 2 / n, roles=roles(roleset, m), m=m, beta=sb["beta"],
                   dt=sb["dt"], run_tu=sb["run_tu"], window=(0.0, sb["run_tu"]), record_tu=sb["record_tu"], M=cc["M"], beta_c=cc["beta_c"],
                   gamma_f=cc["gamma_f"], gamma_T=cc["gamma_T"], eta=cc["eta"], k_i=cc["k_i"], obs_tu=cc["obs_tu"], tempo_fn=tf, **opts)
    t = o["t"]; w = CE3["windows"]["main"]; mk = (t >= w[0]) & (t <= w[1]); Z = o["Z"][mk]; L = CE3["locked"]
    ms = [co.measures(Z[:, i], n, sb["record_tu"], L["freq_tol"], L["plv_min"]) for i in range(len(seeds))]
    out = {"cond": cond, "mode": mode, "kappa": kappa, "roles": roleset, "shock": shock, "n": n, "m": m,
           "locked": [bool(x["locked"]) for x in ms], "oci": [x["oci"] for x in ms], "yc": [x["yc"] for x in ms],
           "offsets": [x["offsets"] for x in ms], "firm_freq": [x["firm_freq"] for x in ms]}
    if shock:
        k = (m - 1) * (n // m)
        out["others_locked"] = [bool(co.measures(Z[:, i, 1:], k, sb["record_tu"], L["freq_tol"], L["plv_min"])["locked"]) for i in range(len(seeds))]
    return out


def ce3_cells():
    """(mode, kappa, roles, shock) per condition: block A (flat, top κ 1, 2, 4), block B (κ 1, 2, 4 × aligned, reversed,
    quarter; 'none' is block A's top), block C (shocked flat, top κ 1, top κ 2)."""
    cells = [("flat", 0.0, "none", False)] + [("top", k, "none", False) for k in (1.0, 2.0, 4.0)]
    cells += [("top", k, r, False) for k in (1.0, 2.0, 4.0) for r in ("aligned", "reversed", "quarter")]
    cells += [("flat", 0.0, "none", True), ("top", 1.0, "none", True), ("top", 2.0, "none", True)]
    return cells


def boot(x, B=2000, rng=None):
    x = np.asarray(x, float); rng = rng or np.random.default_rng(0)
    bs = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(B)]
    return float(x.mean()), [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]


def ce3_gates(get, ns):
    """Z1, Z3, Z4 exactly as ce3_run.gates states them. get[(mode, kappa, roles, shock)] -> cell."""
    MIN = int(np.ceil(0.8 * ns)); rng = np.random.default_rng(0); nl = lambda c: int(sum(c["locked"]))
    flat = get[("flat", 0.0, "none", False)]
    z1 = []
    for kp in (1.0, 2.0, 4.0):
        c = get[("top", kp, "none", False)]; d, ci = boot(np.array(c["oci"]) - np.array(flat["oci"]), rng=rng)
        ratio = float(np.mean(c["yc"]) / np.mean(flat["yc"]))
        z1.append({"kappa": kp, "locked": nl(c), "oci": float(np.mean(c["oci"])), "diff": d, "ci": ci, "yc_ratio": ratio,
                   "ok": nl(c) >= MIN and ci[0] > 0 and ratio >= CE3["Z1"]["yc_ratio_min"]})
    prec = []
    for kp in CE3["Z3"]["kappas"]:
        for rs in CE3["Z3"]["precision_sets"]:
            a, b = get[("top", kp, rs, False)], get[("top", kp, "none", False)]; m = len(a["offsets"][0])
            assigned = roles(rs, m) - roles(rs, m)[0]; errs = []
            for i in range(ns):
                if a["locked"][i] and b["locked"][i]:
                    for f in range(1, m):
                        shift = np.angle(np.exp(1j * (a["offsets"][i][f] - b["offsets"][i][f])))
                        errs.append(abs(float(np.angle(np.exp(1j * (shift - assigned[f]))))))
            med = float(np.median(errs)) if errs else None
            prec.append({"kappa": kp, "roles": rs, "n_pairs": len(errs) // max(m - 1, 1), "median_err": med,
                         "ok": med is not None and med <= CE3["Z3"]["max_median_err"]})
    outp = []
    for kp in (1.0, 2.0, 4.0):
        y0 = np.mean(get[("top", kp, "none", False)]["yc"])
        for rs in ("aligned", "reversed", "quarter"):
            r_ = float(np.mean(get[("top", kp, rs, False)]["yc"]) / y0)
            outp.append({"kappa": kp, "roles": rs, "yc_ratio": r_, "ok": abs(r_ - 1) <= CE3["Z3"]["yc_tol"]})
    rows4 = []
    for md, kp in (("flat", 0.0), ("top", 1.0), ("top", 2.0)):
        s_ = get[(md, kp, "none", True)]; b_ = get[(md, kp, "none", False)]
        cont = np.mean(np.array(s_["firm_freq"])[:, 1:], axis=1) - np.mean(np.array(b_["firm_freq"])[:, 1:], axis=1)
        rows4.append({"mode": md, "kappa": kp, "others_locked": int(sum(s_["others_locked"])), "contagion": cont.tolist(), "mean": float(cont.mean())})
    fc = np.array(rows4[0]["contagion"]); comps = []
    for r in rows4[1:]:
        d, ci = boot(np.array(r["contagion"]) - fc, rng=rng); comps.append({"kappa": r["kappa"], "diff": d, "ci": ci, "ok": ci[1] < 0})
    return {"Z1": {"pass": any(r["ok"] for r in z1), "rows": z1},
            "Z3": {"pass": all(p["ok"] for p in prec) and all(o["ok"] for o in outp), "precision": prec, "output": outp},
            "Z4": {"pass": all(r["others_locked"] >= MIN for r in rows4) and all(c["ok"] for c in comps),
                   "rows": [{k: v for k, v in r.items() if k != "contagion"} for r in rows4], "comps": comps}}


def dm1_cell(cond, kind, centre, s, b, tau, D, seeds):
    sb, tp = DM1["substrate"], DM1["two_part"]; o_ = DM1_CONDITIONS[cond]; N = o_.get("N", 256)
    opts = {k: o_[k] for k in ("order", "local") if k in o_}
    if centre != "centroid":
        opts.pop("local", None)                                  # the two-part centre is one body; 'local' changes the centroid only
    o = mo.run(kind, N, seeds, K=sb["K"], s=s, b=b, tau=tau, D=D, tempo=sb["tempo"], centre=centre, dt=sb["dt"], run_tu=400.0,
               record_every=sb["record_every"], M=tp["M"], beta_c=tp["beta_c"], gamma=tp["gamma"], eta=tp["eta"], k_i=tp["k_i"],
               obs_tu=tp["obs_tu"], **opts)
    st = mo.structure(o, tuple(sb["structure_window"]), N)
    return {"cond": cond, "kind": kind, "centre": centre, "s": s, "b": b, "tau": tau, "D": D, "N": N,
            "locked": [float(x) for x in st["locked"]], "rms": [float(x) for x in st["rms"]], "r": [float(x) for x in st["r"]]}


def dm1_cells():
    cells = [("frozen", "centroid", s, 0.0, 0.0, D) for D in DM1["swing"]["D"] for s in DM1["frozen"]["s"]]
    cells += [("swing", "centroid", 0.0, b, tau, D) for D in DM1["swing"]["D"] for b in DM1["swing"]["b"] for tau in DM1["swing"]["tau"]]
    cells += [("frozen", c, 1.2, 0.0, 0.0, D) for c in ("centroid", "two_part") for D in DM1["M4"]["D"]]
    return list(dict.fromkeys(cells))


def dm1_gates(get):
    """M1 at every D, M4 as sealed. get[(kind, centre, s, b, tau, D)] -> cell."""
    lk = DM1["structured"]["locked_min"]; rows = []
    for D in DM1["swing"]["D"]:
        held = lambda kind, keys: max([float(np.mean(get[k]["rms"])) for k in keys if float(np.mean(get[k]["locked"])) >= lk], default=0.0)
        fz = [("frozen", "centroid", s, 0.0, 0.0, D) for s in DM1["frozen"]["s"]]
        sw = [("swing", "centroid", 0.0, b, tau, D) for b in DM1["swing"]["b"] for tau in DM1["swing"]["tau"]]
        hs, hf = held("swing", sw), held("frozen", fz)
        rows.append({"D": D, "swing_held": hs, "frozen_held": hf, "ok": hs > hf})
    m4 = []
    for D in DM1["M4"]["D"]:
        tp = float(np.mean(get[("frozen", "two_part", 1.2, 0.0, 0.0, D)]["locked"])); cd = float(np.mean(get[("frozen", "centroid", 1.2, 0.0, 0.0, D)]["locked"]))
        m4.append({"D": D, "two_part": tp, "centroid": cd, "ok": tp >= DM1["M4"]["two_part_locked_min"] and cd <= DM1["M4"]["centroid_locked_max"]})
    return {"M1": {"pass": all(r["ok"] for r in rows), "rows": rows}, "M4": {"pass": all(r["ok"] for r in m4), "rows": m4}}
