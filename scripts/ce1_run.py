"""CE1 runner (sealed S15).
  python scripts/ce1_run.py run <part> <nparts>   # -> results/studies/centre/ce1/cells_<part>.json
  python scripts/ce1_run.py gates                 # -> results/gates/X1..X6.json; results/studies/centre/ce1/summary.json
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time

import numpy as np
from scipy.stats import spearmanr

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402
from mct import centre as ce, coordination as co  # noqa: E402

OUT = os.path.join(ROOT, "results/studies/centre/ce1")
TH = ["docs/studies/centre/PREREG_CE1.md", "docs/studies/centre/protocol_ce1.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def seeds(P):
    return list(range(P["seeds"][0], P["seeds"][1] + 1))


def G_of(P, reg):
    return reg["lam"] * P["substrate"]["K"] * (reg["n"] - 1) / 2


def arm_params(P, arm, reg):
    a = dict(P["arms"][arm])
    if a["K_I"] == "G":
        a["K_I"] = G_of(P, reg)
    return a


def eff_gain(P, arm, reg):
    v = P["effective_integral_gain_per_tu"][arm]
    if isinstance(v, str):
        return float(v.replace("G", "").strip() or 1.0) * G_of(P, reg)
    return float(v)


def schedule(spec):
    if spec == "none":
        return None
    if spec["kind"] == "step":
        return lambda t: spec["size"] if t >= spec["at"] else 0.0
    return lambda t: spec["size"] * min(max((t - spec["from"]) / (spec["to"] - spec["from"]), 0.0), 1.0)


def run_cell(P, regime, arm):
    sb = P["substrate"]; reg = P["regimes"][regime]; sd = seeds(P)
    o = ce.run(reg["n"], sb["K"], reg["lam"], sb["sigma"], reg["tempo"], sb["delta"], sd, arm_params(P, arm, reg), m=sb["m"],
               beta=sb["beta"], dt=sb["dt"], run_tu=sb["run_tu"], window=(0.0, sb["run_tu"]), record_tu=sb["record_tu"],
               tempo_schedule=schedule(reg["schedule"]))
    t = o["t"]; w = (t >= sb["lock_window"][0]) & (t <= sb["lock_window"][1])
    ms = [co.measures(o["Z"][w][:, i], reg["n"], sb["record_tu"], P["locked"]["freq_tol"], P["locked"]["plv_min"]) for i in range(len(sd))]
    psi = np.angle(o["Z"].sum(axis=2)); r = o["r"]
    imp = (o["w_h"] * r * np.abs(np.sin(o["c"] - psi)))[w].mean(axis=0)
    cu = o["c"][w]; rate = (cu[-1] - cu[0]) / (t[w][-1] - t[w][0])
    cell = {"regime": regime, "arm": arm, "locked": [m_["locked"] for m_ in ms], "oci": [m_["oci"] for m_ in ms],
            "y": [m_["y"] for m_ in ms], "yc": [m_["yc"] for m_ in ms], "imposition": [float(x) for x in imp],
            "centre_rate": [float(x) for x in rate]}
    if reg["schedule"] != "none":
        cell["r_dip"] = [float(x) for x in r[(t > 500) & (t <= 700)].min(axis=0)]
        cell["r_pre"] = [float(x) for x in r[(t > 400) & (t <= 500)].mean(axis=0)]
    return cell


def run(P, part, nparts):
    path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["regime"], c["arm"]) for c in done}
    keys = [(rg, a) for rg in P["regimes"] for a in P["arms"]]
    for i, key in enumerate(keys):
        if i % nparts != part or key in have:
            continue
        t0 = time.time(); c = run_cell(P, *key); c["wall_s"] = round(time.time() - t0, 1)
        done.append(c); save(path, {"cells": done})
        print(key, "locked", sum(c["locked"]), "oci %.2f imp %.3f" % (np.mean(c["oci"]), np.mean(c["imposition"])),
              ("dip %.2f" % np.mean(c["r_dip"])) if "r_dip" in c else "", c["wall_s"], flush=True)


def gates(P):
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    get = {(c["regime"], c["arm"]): c for c in cs}
    sd = seeds(P); ns = len(sd); B = P["bootstrap"]["draws"]; rng = np.random.default_rng(0)
    L, NL = P["locked"]["lock_seeds"], P["locked"]["nolock_seeds"]
    nl = lambda rg, a: int(sum(get[(rg, a)]["locked"]))
    base = {"commit": commit(), "protocol": "docs/studies/centre/PREREG_CE1.md (S15)"}
    gd = os.path.join(ROOT, "results/gates")

    def paired_ci(x, y):
        d = np.array(x) - np.array(y); bs = [d[rng.integers(0, ns, ns)].mean() for _ in range(B)]
        return float(d.mean()), [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]

    def dump(name, ok, summary, **kw):
        json.dump({"gate": name, "pass": bool(ok), **kw, **base, "summary": summary}, open(os.path.join(gd, f"{name}.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)

    # X1 validation
    x1 = P["X1"]; reg = P["regimes"]["stationary"]; sb = P["substrate"]; s3 = list(range(x1["hub_seeds"][0], x1["hub_seeds"][1] + 1))
    a = ce.run(reg["n"], sb["K"], reg["lam"], sb["sigma"], reg["tempo"], sb["delta"], s3, ce.HUB(), dt=x1["hub_dt"], run_tu=x1["hub_tu"], window=(0, x1["hub_tu"]))
    b = co.run("T2", reg["n"], sb["K"], reg["lam"], sb["sigma"], reg["tempo"], sb["delta"], s3, dt=x1["hub_dt"], run_tu=x1["hub_tu"], window=(0, x1["hub_tu"]))
    dh = float(np.abs(a["r"] - b["r"]).max())
    a = ce.run(reg["n"], sb["K"], reg["lam"], sb["sigma"], reg["tempo"], sb["delta"], s3, ce.RHYTHM(), run_tu=x1["vim_tu"], window=(0, x1["vim_tu"]))
    b = co.run("T3b", reg["n"], sb["K"], reg["lam"], sb["sigma"], reg["tempo"], sb["delta"], s3, run_tu=x1["vim_tu"], window=(0, x1["vim_tu"]))
    dv = float(np.abs(a["r"] - b["r"]).max())
    dump("X1", dh < x1["hub_tol"] and dv < x1["vim_tol"], f"hub member vs physical hub max |Δr| {dh:.2e}; Rhythm member vs T3b {dv:.1e}", hub_max_dr=dh, vim_max_dr=dv)

    # X2
    st = "stationary"
    lock_ok = {a_: nl(st, a_) for a_ in ("H", "H10", "HP", "HO", "VC", "V", "V10")}
    nolock = {a_: nl(st, a_) for a_ in ("P", "VL")}
    ho = {rg: (nl(rg, "HO"), nl(rg, "H")) for rg in P["regimes"]}
    ok2 = all(v >= L for v in lock_ok.values()) and all(v <= NL for v in nolock.values()) and all(abs(x - y) <= 1 for x, y in ho.values())
    dump("X2", ok2, f"stationary locked: {lock_ok}; no-memory/leaky: {nolock}; HO vs H by regime: {ho}", locks=lock_ok, nolock=nolock, ho_vs_h=ho)

    # X3
    x3 = P["X3"]; rows = []
    for rg, reg in P["regimes"].items():
        tempo = reg["tempo"] + (reg["schedule"]["size"] if reg["schedule"] != "none" else 0.0)
        for a_ in x3["leaky_arms"]:
            leak = P["arms"][a_]["leak"]; gain = eff_gain(P, a_, reg)
            possible = leak * tempo < gain
            k = nl(rg, a_); ref = nl(rg, x3["reference_arm"])
            agree = (abs(k - ref) <= x3["match_seeds"]) if possible else (k <= NL)
            rows.append({"regime": rg, "arm": a_, "predicted_possible": bool(possible), "locked": k, "ref_locked": ref, "agree": bool(agree)})
    frac = sum(r_["agree"] for r_ in rows) / len(rows)
    dump("X3", frac >= x3["min_frac"], f"closed form agrees in {sum(r_['agree'] for r_ in rows)} of {len(rows)} cells ({frac:.2f})", rows=rows, frac=frac)

    # X4
    x4 = P["X4"]; comps = []
    for lk in x4["leaky"]:
        for cr in x4["carriers"]:
            d, ci = paired_ci(get[(st, lk)]["imposition"], get[(st, cr)]["imposition"])
            comps.append({"a": lk, "b": cr, "diff": d, "ci": ci, "ok": ci[0] > 0})
    d, ci = paired_ci(get[(st, x4["ringing"])]["imposition"], get[(st, "H")]["imposition"])
    comps.append({"a": x4["ringing"], "b": "H", "diff": d, "ci": ci, "ok": ci[0] > 0})
    imp = {a_: float(np.mean(get[(st, a_)]["imposition"])) for a_ in P["arms"]}
    dump("X4", all(c_["ok"] for c_ in comps), "stationary imposition: " + ", ".join(f"{k} {v:.3f}" for k, v in imp.items()) + f"; {sum(c_['ok'] for c_ in comps)}/{len(comps)} comparisons hold", comps=comps, imposition=imp)

    # X5
    x5 = P["X5"]; reg = P["regimes"]["step"]
    dips = {a_: float(np.mean(get[("step", a_)]["r_dip"])) for a_ in x5["arms"]}
    gains = {a_: eff_gain(P, a_, reg) for a_ in x5["arms"]}
    rho = float(spearmanr([gains[a_] for a_ in x5["arms"]], [dips[a_] for a_ in x5["arms"]]).correlation)
    d, ci = paired_ci(get[("step", "H")]["r_dip"], get[("step", "V")]["r_dip"])
    dump("X5", rho >= x5["rho_min"] and ci[0] > 0, f"ρ(r dip, gain) = {rho:.2f}; dips " + ", ".join(f"{k} {v:.2f}" for k, v in dips.items()) + f"; H − V = {d:.2f} [{ci[0]:.2f}, {ci[1]:.2f}]",
         rho=rho, dips=dips, gains=gains, h_minus_v=d, ci=ci)

    # X6
    x6 = P["X6"]; rows6 = []; ok6 = True
    for rg in P["regimes"]:
        lk = [a_ for a_ in x6["memory_arms"] if nl(rg, a_) >= L]
        if len(lk) < 2:
            rows6.append({"regime": rg, "locked_arms": lk, "checked": False}); continue
        o = {a_: float(np.mean(get[(rg, a_)]["oci"])) for a_ in lk}; med = float(np.median(list(o.values())))
        good = all(abs(v - med) <= x6["tol"] for v in o.values()); ok6 = ok6 and good
        rows6.append({"regime": rg, "oci": o, "median": med, "ok": good, "checked": True})
    dump("X6", ok6, "; ".join(f"{r_['regime']}: " + (f"median {r_['median']:.2f}, spread {min(r_['oci'].values()):.2f}–{max(r_['oci'].values()):.2f}" if r_["checked"] else "fewer than 2 locked arms") for r_ in rows6), rows=rows6)

    save(os.path.join(OUT, "summary.json"), {"cells": [{"regime": c["regime"], "arm": c["arm"], "locked": int(sum(c["locked"])),
         "oci": float(np.mean(c["oci"])), "y": float(np.mean(c["y"])), "yc": float(np.mean(c["yc"])), "imposition": float(np.mean(c["imposition"])),
         "centre_rate": float(np.mean(c["centre_rate"])), "r_dip": float(np.mean(c["r_dip"])) if "r_dip" in c else None} for c in cs]})
    for g in ("X1", "X2", "X3", "X4", "X5", "X6"):
        d_ = json.load(open(os.path.join(gd, f"{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d_["pass"] else "FAIL", d_["summary"])


if __name__ == "__main__":
    P = verify_seal("S15", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
