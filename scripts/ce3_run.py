"""CE3 runner (sealed S17): nested centres and assigned roles.
  python scripts/ce3_run.py run <part> <nparts>   # -> results/studies/centre/ce3/cells_<part>.json
  python scripts/ce3_run.py gates                 # -> results/gates/Z1..Z5.json; results/studies/centre/ce3/summary.json
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402
from mct import centre as ce, coordination as co, nested as ne  # noqa: E402

OUT = os.path.join(ROOT, "results/studies/centre/ce3")
TH = ["docs/studies/centre/PREREG_CE3.md", "docs/studies/centre/protocol_ce3.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def seeds(P):
    return list(range(P["seeds"][0], P["seeds"][1] + 1))


def check_keys(P):
    def walk(d, path=""):
        if isinstance(d, dict):
            for k, v in d.items():
                if not isinstance(k, str):
                    sys.exit(f"protocol key {k!r} at {path} did not load as a string")
                walk(v, path + "/" + k)
    walk(P)


def cell_list(P):
    cells = [("A", "flat", 0.0, "none", 0.0, False), ("A", "separate", 0.0, "none", 0.0, False)]
    for md in P["blockA"]["modes"]:
        for kp in P["blockA"]["kappas"]:
            cells.append(("A", md, kp, "none", 0.0, False))
    for kp in P["blockB"]["kappas"]:
        for rs in P["blockB"]["role_sets"]:
            cells.append(("B", "top", kp, rs, 0.0, False))
    for md, kp in P["blockC"]["arms"]:
        cells.append(("C", md, kp, "none", 0.0, True))
    for tg in P["blockD"]["targets"]:
        cells.append(("D", "flat", 0.0, "none", tg, False))
        for kp in P["blockD"]["top_kappas"]:
            cells.append(("D", "top", kp, "none", tg, False))
    return cells


def agenda_fn(P, target):
    d = P["blockD"]
    if not target:
        return None

    def f(t):
        if t < d["ramp_start"] or t >= d["hold_end"]:
            return 0.0
        return target * min((t - d["ramp_start"]) / (d["ramp_end"] - d["ramp_start"]), 1.0)
    return f


def run_cell(P, block, mode, kappa, roleset, target, shock):
    sb, cc = P["substrate"], P["centres"]; sd = seeds(P); n, m = sb["n"], sb["m"]; lab = np.arange(n) % m
    c_ = P["blockC"]
    if mode == "flat":
        G = sb["lam"] * sb["K"] * (n - 1) / 2
        cen = {"sensing": "observe", "obs_tu": cc["obs_tu"], "K_P": cc["eta"], "K_I": cc["k_i"], "leak": 0.0,
               "body": {"M": cc["M"], "beta_c": cc["beta_c"], "gamma": cc["flat_gamma"] * G, "dw": 0.0, "dw_fn": agenda_fn(P, target)}}
        arr = np.where(lab == c_["shock_firm"], c_["shock_size"], 0.0)
        sched = (lambda t: arr if t >= c_["shock_at"] else 0.0) if shock else None
        o = ce.run(n, sb["K"], sb["lam"], sb["sigma"], sb["tempo"], sb["delta"], sd, cen, m=m, beta=sb["beta"], dt=sb["dt"],
                   run_tu=sb["run_tu"], window=(0.0, sb["run_tu"]), record_tu=sb["record_tu"], tempo_schedule=sched)
    else:
        arr = np.zeros(m); arr[c_["shock_firm"]] = c_["shock_size"]
        tf = (lambda t: arr if t >= c_["shock_at"] else np.zeros(m)) if shock else None
        o = ne.run(n, sb["K"], sb["lam"], sb["sigma"], sb["tempo"], sb["delta"], sd, mode=mode, kappa=kappa * (n / m) * sb["lam"] * sb["K"] * (n - 1) / 2 / n,
                   roles=P["roles"][roleset], m=m, beta=sb["beta"], dt=sb["dt"], run_tu=sb["run_tu"], window=(0.0, sb["run_tu"]),
                   record_tu=sb["record_tu"], M=cc["M"], beta_c=cc["beta_c"], gamma_f=cc["gamma_f"], gamma_T=cc["gamma_T"],
                   eta=cc["eta"], k_i=cc["k_i"], obs_tu=cc["obs_tu"], tempo_fn=tf, dw_top_fn=agenda_fn(P, target))
    t = o["t"]; w = P["windows"]["hold" if block == "D" else "main"]; mk = (t >= w[0]) & (t <= w[1])
    Z = o["Z"][mk]; rec = sb["record_tu"]; L = P["locked"]
    ms = [co.measures(Z[:, i], n, rec, L["freq_tol"], L["plv_min"]) for i in range(len(sd))]
    psi = np.unwrap(np.angle(Z.sum(axis=2)), axis=0)
    cell = {"block": block, "mode": mode, "kappa": kappa, "roles": roleset, "target": target, "shock": shock,
            "locked": [x["locked"] for x in ms], "oci": [x["oci"] for x in ms], "y": [x["y"] for x in ms], "yc": [x["yc"] for x in ms],
            "offsets": [x["offsets"] for x in ms], "firm_freq": [x["firm_freq"] for x in ms],
            "within": [float(v) for v in (np.abs(Z) / (n // m)).mean(axis=(0, 2))],
            "team_rate": [float(v) for v in (psi[-1] - psi[0]) / (t[mk][-1] - t[mk][0])]}
    if shock:
        ms3 = [co.measures(Z[:, i, 1:], 3 * (n // m), rec, L["freq_tol"], L["plv_min"]) for i in range(len(sd))]
        cell["others_locked"] = [x["locked"] for x in ms3]
    return cell


def run(P, part, nparts):
    path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["block"], c["mode"], c["kappa"], c["roles"], c["target"], c["shock"]) for c in done}
    for i, key in enumerate(cell_list(P)):
        if i % nparts != part or key in have:
            continue
        t0 = time.time(); c = run_cell(P, *key); c["wall_s"] = round(time.time() - t0, 1)
        done.append(c); save(path, {"cells": done})
        print(key, "locked", sum(c["locked"]), "oci %.2f yc %.1f within %.3f rate %.3f" % (np.mean(c["oci"]), np.mean(c["yc"]), np.mean(c["within"]), np.mean(c["team_rate"])),
              ("others %d" % sum(c["others_locked"])) if shock_flag(c) else "", c["wall_s"], flush=True)


def shock_flag(c):
    return c.get("shock") and "others_locked" in c


def gates(P):
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    get = {(c["block"], c["mode"], c["kappa"], c["roles"], c["target"], c["shock"]): c for c in cs}
    sd = seeds(P); ns = len(sd); B = P["bootstrap"]["draws"]; rng = np.random.default_rng(0)
    MIN, LOST = P["locked"]["min_seeds"], P["locked"]["lost_max"]
    base = {"commit": commit(), "protocol": "docs/studies/centre/PREREG_CE3.md (S17)"}
    gd = os.path.join(ROOT, "results/gates")
    nl = lambda c: int(sum(c["locked"]))

    def ci(x):
        x = np.asarray(x, float); bs = [x[rng.integers(0, ns, ns)].mean() for _ in range(B)]
        return float(x.mean()), [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]

    def dump(name, ok, summary, **kw):
        json.dump({"gate": name, "pass": bool(ok), **kw, **base, "summary": summary}, open(os.path.join(gd, f"{name}.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)

    A = lambda md, kp: get[("A", md, kp, "none", 0.0, False)]
    flatA = A("flat", 0.0)
    # Z1
    rows = []
    for kp in P["blockA"]["kappas"]:
        c = A("top", kp); d, cint = ci(np.array(c["oci"]) - np.array(flatA["oci"]))
        ratio = float(np.mean(c["yc"]) / np.mean(flatA["yc"]))
        rows.append({"kappa": kp, "locked": nl(c), "oci": float(np.mean(c["oci"])), "oci_minus_flat": d, "ci": cint, "yc_ratio": ratio,
                     "ok": nl(c) >= MIN and cint[0] > 0 and ratio >= P["Z1"]["yc_ratio_min"]})
    dump("Z1", any(r["ok"] for r in rows), f"flat OCI {np.mean(flatA['oci']):.2f}, y_c {np.mean(flatA['yc']):.1f}, locked {nl(flatA)}; " +
         "; ".join(f"top κ {r['kappa']}: locked {r['locked']}, OCI {r['oci']:.2f} (Δ {r['oci_minus_flat']:.2f} [{r['ci'][0]:.2f}, {r['ci'][1]:.2f}]), y_c ratio {r['yc_ratio']:.3f}" for r in rows), rows=rows)
    # Z2
    rows2 = []
    for kp in P["blockA"]["kappas"]:
        t_, p_ = A("top", kp), A("peer", kp)
        if nl(t_) >= MIN and nl(p_) >= MIN:
            d, cint = ci(np.array(t_["oci"]) - np.array(p_["oci"]))
            rows2.append({"kappa": kp, "top_oci": float(np.mean(t_["oci"])), "peer_oci": float(np.mean(p_["oci"])), "diff": d, "ci": cint, "ok": cint[0] > 0})
    dump("Z2", bool(rows2) and all(r["ok"] for r in rows2), "; ".join(f"κ {r['kappa']}: top {r['top_oci']:.2f} vs peer {r['peer_oci']:.2f}, Δ [{r['ci'][0]:.2f}, {r['ci'][1]:.2f}]" for r in rows2) or "no κ where both lock",
         rows=rows2, locks={str(kp): [nl(A("top", kp)), nl(A("peer", kp))] for kp in P["blockA"]["kappas"]})
    # Z3
    Bc = lambda kp, rs: get[("B", "top", kp, rs, 0.0, False)]
    prec = []
    for kp in P["Z3"]["kappas"]:
        for rs in P["Z3"]["precision_sets"]:
            a, b = Bc(kp, rs), Bc(kp, "none"); assigned = np.array(P["roles"][rs]) - P["roles"][rs][0]
            errs = []
            for i in range(ns):
                if a["locked"][i] and b["locked"][i]:
                    for f in range(1, 4):
                        shift = np.angle(np.exp(1j * (a["offsets"][i][f] - b["offsets"][i][f])))
                        errs.append(abs(float(np.angle(np.exp(1j * (shift - assigned[f]))))))
            med = float(np.median(errs)) if errs else None
            prec.append({"kappa": kp, "roles": rs, "n_pairs": len(errs) // 3, "median_err": med, "ok": med is not None and med <= P["Z3"]["max_median_err"]})
    outp = []
    for kp in P["blockB"]["kappas"]:
        y0 = np.mean(Bc(kp, "none")["yc"])
        for rs in P["blockB"]["role_sets"]:
            r_ = float(np.mean(Bc(kp, rs)["yc"]) / y0)
            outp.append({"kappa": kp, "roles": rs, "yc_ratio": r_, "ok": abs(r_ - 1) <= P["Z3"]["yc_tol"]})
    dump("Z3", all(p["ok"] for p in prec) and all(o["ok"] for o in outp),
         "precision: " + ", ".join(f"κ {p['kappa']} {p['roles']}: median err {p['median_err'] if p['median_err'] is None else round(p['median_err'], 3)} ({p['n_pairs']} seed pairs)" for p in prec) +
         "; y_c ratios: " + ", ".join(f"κ {o['kappa']} {o['roles']} {o['yc_ratio']:.3f}" for o in outp), precision=prec, output=outp)
    # Z4
    rows4 = []
    for md, kp in P["blockC"]["arms"]:
        s_ = get[("C", md, kp, "none", 0.0, True)]; b_ = A(md, kp)
        cont = np.mean(np.array(s_["firm_freq"])[:, 1:], axis=1) - np.mean(np.array(b_["firm_freq"])[:, 1:], axis=1)
        rows4.append({"mode": md, "kappa": kp, "others_locked": int(sum(s_["others_locked"])), "contagion": cont.tolist(), "mean": float(cont.mean())})
    flat_c = np.array(next(r["contagion"] for r in rows4 if r["mode"] == "flat"))
    comps = []
    for kp in (1.0, 2.0):
        tc = np.array(next(r["contagion"] for r in rows4 if r["mode"] == "top" and r["kappa"] == kp))
        d, cint = ci(tc - flat_c); comps.append({"kappa": kp, "diff": d, "ci": cint, "ok": cint[1] < 0})
    ok4 = all(r["others_locked"] >= MIN for r in rows4) and all(c_["ok"] for c_ in comps)
    dump("Z4", ok4, "others locked: " + ", ".join(f"{r['mode']} {r['kappa']}: {r['others_locked']}" for r in rows4) + "; contagion: " +
         ", ".join(f"{r['mode']} {r['kappa']}: {r['mean']:+.3f}" for r in rows4) + "; top − flat: " + ", ".join(f"κ {c_['kappa']}: {c_['diff']:+.3f} [{c_['ci'][0]:+.3f}, {c_['ci'][1]:+.3f}]" for c_ in comps),
         rows=[{k: v for k, v in r.items() if k != "contagion"} for r in rows4], comps=comps)
    # Z5
    D = lambda md, kp, tg: get[("D", md, kp, "none", tg, False)]
    targets = [tg for tg in P["blockD"]["targets"] if tg > 0]; ka = P["Z5"]["top_kappa_a"]
    sh = lambda md, kp, tg: np.array(D(md, kp, tg)["team_rate"]) - np.array(D(md, kp, 0.0)["team_rate"])
    rows_a = []
    for tg in targets:
        if nl(D("flat", 0.0, tg)) >= MIN and nl(D("top", ka, tg)) >= MIN:
            d, cint = ci(sh("top", ka, tg) - sh("flat", 0.0, tg)); rows_a.append({"target": tg, "diff": d, "ci": cint, "ok": cint[1] < 0})
    ok_a = bool(rows_a) and all(r["ok"] for r in rows_a)
    lost_top, lost_flat = [], []
    for kp in P["blockD"]["top_kappas"]:
        w0 = np.mean(D("top", kp, 0.0)["within"])
        for tg in targets:
            c = D("top", kp, tg)
            if nl(c) <= LOST:
                rel = float(np.mean(c["within"]) / w0 - 1)
                lost_top.append({"kappa": kp, "target": tg, "within_rel": rel, "ok": abs(rel) <= P["Z5"]["within_tol"]})
    for tg in targets:
        c = D("flat", 0.0, tg)
        if nl(c) <= LOST:
            d, cint = ci(np.array(D("flat", 0.0, 0.0)["within"]) - np.array(c["within"]))
            lost_flat.append({"target": tg, "drop": d, "ci": cint, "ok": cint[0] > 0})
    ok_b = bool(lost_top) and bool(lost_flat) and all(x["ok"] for x in lost_top) and all(x["ok"] for x in lost_flat)
    dump("Z5", ok_a and ok_b, "held: " + (", ".join(f"target {r['target']}: top − flat {r['diff']:+.3f} [{r['ci'][0]:+.3f}, {r['ci'][1]:+.3f}]" for r in rows_a) or "none") +
         "; lost top: " + (", ".join(f"κ {x['kappa']} @{x['target']}: within {x['within_rel']:+.3f}" for x in lost_top) or "none") +
         "; lost flat: " + (", ".join(f"@{x['target']}: drop {x['drop']:.3f} [{x['ci'][0]:.3f}, {x['ci'][1]:.3f}]" for x in lost_flat) or "none"),
         held=rows_a, lost_top=lost_top, lost_flat=lost_flat, part_a=ok_a, part_b=ok_b)
    summ = [{"block": c["block"], "arch": c["mode"] if c["mode"] in ("flat", "separate") else f"{c['mode']} κ{c['kappa']:g}", "mode": c["mode"], "kappa": c["kappa"],
             "roles": c["roles"], "target": c["target"], "shock": c["shock"], "locked": nl(c), "oci": float(np.mean(c["oci"])), "y": float(np.mean(c["y"])),
             "yc": float(np.mean(c["yc"])), "within": float(np.mean(c["within"])), "team_rate": float(np.mean(c["team_rate"]))} for c in cs]
    save(os.path.join(OUT, "summary.json"), {"cells": summ})
    for g in ("Z1", "Z2", "Z3", "Z4", "Z5"):
        d_ = json.load(open(os.path.join(gd, f"{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d_["pass"] else "FAIL", d_["summary"])


if __name__ == "__main__":
    P = verify_seal("S17", TH)
    check_keys(P)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
