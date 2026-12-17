"""CE2 runner (sealed S16): the body-and-reflection centre under biased observation, plus CE1 follow-ups X4F, X6F.
  python scripts/ce2_run.py run <part> <nparts>   # -> results/studies/centre/ce2/cells_<part>.json
  python scripts/ce2_run.py gates                 # -> results/gates/Y1..Y6, X4F, X6F .json; results/studies/centre/ce2/summary.json
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time

import numpy as np
import yaml
from scipy.stats import spearmanr

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402
from mct import centre as ce, coordination as co  # noqa: E402
import ce1_run  # noqa: E402

OUT = os.path.join(ROOT, "results/studies/centre/ce2")
TH = ["docs/studies/centre/PREREG_CE2.md", "docs/studies/centre/protocol_ce2.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def seeds(P):
    return list(range(P["seeds"][0], P["seeds"][1] + 1))


def G(P):
    sb = P["substrate"]
    return sb["lam"] * sb["K"] * (sb["n"] - 1) / 2


def dw_fn(P, target):
    a = dict(P["agenda"])
    if "off" not in a and False in a:      # YAML 1.1 reads the sealed key `off` as boolean False
        a["off"] = a[False]

    def f(t):
        if t < a["off"]:
            return 0.0
        if t < a["ramp_end"]:
            return target * (t - a["off"]) / (a["ramp_end"] - a["off"])
        if t < a["hold_end"]:
            return target
        if t < a["ease_end"]:
            return target * (a["ease_end"] - t) / (a["ease_end"] - a["hold_end"])
        return 0.0
    return f


def centre_for(P, arm, target=0.0, bias=0.0):
    A = P["arms"][arm]; mem = P["members"][A["member"]]
    inert = mem["K_P"] == 0 and mem["K_I"] == 0
    c = {"sensing": "observe", "obs_tu": None if inert else 0.5, "K_P": mem["K_P"], "K_I": mem["K_I"], "leak": 0.0, "bias": bias}
    if A.get("body") == "none":
        return c
    c["body"] = {"M": P["body"]["M"], "beta_c": A.get("beta_c", P["body"]["beta_c"]), "gamma": A["gamma"] * G(P),
                 "dw_fn": dw_fn(P, target) if target else None, "dw": 0.0}
    return c


def team_series(o):
    psi_w = np.angle(o["Z"].sum(axis=2))
    return np.unwrap(psi_w, axis=0), psi_w


def win(t, w):
    return (t >= w[0]) & (t <= w[1])


def slope(x, t, m):
    return (x[m][-1] - x[m][0]) / (t[m][-1] - t[m][0])


def measures(o, n, rec, windows):
    t = o["t"]; psi, psi_w = team_series(o)
    rel = np.unwrap(o["c"] - psi_w, axis=0)
    pull = o["w_h"] * o["r"] * np.sin(o["c"] - psi_w)
    out = {}
    for name, w in windows.items():
        m = win(t, w)
        out[name] = {"slips": [float(x) for x in np.abs(rel[m][-1] - rel[m][0]) / (2 * np.pi)],
                     "team_rate": [float(x) for x in slope(psi, t, m)],
                     "centre_rate": [float(x) for x in slope(np.unwrap(o["c"], axis=0), t, m)],
                     "r": [float(x) for x in o["r"][m].mean(axis=0)],
                     "imposition": [float(x) for x in np.abs(pull[m]).mean(axis=0)],
                     "drag": [float(x) for x in np.abs(pull[m].mean(axis=0))],
                     "jitter": [float(x) for x in pull[m].std(axis=0)]}
        ms = [co.measures(o["Z"][m][:, i], n, rec) for i in range(o["Z"].shape[1])]
        out[name].update({"locked": [x["locked"] for x in ms], "oci": [x["oci"] for x in ms]})
    return out


def cell_list(P):
    cells = []
    for a in P["blocks"]["A_agenda"]["arms"]:
        for tg in P["agenda"]["targets"]:
            cells.append(("A", a, tg, 0.0, None))
    for a in P["blocks"]["B_rest_frame"]["arms"]:
        cells.append(("B", a, 0.0, 0.0, None))
    for a in P["blocks"]["C_misperception"]["arms"]:
        for b in P["blocks"]["C_misperception"]["bias"]:
            cells.append(("C", a, 0.0, b, None))
    for a in P["blocks"]["D1_drag_jitter"]["arms_ce1"]:
        cells.append(("D1", a, 0.0, 0.0, 1.0))
    for a in P["blocks"]["D2_strain"]["arms_ce1"]:
        for tp in P["blocks"]["D2_strain"]["tempos"]:
            cells.append(("D2", a, 0.0, 0.0, tp))
    return cells


def run_cell(P, block, arm, target, bias, tempo):
    sb = P["substrate"]; sd = seeds(P); rec = sb["record_tu"]
    if block in ("A", "B", "C"):
        tu = P["agenda"]["run_tu"] if block == "A" else P["blocks"]["B_rest_frame"]["run_tu"]
        o = ce.run(sb["n"], sb["K"], sb["lam"], sb["sigma"], sb["tempo"], sb["delta"], sd, centre_for(P, arm, target, bias), m=sb["m"],
                   beta=sb["beta"], dt=sb["dt"], run_tu=tu, window=(0.0, tu), record_tu=rec)
        ag = P["agenda"]
        wins = ({"hold": ag["hold_window"], "start": ag["start_window"], "end": ag["end_window"], "slipwin": ag["slip_window"]}
                if block == "A" else {"main": P["blocks"]["B_rest_frame"]["window"]})
    else:
        P1 = yaml.safe_load(open(os.path.join(ROOT, P["ce1_arms"]), encoding="utf-8"))
        reg = {"n": sb["n"], "lam": sb["lam"], "tempo": tempo, "schedule": "none"}
        o = ce.run(sb["n"], sb["K"], sb["lam"], sb["sigma"], tempo, sb["delta"], sd, ce1_run.arm_params(P1, arm, reg), m=sb["m"],
                   beta=sb["beta"], dt=sb["dt"], run_tu=1000.0, window=(0.0, 1000.0), record_tu=rec)
        wins = {"main": [700, 1000]}
    return {"block": block, "arm": arm, "target": target, "bias": bias, "tempo": tempo, **measures(o, sb["n"], rec, wins)}


def run(P, part, nparts):
    path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["block"], c["arm"], c["target"], c["bias"], c["tempo"]) for c in done}
    for i, key in enumerate(cell_list(P)):
        if i % nparts != part or key in have:
            continue
        t0 = time.time(); c = run_cell(P, *key); c["wall_s"] = round(time.time() - t0, 1)
        done.append(c); save(path, {"cells": done})
        w = c.get("hold") or c.get("main")
        print(key, "held/locked", sum(s < 0.5 for s in w["slips"]), sum(w["locked"]), "imp %.3f rate %.3f" % (np.mean(w["imposition"]), np.mean(w["team_rate"])), c["wall_s"], flush=True)


def gates(P):
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    get = {(c["block"], c["arm"], c["target"], c["bias"], c["tempo"]): c for c in cs}
    sd = seeds(P); ns = len(sd); B = P["bootstrap"]["draws"]; rng = np.random.default_rng(0); HM = P["held"]["min_seeds"]
    base = {"commit": commit(), "protocol": "docs/studies/centre/PREREG_CE2.md (S16)"}
    gd = os.path.join(ROOT, "results/gates"); Gv = G(P)

    def ci(x):
        x = np.asarray(x, float); bs = [x[rng.integers(0, ns, ns)].mean() for _ in range(B)]
        return float(x.mean()), [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]

    def dump(name, ok, summary, **kw):
        json.dump({"gate": name, "pass": bool(ok), **kw, **base, "summary": summary}, open(os.path.join(gd, f"{name}.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)

    A = lambda a, tg: get[("A", a, tg, 0.0, None)]
    held = lambda a, tg: np.array(A(a, tg)["hold"]["slips"]) < 0.5
    nheld = lambda a, tg: int(held(a, tg).sum())
    shift = lambda a, tg: np.array(A(a, tg)["hold"]["team_rate"]) - np.array(A(a, 0)["hold"]["team_rate"])
    targets = [tg for tg in P["agenda"]["targets"] if tg > 0]
    sr_arms = {"SR25": 0.25, "SR": 0.5, "SR100": 1.0}

    # Y1
    rows = []
    both = [tg for tg in targets if nheld("HB", tg) >= HM and nheld("SR", tg) >= HM]
    for tg in both:
        m, c_ = ci(shift("SR", tg) - shift("HB", tg)); rows.append({"target": tg, "diff": m, "ci": c_, "ok": c_[1] < 0})
    shares = {}
    for a, gm in sr_arms.items():
        tt = [tg for tg in targets if nheld("HB", tg) >= HM and nheld(a, tg) >= HM]
        if not tt:
            shares[a] = None; continue
        ratio = float(np.mean([np.mean(shift(a, tg)) / np.mean(shift("HB", tg)) for tg in tt]))
        rbar = float(np.mean([np.mean(A(a, tg)["hold"]["r"]) for tg in tt]))
        pred = Gv * rbar / (Gv * rbar + gm * Gv)
        shares[a] = {"targets": tt, "measured": ratio, "predicted": pred, "ok": abs(ratio - pred) / pred <= P["Y1"]["share_tol"]}
    ok1 = bool(rows) and all(r["ok"] for r in rows) and all(s and s["ok"] for s in shares.values())
    dump("Y1", ok1, f"SR vs HB shift at held targets {[(r['target'], round(r['diff'], 3)) for r in rows]}; share measured/predicted " +
         ", ".join(f"{a}: {s['measured']:.2f}/{s['predicted']:.2f}" if s else f"{a}: none" for a, s in shares.items()), rows=rows, shares=shares)

    # Y2
    def wall(a):
        w = 0
        for tg in targets:
            if nheld(a, tg) >= HM:
                w = tg
            else:
                break
        return w
    walls = {a: wall(a) for a in ["HB", "HB0", "SR25", "SR", "SR100", "SR0", "SR10"]}
    ok2 = all(walls[a] > walls["HB"] for a in sr_arms) and walls["SR25"] <= walls["SR"] <= walls["SR100"] and walls["SR100"] > walls["SR25"]
    dump("Y2", ok2, "walls: " + ", ".join(f"{a} {w}" for a, w in walls.items()), walls=walls)

    # Y3
    def returned(a, tg):
        c = A(a, tg)
        return (np.array(c["slipwin"]["slips"]) < 0.5) & (np.abs(np.array(c["end"]["r"]) / np.array(c["start"]["r"]) - 1) <= P["Y3"]["r_tol"])
    r3 = {f"{a}@{tg}": int(returned(a, tg).sum()) for a in ["HB", "SR25", "SR", "SR100", "SR10"] for tg in P["agenda"]["targets"]}
    ok3 = all(v >= P["Y3"]["min_seeds"] for v in r3.values())
    dump("Y3", ok3, f"friction arms returning (of 10), minimum {min(r3.values())}: " + ", ".join(f"{k} {v}" for k, v in r3.items() if v < 10), returned=r3)

    # Y4
    Bm = lambda a, k: np.array(get[("B", a, 0.0, 0.0, None)]["main"][k])
    comps = []
    for x, y in (("S0", "HB"), ("SP", "HB"), ("HB", "SR")):
        m, c_ = ci(Bm(x, "imposition") - Bm(y, "imposition")); comps.append({"a": x, "b": y, "diff": m, "ci": c_, "ok": c_[0] > 0})
    dump("Y4", all(c_["ok"] for c_ in comps), "imposition " + ", ".join(f"{a} {np.mean(Bm(a, 'imposition')):.3f}" for a in P["blocks"]["B_rest_frame"]["arms"]) +
         f"; {sum(c_['ok'] for c_ in comps)}/3 comparisons hold", comps=comps)

    # Y5
    Cm = lambda a, b, k: np.array(get[("C", a, 0.0, b, None)]["main"][k])
    c5 = []
    for b in (0.1, 0.3):
        sh_sr = Cm("SR", b, "team_rate") - Cm("SR", 0.0, "team_rate"); sh_v = Cm("V10", b, "team_rate") - Cm("V10", 0.0, "team_rate")
        m, c_ = ci(np.abs(sh_sr) - np.abs(sh_v)); c5.append({"bias": b, "what": "tempo shift", "diff": m, "ci": c_, "ok": c_[1] < 0})
        m, c_ = ci(Cm("SR", b, "imposition") - Cm("V10", b, "imposition")); c5.append({"bias": b, "what": "imposition", "diff": m, "ci": c_, "ok": c_[1] < 0})
    dump("Y5", all(c_["ok"] for c_ in c5), "; ".join(f"δ {c_['bias']} {c_['what']}: SR − V10 = {c_['diff']:.3f} [{c_['ci'][0]:.3f}, {c_['ci'][1]:.3f}]" for c_ in c5), comps=c5)

    # Y6
    rup = ret = 0
    for a in ("HB0", "SR0"):
        for tg in targets:
            h = held(a, tg); r_ = returned(a, tg)
            rup += int((~h).sum()); ret += int((~h & r_).sum())
    ok6 = rup >= P["Y6"]["min_ruptured"] and ret <= P["Y6"]["max_return_frac"] * rup
    dump("Y6", ok6, f"frictionless arms: {rup} ruptured seeds, {ret} returned; walls HB0 {walls['HB0']}, SR0 {walls['SR0']}", ruptured=rup, returned=ret)

    # X4F
    D1 = lambda a, k: np.array(get[("D1", a, 0.0, 0.0, 1.0)]["main"][k])
    c4 = []
    for a in ("H", "H10"):
        m, c_ = ci(D1(a, "drag") - D1("HP", "drag")); c4.append({"test": f"drag {a} > HP", "diff": m, "ci": c_, "ok": c_[0] > 0})
    jr = float(np.mean(D1("HP", "jitter")) / np.mean(D1("H", "jitter")))
    c4.append({"test": "HP jitter within 25% of H", "ratio": jr, "ok": abs(jr - 1) <= P["X4F"]["jitter_tol"]})
    for a in ("V", "V10"):
        m, c_ = ci(D1(a, "jitter") - D1("H", "jitter")); c4.append({"test": f"jitter {a} < H", "diff": m, "ci": c_, "ok": c_[1] < 0})
    tab = {a: {"drag": float(np.mean(D1(a, "drag"))), "jitter": float(np.mean(D1(a, "jitter"))), "imposition": float(np.mean(D1(a, "imposition")))} for a in P["blocks"]["D1_drag_jitter"]["arms_ce1"]}
    dump("X4F", all(c_["ok"] for c_ in c4), "; ".join(f"{a} drag {v['drag']:.4f} jitter {v['jitter']:.4f}" for a, v in tab.items()) + f"; {sum(c_['ok'] for c_ in c4)}/{len(c4)} tests hold", tests=c4, table=tab)

    # X6F
    pts = []
    for a in P["blocks"]["D2_strain"]["arms_ce1"]:
        for tp in P["blocks"]["D2_strain"]["tempos"]:
            c = get[("D2", a, 0.0, 0.0, tp)]["main"]
            if sum(c["locked"]) >= HM:
                lag = float(np.mean(np.abs(np.array(c["team_rate"]) - np.array(c["centre_rate"])) / np.abs(np.array(c["team_rate"]))))
                pts.append({"arm": a, "tempo": tp, "lag": lag, "oci": float(np.mean(c["oci"]))})
    rho = float(spearmanr([p["lag"] for p in pts], [p["oci"] for p in pts]).correlation) if len(pts) >= 3 else float("nan")
    near_ok = True
    for tp in P["blocks"]["D2_strain"]["tempos"]:
        near = [p["oci"] for p in pts if p["tempo"] == tp and p["lag"] < P["X6F"]["near_lag"]]
        if len(near) >= 2 and max(near) - min(near) > 2 * P["X6F"]["oci_tol"]:
            near_ok = False
        if len(near) >= 2 and any(abs(v - np.median(near)) > P["X6F"]["oci_tol"] for v in near):
            near_ok = False
    ok6f = (not np.isnan(rho)) and rho >= P["X6F"]["rho_min"] and near_ok
    dump("X6F", ok6f, f"ρ(lag, OCI) = {rho:.2f} over {len(pts)} locked cells; near-lag agreement {near_ok}; " +
         ", ".join(f"{p['arm']}@{p['tempo']} lag {p['lag']:.3f} OCI {p['oci']:.2f}" for p in pts), points=pts, rho=None if np.isnan(rho) else rho)

    summ = []
    for c in cs:
        w = c.get("hold") or c.get("main")
        summ.append({"block": c["block"], "arm": c["arm"], "target": c["target"], "bias": c["bias"], "tempo": c["tempo"],
                     "held": int(sum(s < 0.5 for s in w["slips"])), "locked": int(sum(w["locked"])), "r": float(np.mean(w["r"])),
                     "team_rate": float(np.mean(w["team_rate"])), "imposition": float(np.mean(w["imposition"])),
                     "returned": int(returned(c["arm"], c["target"]).sum()) if c["block"] == "A" else None})
    save(os.path.join(OUT, "summary.json"), {"cells": summ, "walls": walls})
    for g in ("Y1", "Y2", "Y3", "Y4", "Y5", "Y6", "X4F", "X6F"):
        d_ = json.load(open(os.path.join(gd, f"{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d_["pass"] else "FAIL", d_["summary"])


if __name__ == "__main__":
    P = verify_seal("S16", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
