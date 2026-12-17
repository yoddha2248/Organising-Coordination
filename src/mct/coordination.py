"""P3.2 (D44): coordination routes across firms with their own tempos.

Agents i = 0..n-1 in m firms (label i % m). Agent frequency = firm tempo + Lorentzian draw (drawn exactly as tier_a's
batch runners draw them, then the tempo is added). Total coupling weight K(n-1)/2; a share lam carries cross-firm
coordination, the rest sits inside firms. Routes:
  T0  separate firms (lam ignored, all weight inside firms)
  T1  peer links: tier_a modular_lambda (two cross partners per agent)
  T2  passive hub: one extra oscillator (natural frequency 0, same damping) linked to every agent with weight w_h,
      with back-reaction (integrated as node n of an augmented system)
  T3a coordinator, phase-only Rhythm: anchor a observes the team centroid every obs_tu; a += eta r e
  T3b coordinator, rhythm-tracking Rhythm (skill Rule 7): as T3a plus omega_a += k_i r e, and a += omega_a dt each step
  all_to_all reference
Hub and coordinator weight per agent: w_h = lam K (n-1) / (2 n). The coordinator broadcasts (torque w_h sin(a - theta_i)
on agents); it is not pulled back except through what it observes.
"""
from __future__ import annotations

import numpy as np

from . import tier_a


def tempos(m, tempo_mean, delta):
    return tempo_mean + delta * (np.arange(m) - (m - 1) / 2)


def draws(n, m, sigma, tempo_mean, delta, seeds):
    S = len(seeds); lab = np.arange(n) % m
    omega = np.empty((S, n)); theta = np.empty((S, n))
    for i, sd in enumerate(seeds):
        rng = np.random.default_rng(sd)
        omega[i] = tier_a.lorentzian(n, sigma, rng, "random")
        theta[i] = rng.uniform(0, 2 * np.pi, n)
    return omega + tempos(m, tempo_mean, delta)[lab], theta


def links(route, n, K, lam, m, seeds, d_out=2):
    """Link count per seed (for net output)."""
    lab = np.arange(n) % m; sizes = np.bincount(lab, minlength=m); intra = int((sizes * (sizes - 1) // 2).sum())
    if route == "all_to_all":
        return [n * (n - 1) // 2] * len(seeds)
    if route == "T1":
        return tier_a.make_field("modular_lambda", n, K, seeds, m=m, lam=lam, d_out=d_out)[1]
    if route == "T0":
        return [intra] * len(seeds)
    return [intra + n] * len(seeds)


def run(route, n, K, lam, sigma, tempo_mean, delta, seeds, m=4, beta=1.0, dt=0.01, run_tu=1000.0, window=(500.0, 1000.0),
        record_tu=1.0, eta=0.02, k_i=0.01, obs_tu=0.5, d_out=2, reports=None, views=None):
    """Returns dict with Z (T, S, m) firm sums over the window, team r records, and omega_a (S,) for T3b.
    reports / views (BX.6, src/mct/imperfect.py): imperfect channels for the coordinator (T3a/T3b); None = ideal."""
    S = len(seeds); lab = np.arange(n) % m
    omega, theta = draws(n, m, sigma, tempo_mean, delta, seeds)
    total = K * (n - 1) / 2
    w_h = lam * total / n if route in ("T2", "T3a", "T3b") else 0.0
    if route == "all_to_all":
        field, _ = tier_a.make_field("all_to_all", n, K, seeds)
    elif route == "T1":
        field, _ = tier_a.make_field("modular_lambda", n, K, seeds, m=m, lam=lam, d_out=d_out)
    elif route == "T0":
        field, _ = tier_a.make_field("modular_lambda", n, K, seeds, m=m, lam=0.0, d_out=d_out)
    else:
        field, _ = tier_a.make_field("modular_lambda", n, K * (1 - lam), seeds, m=m, lam=0.0, d_out=d_out)
    hub = route == "T2"
    if hub:                                                     # augmented system: node n is the hub
        omega = np.concatenate([omega, np.zeros((S, 1))], axis=1)
        theta = np.concatenate([theta, np.zeros((S, 1))], axis=1)
    p = np.zeros_like(theta); damp = np.exp(-beta * dt / 2) if beta else 1.0
    a = np.zeros(S); wa = np.zeros(S)
    coord = route in ("T3a", "T3b")
    from . import imperfect as imp
    REP = imp.Reports(reports, theta, seeds, dt) if (coord and reports) else None
    VW = imp.Views(views, np.zeros((S, n)), seeds, dt) if (coord and views) else None
    av = None

    def grad(th):
        if hub:
            e = np.exp(1j * th); ea, eh = e[:, :n], e[:, n:]
            F = np.concatenate([field(ea) + w_h * eh, w_h * ea.sum(axis=1, keepdims=True)], axis=1)
            return np.imag(e * np.conj(F))
        e = np.exp(1j * th)
        g = np.imag(e * np.conj(field(e)))
        if coord:
            g = g + w_h * np.sin(th - (a[:, None] if av is None else av))
        return g

    steps = int(round(run_tu / dt)); rec = int(round(record_tu / dt)); obs = int(round(obs_tu / dt))
    onehot = (lab[None, :] == np.arange(m)[:, None]).astype(float)
    Z, R = [], []
    for s in range(steps):
        if beta:
            p = p * damp
        p = p + (omega - grad(theta)) * (dt / 2)
        theta = theta + p * dt
        if coord:
            a = a + wa * dt
            if VW is not None:
                av = VW.step(np.repeat(a[:, None], n, axis=1))
        p = p + (omega - grad(theta)) * (dt / 2)
        if beta:
            p = p * damp
        if REP is not None:
            rep = REP.step(s, theta)
        if coord and (s + 1) % obs == 0:
            z = np.exp(1j * (theta if REP is None else rep)).mean(axis=1); r = np.abs(z); e = np.angle(z * np.exp(-1j * a))
            a = a + eta * r * e
            if route == "T3b":
                wa = wa + k_i * r * e
        tt = (s + 1) * dt
        if (s + 1) % rec == 0 and window[0] <= tt <= window[1] + 1e-9:
            ea = np.exp(1j * theta[:, :n])
            Z.append(ea @ onehot.T); R.append(np.abs(ea.mean(axis=1)))
    return {"Z": np.array(Z), "r": np.array(R), "omega_a": wa if route == "T3b" else None}


def measures(Zs, n, record_tu=1.0, freq_tol=0.01, plv_min=0.9):
    """Per-seed measures from firm sums Zs (T, m): y = N<r^2>, coordinated output y_c (best fixed firm offsets),
    OCI = 1 - y / y_c, firm frequency spread, minimum pairwise phase-locking value, locked flag, offsets vs firm 0."""
    m = Zs.shape[1]
    y = float((np.abs(Zs.sum(axis=1)) ** 2).mean() / n)
    C = (Zs[:, :, None] * np.conj(Zs[:, None, :])).mean(axis=0)
    v = np.exp(1j * np.angle(np.linalg.eigh(C)[1][:, -1]))
    for _ in range(100):
        v = np.exp(1j * np.angle(C @ v))
    yc = float(np.real(np.conj(v) @ C @ v) / n)
    yc = max(yc, y)                                              # the ascent never ends below the zero-offset value
    ph = np.unwrap(np.angle(Zs), axis=0)
    fr = (ph[-1] - ph[0]) / ((len(Zs) - 1) * record_tu)
    d = np.sqrt(np.diag(C).real)
    plv = np.abs(C) / np.outer(d, d)
    mp = float(plv[np.triu_indices(m, 1)].min())
    spread = float(fr.max() - fr.min())
    return {"y": y, "yc": yc, "oci": float(1 - y / yc) if yc > 0 else 0.0, "freq_spread": spread, "min_plv": mp,
            "locked": bool(spread < freq_tol and mp >= plv_min), "offsets": [float(o) for o in np.angle(C[:, 0])],
            "firm_freq": [float(f) for f in fr]}
