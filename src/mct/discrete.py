"""BX.4 Tier A½ (D60, D61): discrete, rounds-based workers on a pipeline.

Each worker repeats a cycle of L steps: claim (step 0), work (1 .. L-2), hand off (L-1). Its cycle position k is a
discrete phase theta = 2 pi k / L. Time runs in rounds. In each round worker i:

  1. reads its view of the team (see channel) and forms a pull u = K Im(view e^{-i theta}) (steps per round);
  2. advances one step with probability clip(p_i + u, 0, 1), where p_i is its own speed (heterogeneous). A worker
     behind the team hurries (more likely to step), one ahead waits (less likely). At most one step per round.

Coupling is therefore a message (a view) turned into a discrete action, never a continuous force.

Topology of the view:
  "board" : the team's mean cycle phase z = <e^{i theta}> (a shared board; all-to-all mean field);
  "ring"  : the mean of its pipeline neighbours (predecessor and successor) only.
Channel (as BX.3): a fresh view each round with probability b; otherwise the worker holds its last view ("hold"), or,
with semantics="zero" (added for BX.5; default "hold" leaves earlier results unchanged), feels no pull that round.

Centre (optional, replaces the board): the board shows a code centre's phase c instead of the team mean. The centre
reads the team (s = Im(z e^{-i c})) and updates c' = omega_c + w + K_P s, w' = K_I s - leak w (Rule 9; K_I = 0 is a
reactive centre). Workers feel K Im(e^{i(c - theta)}).

Handoff: when worker i completes a cycle (k wraps past L-1), it hands a unit to worker i+1 (mod N). The handoff
succeeds if worker i+1 is ready, i.e. its step is within `ready` steps of 0 (about to claim). Output = successful
handoffs per worker per round.

Continuum prediction (first-order Kuramoto with noise): dtheta/dt = (2 pi / L)(p_i + u) + noise. With speeds
Lorentzian of half-width gamma (steps/round) truncated to [lo, hi], and Bernoulli steps of variance v = p0(1 - p0)
(phase diffusion D = (2 pi / L)^2 v / 2 per round), Kuramoto with noise gives K_c = 2 (gamma + D) in phase units, i.e.
  K_c ~ 2 / (pi g(0)) + 2 pi v / L      (steps per round; g = truncated density at the mean),
so discreteness enters as noise that falls with L. predicted_kc() computes it.
"""
from __future__ import annotations

import numpy as np


def speeds(N, p0, gamma, rng, lo=0.05, hi=0.95):
    """Lorentzian speeds around p0 (half-width gamma), redrawn until inside [lo, hi] (truncated)."""
    out = np.empty(N); m = 0
    while m < N:
        x = p0 + gamma * np.tan(np.pi * (rng.random(N) - 0.5))
        x = x[(x >= lo) & (x <= hi)]
        k = min(len(x), N - m); out[m:m + k] = x[:k]; m += k
    return out


def predicted_kc(p0, gamma, L, lo=0.05, hi=0.95):
    """Continuum threshold in steps/round: Kuramoto 2/(pi g(0)) for the truncated Lorentzian plus the noise term."""
    mass = (np.arctan((hi - p0) / gamma) - np.arctan((lo - p0) / gamma)) / np.pi
    g0 = 1.0 / (np.pi * gamma) / mass
    v = p0 * (1 - p0)
    return 2.0 / (np.pi * g0) + 2 * np.pi * v / L, 2.0 / (np.pi * g0), 2 * np.pi * v / L


def run(N, K, seeds, L=8, p0=0.5, gamma=0.05, b=1.0, topology="board", ready=1, rounds=4000, window=(2000, 4000),
        centre=None, tempo_step=None, lo=0.05, hi=0.95, semantics="hold"):
    """K: scalar or 1-D array; rows = len(seeds) * len(K) (seed-major), same speed draws for every K of a seed.
    centre: None or dict(K_P, K_I, leak, omega_c) (omega_c in steps/round; default p0).
    tempo_step: None or (round, dp): every worker's speed shifts by dp at that round (sudden change).
    Returns dict: plv (rows,) phase locking of the team's mean phase to the centre over the window (nan without a
    centre); centre_pace (rows,) the centre's pace over the window in steps/round (nan without a centre);
    w_final (rows,) the centre's rhythm memory at the end; r (rows,) mean r_B(a) over the window; r_loc (rows,) local pipeline alignment <cos(theta_{i+1} - theta_i)>; rb (rows,) r_B(b) state agreement; handoff (rows,) success
    rate per worker per round; attempts (rows,); K_rows, seed_rows; and r_t (rows, rounds//10) trace."""
    Ks = np.atleast_1d(np.asarray(K, float)); S = len(seeds); rows = S * len(Ks)
    seed_rows = np.repeat(np.asarray(seeds), len(Ks)); K_rows = np.tile(Ks, S)
    p = np.empty((rows, N)); k = np.empty((rows, N), np.int64)
    rngs = []
    for j in range(rows):
        g = np.random.default_rng(int(seed_rows[j]))
        p[j] = speeds(N, p0, gamma, g, lo, hi)
        k[j] = g.integers(0, L, N)
        rngs.append(np.random.default_rng(20_000_003 + 7919 * int(seed_rows[j]) + j))
    rng = np.random.default_rng(int(seed_rows[0]) * 31 + rows)
    w2 = 2 * np.pi / L
    th = k * w2
    z = np.exp(1j * th).mean(axis=1)
    view = np.repeat(z[:, None], N, axis=1)
    c = np.angle(z).copy(); wc = np.zeros(rows)
    Kc = K_rows[:, None]
    nxt = np.roll(np.arange(N), -1); prv = np.roll(np.arange(N), 1)
    succ = np.zeros(rows); att = np.zeros(rows); racc = np.zeros(rows); lacc = np.zeros(rows); plv = np.zeros(rows, complex); bacc = np.zeros(rows); nwin = 0
    r_t = []
    for t in range(rounds):
        if tempo_step is not None and t == tempo_step[0]:
            p = np.clip(p + tempo_step[1], 0.0, 1.0)
        e = np.exp(1j * th)
        z = e.mean(axis=1)
        if centre is not None:
            fresh = np.repeat(np.exp(1j * c)[:, None], N, axis=1)   # workers see the centre as it is this round
            s = np.imag(z * np.exp(-1j * c))                           # the centre reads the team at the same time
            c = c + w2 * (centre.get("omega_c", p0) + wc) + centre["K_P"] * s
            wc = wc + centre["K_I"] * s - centre["leak"] * wc
        elif topology == "board":
            fresh = np.repeat(z[:, None], N, axis=1)
        else:
            fresh = 0.5 * (e[:, prv] + e[:, nxt])
        if b >= 1:
            view = fresh
        else:
            upd = rng.random((rows, N)) < b
            view = np.where(upd, fresh, view)
        u = Kc * np.imag(view * np.exp(-1j * th))
        if semantics == "zero" and b < 1:
            u = np.where(upd, u, 0.0)                                  # no fresh view this round: no pull (BX.3 "zero")
        step = (rng.random((rows, N)) < np.clip(p + u, 0.0, 1.0)).astype(np.int64)
        knew = k + step
        done = knew >= L
        k = knew % L
        th = k * w2
        if t == window[0]:
            c_start = c.copy()
        if t >= window[0]:
            # handoffs: a worker that completed a cycle hands off to its successor, who must be near step 0
            kn = k[:, nxt]
            ok = (np.minimum(kn, L - kn) <= ready)
            succ += (done & ok).sum(axis=1); att += done.sum(axis=1)
            zz = np.exp(1j * th).mean(axis=1)
            racc += np.abs(zz)
            if centre is not None:
                plv += np.exp(1j * (np.angle(zz) - c))                     # team mean phase relative to the centre
            lacc += np.cos(th[:, nxt] - th).mean(axis=1)                  # local alignment along the pipeline
            # r_B(b): pairs whose views of the team agree within half a step (sampled 32 random pairs per row)
            ang = np.angle(view)
            ia = rng.integers(0, N, (rows, 32)); ib = rng.integers(0, N, (rows, 32))
            da = np.abs(np.angle(np.exp(1j * (np.take_along_axis(ang, ia, 1) - np.take_along_axis(ang, ib, 1)))))
            bacc += (da <= np.pi / L).mean(axis=1)
            nwin += 1
        if t % 10 == 0:
            r_t.append(np.abs(np.exp(1j * th).mean(axis=1)))
    centre_pace = (c - c_start) / (w2 * nwin) if centre is not None else np.full(rows, np.nan)
    return {"centre_pace": centre_pace, "plv": np.abs(plv) / nwin if centre is not None else np.full(rows, np.nan), "w_final": wc.copy(), "r": racc / nwin, "r_loc": lacc / nwin, "rb": bacc / nwin, "handoff": succ / (nwin * N), "attempts": att / (nwin * N),
            "K_rows": K_rows, "seed_rows": seed_rows, "r_t": np.array(r_t).T}
