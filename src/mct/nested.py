"""Centre study CE3 (D52): nested centres and assigned roles.

Agents in m firms (label i % m), drawn as coordination.draws (firm tempo + Lorentzian). Inside firms, agents couple
all-to-all with total weight (1 - lam) K (N - 1)/2 (tier_a modular_lambda, no cross links). A share lam of the total weight
goes to agent-centre links: each agent feels its firm centre's body with w_h sin(Omega_f - theta_i).

Firm centre f (skill architecture, Rule 10): body Omega_f (mass M, friction beta_c), pulled by its firm's agents, by its
anchor a_f (gamma_f sin(a_f - Omega_f)) and, if present, by the top or by peer centres. The anchor is moved only by
rhythm-tracking Rhythm reading its firm's centroid (every obs_tu: a += eta r e; w += k_i r e; a += w dt each step).

Coordination of firms (mode):
  "separate" : no link between firm centres
  "top"      : a top centre body Omega_T coupled to each Omega_f with kappa sin(Omega_T + phi_f - Omega_f) (reciprocal),
               anchored by a_T (gamma_T), whose Rhythm reads the centroid of the firm anchors (skill template 4).
               phi_f are assigned roles (offsets); phi = 0 assigns no roles.
  "peer"     : firm centre bodies coupled to each other all-to-all, kappa_pair = kappa * m / (2 (m - 1)) so the total
               centre-centre weight equals the top's (m links of kappa vs m(m-1)/2 links)
Shocks: tempo_fn(t) -> (m,) extra tempo per firm; dw_top_fn(t) -> torque on Omega_T (the top's agenda).
"""
from __future__ import annotations

import numpy as np

from . import coordination as co
from . import tier_a


def run(n, K, lam, sigma, tempo_mean, delta, seeds, mode="top", kappa=0.0, roles=None, m=4, beta=1.0, dt=0.01,
        run_tu=1000.0, window=(0.0, 1000.0), record_tu=0.25, M=1.0, beta_c=1.0, gamma_f=0.5, gamma_T=0.5,
        eta=0.2, k_i=0.1, obs_tu=0.5, tempo_fn=None, dw_top_fn=None, d_out=2, reports=None, views=None, order=2,
        within="all", degree=8):
    """gamma_f in units of the firm's summed agent coupling G_f = (n/m) w_h; gamma_T in units of kappa * m.
    BX.6/BX.1 options (defaults = the original model): reports / views imperfect channels between agents and their firm
    centre (src/mct/imperfect.py); order 1 = overdamped agents; within "sparse" = random graph of mean `degree` inside
    firms at matched total weight.
    Returns firm sums Z (T, S, m), team r, firm bodies Omega_f (T, S, m), top body (T, S), times."""
    S = len(seeds); lab = np.arange(n) % m
    omega0, theta = co.draws(n, m, sigma, tempo_mean, delta, list(seeds))
    p = np.zeros((S, n)); damp = np.exp(-beta * dt / 2) if beta else 1.0
    if within == "sparse":
        field, _ = tier_a.make_field("modular_sparse", n, K * (1 - lam), list(seeds), m=m, degree=degree)
    else:
        field, _ = tier_a.make_field("modular_lambda", n, K * (1 - lam), list(seeds), m=m, lam=0.0, d_out=d_out)
    w_h = lam * K * (n - 1) / 2 / n
    G_f = (n / m) * w_h
    gf = gamma_f * G_f
    roles = np.zeros(m) if roles is None else np.asarray(roles, float)
    k_pair = kappa * m / (2 * (m - 1)) if mode == "peer" else 0.0
    gT = gamma_T * kappa * m
    Of = np.zeros((S, m)); vf = np.zeros((S, m)); af = np.zeros((S, m)); wf = np.zeros((S, m))
    OT = np.zeros(S); vT = np.zeros(S); aT = np.zeros(S); wT = np.zeros(S)
    onehot = (lab[None, :] == np.arange(m)[:, None]).astype(float)
    obs = int(round(obs_tu / dt)); steps = int(round(run_tu / dt)); rec = int(round(record_tu / dt))
    from . import imperfect as imp
    REP = imp.Reports(reports, theta, seeds, dt) if reports else None
    VW = imp.Views(views, np.zeros((S, n)), seeds, dt) if views else None
    ov = None; thr = theta

    def grad(th):
        e = np.exp(1j * th)
        return np.imag(e * np.conj(field(e))) + w_h * np.sin(th - (Of[:, lab] if ov is None else ov))

    Z, R, OF, OTr, T = [], [], [], [], []
    for s_ in range(steps):
        t = (s_ + 1) * dt
        omega = omega0 + (tempo_fn(t)[lab] if tempo_fn else 0.0)
        if order == 1:
            theta = theta + (omega - grad(theta)) * dt
        else:
            if beta:
                p = p * damp
            p = p + (omega - grad(theta)) * (dt / 2)
            theta = theta + p * dt
        thr = theta if REP is None else REP.step(s_, theta)
        # firm centre bodies
        pull = (w_h * np.sin(thr - Of[:, lab])) @ onehot.T + gf * np.sin(af - Of)
        if mode == "top":
            pull = pull + kappa * np.sin(OT[:, None] + roles[None, :] - Of)
            pullT = (kappa * np.sin(Of - roles[None, :] - OT[:, None])).sum(axis=1) + gT * np.sin(aT - OT)
            if dw_top_fn:
                pullT = pullT + dw_top_fn(t)
            vT = vT + (pullT - beta_c * vT) / M * dt
            OT = OT + vT * dt
        elif mode == "peer":
            pull = pull + k_pair * np.sin(Of[:, None, :] - Of[:, :, None]).sum(axis=2)
        vf = vf + (pull - beta_c * vf) / M * dt
        Of = Of + vf * dt
        af = af + wf * dt
        if mode == "top":
            aT = aT + wT * dt
        if VW is not None:
            ov = VW.step(Of[:, lab])
        if order != 1:
            p = p + (omega - grad(theta)) * (dt / 2)
            if beta:
                p = p * damp
        if (s_ + 1) % obs == 0:                       # Rhythm: firm anchors read their firm; top anchor reads firm anchors
            e = np.exp(1j * thr)
            zf = (e @ onehot.T) / (n / m)
            rf = np.abs(zf); ef = np.angle(zf * np.exp(-1j * af))
            af = af + eta * rf * ef; wf = wf + k_i * rf * ef
            if mode == "top":
                zT = np.exp(1j * (af - roles[None, :])).mean(axis=1)
                rT = np.abs(zT); eT = np.angle(zT * np.exp(-1j * aT))
                aT = aT + eta * rT * eT; wT = wT + k_i * rT * eT
        if (s_ + 1) % rec == 0 and window[0] <= t <= window[1] + 1e-9:
            e = np.exp(1j * theta)
            Z.append(e @ onehot.T); R.append(np.abs(e.mean(axis=1))); OF.append(Of.copy()); OTr.append(OT.copy()); T.append(t)
    return {"Z": np.array(Z), "r": np.array(R), "Of": np.array(OF), "OT": np.array(OTr), "t": np.array(T), "w_h": w_h, "G_f": G_f}
