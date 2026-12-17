"""Tier A: generalized Kuramoto-XY for MCT sweeps (size N, frequency spread, topology, coupling K, damping).

Extension of the reference port (prototype.py). With omega = 0, damping = 0 and the ring coupling
matrix it reproduces the reference L0 step exactly (tests/test_tier_a.py). Additions, each off by default:
  - natural frequencies omega_i (jaggedness): constant torque, so the lifted energy is not conserved
  - damping beta: second-order Kuramoto with inertia, needed for steady states when omega != 0
  - order=1: first-order (overdamped) Kuramoto, used only by validation gate G0b (textbook K_c = 2*gamma_lorentz)
  - topology builders: rings (reference), all_to_all, star (hub = coordinator), modular (federated clusters)
Rhythm (L1) and the repaired modal self (L2, energy-budgeted; D7) are available on the ring topology.

    run(config, seed) -> {"theta": (T, n) phases, "r": (T,), "energy": (T,) or None, "meta": {...}}
"""
from __future__ import annotations

import numpy as np

class _Unreleased:  # the reference ring prototype ships with its own release (in preparation)
    def __getattr__(self, k):
        raise NotImplementedError("the 'rings' topology belongs to the prototype release (in preparation)")


ref = _Unreleased()


# ---------------------------------------------------------------- topologies (symmetric W, zero diagonal)
def w_rings(P: ref.Params | None = None) -> np.ndarray:
    """Reference topology: K rings of N nodes, J_eff within ring, J_inter node-by-node across rings."""
    P = P or ref.Params()
    n = P.K * P.N
    W = np.zeros((n, n))
    Jeff = P.jeff()
    for k in range(P.K):
        s = slice(k * P.N, (k + 1) * P.N)
        W[s, s] = Jeff
        for l in range(P.K):
            if l != k:
                W[k * P.N + np.arange(P.N), l * P.N + np.arange(P.N)] = P.J_inter
    return W


def w_all_to_all(n: int, K: float) -> np.ndarray:
    W = np.full((n, n), K / n)
    np.fill_diagonal(W, 0.0)
    return W


def w_star(n: int, K: float) -> np.ndarray:
    """One hub (node 0) coupled to everyone; leaves couple only to the hub. Edge weight scaled to match total coupling of all_to_all."""
    W = np.zeros((n, n))
    W[0, 1:] = W[1:, 0] = K / 2  # n-1 edges carrying the all_to_all total K(n-1)/2
    return W


def w_modular(n: int, K: float, m: int, p_out: float = 0.1, seed: int = 0) -> np.ndarray:
    """m equal clusters, all-to-all inside; a fraction p_out of cross-cluster pairs linked. Total weight matched to all_to_all."""
    rng = np.random.default_rng(seed)
    lab = np.arange(n) % m
    A = (lab[:, None] == lab[None, :]).astype(float)
    cross = np.triu(rng.random((n, n)) < p_out, 1)
    A = np.maximum(A, cross + cross.T)
    np.fill_diagonal(A, 0.0)
    target = K / n * n * (n - 1)
    return A * (target / A.sum()) if A.sum() else A


class MeanField:
    """All-to-all coupling K/n with zero diagonal, represented by K only (exactly equal to w_all_to_all; G0)."""
    def __init__(self, n, K):
        self.n, self.K = n, K
        self.shape = (n, n)

    def sum(self):
        return self.K * (self.n - 1)


# ---------------------------------------------------------------- dynamics
def grad(theta, W, anchor=None, center_idx=None, gamma=0.0):
    if isinstance(W, MeanField):                      # all-to-all K/n: exact O(n) form, sum_j (K/n) sin(θi−θj) = K Im(e^{iθi} z̄)
        z = np.exp(1j * theta).mean()
        return W.K * np.imag(np.exp(1j * theta) * np.conj(z))
    d = theta[:, None] - theta[None, :]
    g = (W * np.sin(d)).sum(axis=1)
    if anchor is not None and center_idx is not None:
        g[center_idx] += gamma * np.sin(theta[center_idx] - anchor)
    return g


def energy(theta, p, W, anchor=None, center_idx=None, gamma=0.0):
    if isinstance(W, MeanField):                      # -½ Σ_ij (K/n) cos(θi−θj) = -(K n/2)|z|² + K/2 (diagonal i = j excluded)
        n = theta.size
        return float(0.5 * (p ** 2).sum() - 0.5 * W.K * n * abs(np.exp(1j * theta).mean()) ** 2 + 0.5 * W.K)
    d = theta[:, None] - theta[None, :]
    v = -0.5 * (W * np.cos(d)).sum()
    if anchor is not None and center_idx is not None:
        v -= gamma * np.cos(theta[center_idx] - anchor).sum()
    return float(0.5 * (p ** 2).sum() + v)


def step2(theta, p, W, omega, beta, dt, anchor=None, center_idx=None, gamma=0.0):
    """Second-order: damped Störmer-Verlet (exact damping half-steps around the leapfrog). beta=0, omega=0 -> reference."""
    if beta:
        p = p * np.exp(-beta * dt / 2)
    p = p + (omega - grad(theta, W, anchor, center_idx, gamma)) * (dt / 2)
    theta = np.mod(theta + p * dt, 2 * np.pi)
    p = p + (omega - grad(theta, W, anchor, center_idx, gamma)) * (dt / 2)
    if beta:
        p = p * np.exp(-beta * dt / 2)
    return theta, p


def step1(theta, W, omega, dt):
    """First-order Kuramoto (Heun). Only for validation against textbook results."""
    f = lambda th: omega - grad(th, W)
    k1 = f(theta)
    k2 = f(theta + dt * k1)
    return np.mod(theta + dt * (k1 + k2) / 2, 2 * np.pi)


def lorentzian(n, spread, rng, sampling="quantile"):
    if spread == 0:
        return np.zeros(n)
    if sampling == "random":                        # P1: genuine Cauchy draws (finite-size scatter included)
        return spread * np.tan(np.pi * (rng.random(n) - 0.5))
    q = (np.arange(n) + 0.5) / n                    # deterministic quantiles: lower variance in K_c estimates
    w = spread * np.tan(np.pi * (q - 0.5))
    return rng.permutation(w)


def build_w(cfg: dict, seed: int) -> np.ndarray:
    topo = cfg.get("topology", "rings")
    n, K = cfg.get("n", 21), cfg.get("K", 1.0)
    if topo == "rings":
        return w_rings(ref.Params(**cfg.get("ring_params", {})))
    if topo == "all_to_all":
        return MeanField(n, K) if cfg.get("mean_field", True) else w_all_to_all(n, K)
    if topo == "star":
        return w_star(n, K)
    if topo == "modular":
        return w_modular(n, K, cfg.get("modules", 4), cfg.get("p_out", 0.1), seed)
    raise ValueError(f"unknown topology {topo}")


def run(config: dict, seed: int) -> dict:
    """Run one configuration. Keys: topology, n, K, spread, freq_dist, beta, order (1|2), dt, steps, rhythm (bool), modal_self (bool), record_every."""
    cfg = dict(config)
    rng = np.random.default_rng(seed)
    W = build_w(cfg, seed)
    n = W.shape[0]
    dt, steps, every = cfg.get("dt", 0.01), cfg.get("steps", 3000), cfg.get("record_every", 1)
    omega = lorentzian(n, cfg.get("spread", 0.0), rng, cfg.get("freq_sampling", "quantile")) if cfg.get("freq_dist", "lorentzian") == "lorentzian" else np.zeros(n)
    order, beta = cfg.get("order", 2), cfg.get("beta", 0.0)
    rings = cfg.get("topology", "rings") == "rings"
    P = ref.Params(**cfg.get("ring_params", {})) if rings else None
    if rings and cfg.get("reference_init", True):
        th0, p0, anchor = ref.init(P, seed)
        theta, p = th0.ravel(), p0.ravel()
        center_idx = np.array([k * P.N + P.center for k in range(P.K)])
        gamma = P.gamma
    else:
        theta, p = rng.uniform(0, 2 * np.pi, n), np.zeros(n)
        anchor, center_idx, gamma = None, None, 0.0
    vim = cfg.get("rhythm", False) and rings
    modal = cfg.get("modal_self", False) and rings
    prior = anchor
    TH, R, E, A = [], [], [], []
    for t in range(steps):
        if order == 1:
            theta = step1(theta, W, omega, dt)
        else:
            theta, p = step2(theta, p, W, omega, beta, dt, anchor, center_idx, gamma)
        if modal and order == 2 and t % P.eig_every == 0:
            th2, p2, _ = ref.apply_modal_self(theta.reshape(P.K, P.N), p.reshape(P.K, P.N), anchor, P, P.jeff(), W)
            theta, p = th2.ravel(), p2.ravel()
        if vim and t % P.rhythm_every == 0:
            anchor, _, _ = ref.rhythm_update(theta.reshape(P.K, P.N), anchor, P, prior)
        if t % every == 0:
            TH.append(theta.copy())
            R.append(abs(np.exp(1j * theta).mean()))
            E.append(energy(theta, p, W, anchor, center_idx, gamma) if order == 2 else np.nan)
            A.append(anchor if anchor is not None else np.nan)
    return {"theta": np.array(TH), "r": np.array(R), "energy": np.array(E) if order == 2 else None,
            "anchor": np.array(A), "omega": omega,
            "meta": {"n": n, "seed": seed, "config": cfg, "edges_weight": float(W.sum() / 2)}}


def run_batch_mf(n, K, spread, beta, dt, steps, seeds, record_every=1, freq_sampling="random"):
    """All-to-all mean-field second-order runs for several seeds at once (P2.1). Initial conditions and frequencies are
    drawn exactly as run() draws them, so each row equals run({topology: all_to_all, ...}, seed) (tested).
    Returns theta records (T, S, n) and r records (T, S)."""
    S = len(seeds)
    omega = np.empty((S, n)); theta = np.empty((S, n))
    for i, sd in enumerate(seeds):
        rng = np.random.default_rng(sd)
        omega[i] = lorentzian(n, spread, rng, freq_sampling)
        theta[i] = rng.uniform(0, 2 * np.pi, n)
    p = np.zeros((S, n))
    damp = np.exp(-beta * dt / 2) if beta else 1.0

    def g(th):
        e = np.exp(1j * th)
        z = e.mean(axis=1, keepdims=True)
        return K * np.imag(e * np.conj(z))

    TH, R = [], []
    for t in range(steps):
        if beta:
            p = p * damp
        p = p + (omega - g(theta)) * (dt / 2)
        theta = np.mod(theta + p * dt, 2 * np.pi)
        p = p + (omega - g(theta)) * (dt / 2)
        if beta:
            p = p * damp
        if t % record_every == 0:
            TH.append(theta.copy())
            R.append(np.abs(np.exp(1j * theta).mean(axis=1)))
    return np.array(TH), np.array(R)


# ---------------------------------------------------------------- P3 (D41): federation topologies, append-only
GRAPH_SEED_OFFSET = 1_000_003   # graph randomness uses its own stream, so frequencies/initial phases match run_batch_mf


def modular_lambda_edges(n, K, m, lam, d_out, seed):
    """m equal modules (label i % m), all-to-all inside; each agent draws d_out partners in other modules (undirected,
    duplicates merged). A share lam of the total coupling weight K(n-1)/2 sits on cross links, 1 - lam inside.
    Returns (labels, w_in, cross_pairs (L_x, 2), w_x, L_in)."""
    lab = np.arange(n) % m
    sizes = np.bincount(lab, minlength=m)
    L_in = int((sizes * (sizes - 1) // 2).sum())
    total = K * (n - 1) / 2
    pairs = np.zeros((0, 2), int)
    if lam > 0 and d_out > 0:
        rng = np.random.default_rng(seed + GRAPH_SEED_OFFSET)
        s = set()
        for i in range(n):
            other = np.flatnonzero(lab != lab[i])
            for j in rng.choice(other, size=min(d_out, other.size), replace=False):
                s.add((min(i, j), max(i, j)))
        pairs = np.array(sorted(s), int)
    w_in = (1 - lam) * total / L_in if L_in else 0.0
    w_x = lam * total / len(pairs) if len(pairs) else 0.0
    return lab, w_in, pairs, w_x, L_in


def w_modular_lambda(n, K, m, lam, d_out, seed):
    """Dense matrix of modular_lambda_edges (for tests and small runs)."""
    lab, w_in, pairs, w_x, _ = modular_lambda_edges(n, K, m, lam, d_out, seed)
    W = (lab[:, None] == lab[None, :]).astype(float) * w_in
    np.fill_diagonal(W, 0.0)
    if len(pairs):
        W[pairs[:, 0], pairs[:, 1]] = W[pairs[:, 1], pairs[:, 0]] = w_x
    return W


def random_matched_edges(n, K, n_edges, seed):
    """Random graph with exactly n_edges distinct links, uniform weight, total weight K(n-1)/2 (matched-edge control)."""
    rng = np.random.default_rng(seed + 2 * GRAPH_SEED_OFFSET)
    iu = np.triu_indices(n, 1)
    pick = rng.choice(iu[0].size, size=n_edges, replace=False)
    pairs = np.stack([iu[0][pick], iu[1][pick]], axis=1)
    return pairs, K * (n - 1) / 2 / n_edges


def _sparse_block(pairs_list, w_list, n):
    """Block-diagonal sparse matrix over seeds (one graph per seed), symmetric."""
    from scipy import sparse
    rows, cols, vals = [], [], []
    for s, (pr, w) in enumerate(zip(pairs_list, w_list)):
        if len(pr):
            off = s * n
            rows += [pr[:, 0] + off, pr[:, 1] + off]; cols += [pr[:, 1] + off, pr[:, 0] + off]
            vals += [np.full(len(pr), w)] * 2
    S = len(pairs_list)
    if not rows:
        return sparse.csr_matrix((S * n, S * n))
    return sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(S * n, S * n))


def modular_sparse_edges(n, K, m, degree, seed):
    """BX.1 (D88): m equal modules (label i % m) with no cross links; inside each module a random graph in which each
    pair is linked with probability degree / (size - 1) (mean degree `degree`). The total weight K(n-1)/2 is spread
    equally over the links (matched total coupling with the all-to-all module). Returns (pairs (L, 2), w)."""
    lab = np.arange(n) % m
    rng = np.random.default_rng(seed + 3 * GRAPH_SEED_OFFSET)
    pairs = []
    for f in range(m):
        idx = np.flatnonzero(lab == f); sz = idx.size
        iu = np.triu_indices(sz, 1)
        keep = rng.random(iu[0].size) < min(degree / max(sz - 1, 1), 1.0)
        pairs.append(np.stack([idx[iu[0][keep]], idx[iu[1][keep]]], axis=1))
    pairs = np.concatenate(pairs) if pairs else np.zeros((0, 2), int)
    return pairs, K * (n - 1) / 2 / max(len(pairs), 1)


def make_field(topology, n, K, seeds, m=4, lam=0.0, d_out=2, n_edges=None, degree=8):
    """Return (field, links_per_seed): field(e) gives sum_j W_ij e_j for e of shape (S, n). Exact for each topology."""
    S = len(seeds)
    if topology == "all_to_all":
        return (lambda e: K / n * (e.sum(axis=1, keepdims=True) - e)), [n * (n - 1) // 2] * S
    if topology == "star":
        w = K / 2
        def f(e):
            out = np.empty_like(e)
            out[:, 0] = w * e[:, 1:].sum(axis=1); out[:, 1:] = w * e[:, :1]
            return out
        return f, [n - 1] * S
    if topology == "modular_lambda":
        eds = [modular_lambda_edges(n, K, m, lam, d_out, sd) for sd in seeds]
        lab, w_in = eds[0][0], eds[0][1]
        X = _sparse_block([d[2] for d in eds], [d[3] for d in eds], n)
        onehot = (lab[None, :] == np.arange(m)[:, None]).astype(float)        # (m, n)
        def f(e):
            Z = e @ onehot.T                                                   # (S, m) module sums
            return w_in * (Z[:, lab] - e) + (X @ e.reshape(-1)).reshape(S, n)
        return f, [d[4] + len(d[2]) for d in eds]
    if topology == "modular_sparse":
        prs = [modular_sparse_edges(n, K, m, degree, sd) for sd in seeds]
        X = _sparse_block([p for p, _ in prs], [w for _, w in prs], n)
        return (lambda e: (X @ e.reshape(-1)).reshape(S, n)), [len(p) for p, _ in prs]
    if topology == "random_matched":
        prs = [random_matched_edges(n, K, ne, sd) for sd, ne in zip(seeds, n_edges)]
        X = _sparse_block([p for p, _ in prs], [w for _, w in prs], n)
        return (lambda e: (X @ e.reshape(-1)).reshape(S, n)), list(n_edges)
    raise ValueError(topology)


def run_batch_graph(field, n, spread, beta, dt, steps, seeds, record_every=1, freq_sampling="random", window=None):
    """Second-order damped Störmer-Verlet for several seeds with a coupling field (make_field). Frequencies and initial
    phases are drawn exactly as run_batch_mf draws them. Phases are kept unwrapped. Returns r records (T, S), record
    times, and the mean frequency of every agent over `window` (tu) (S, n), or None."""
    S = len(seeds)
    omega = np.empty((S, n)); theta = np.empty((S, n))
    for i, sd in enumerate(seeds):
        rng = np.random.default_rng(sd)
        omega[i] = lorentzian(n, spread, rng, freq_sampling)
        theta[i] = rng.uniform(0, 2 * np.pi, n)
    p = np.zeros((S, n)); damp = np.exp(-beta * dt / 2) if beta else 1.0

    def g(th):
        e = np.exp(1j * th)
        return np.imag(e * np.conj(field(e)))

    R, T = [], []
    th_a = th_b = None; t_a = t_b = None
    for t in range(steps):
        if beta:
            p = p * damp
        p = p + (omega - g(theta)) * (dt / 2)
        theta = theta + p * dt
        p = p + (omega - g(theta)) * (dt / 2)
        if beta:
            p = p * damp
        tt = (t + 1) * dt
        if window is not None:
            if th_a is None and tt >= window[0]:
                th_a, t_a = theta.copy(), tt
            if tt <= window[1] + 1e-9:
                th_b, t_b = theta.copy(), tt
        if t % record_every == 0:
            R.append(np.abs(np.exp(1j * theta).mean(axis=1))); T.append(tt)
    freq = (th_b - th_a) / (t_b - t_a) if th_a is not None and t_b > t_a else None
    return np.array(R), np.array(T), freq


def cluster_hhi(freq_row, tol=0.01):
    """Frequency-locked clusters: sorted mean frequencies split where neighbours differ by more than tol.
    Returns (HHI = sum of squared shares, largest share)."""
    f = np.sort(freq_row); n = f.size
    cuts = np.flatnonzero(np.diff(f) > tol)
    sizes = np.diff(np.concatenate([[0], cuts + 1, [n]])) / n
    return float((sizes ** 2).sum()), float(sizes.max())
