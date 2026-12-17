import numpy as np

from mct import tier_a






def test_topologies_match_total_coupling():
    n, K = 32, 2.0
    tot = tier_a.w_all_to_all(n, K).sum()
    assert np.isclose(tier_a.w_star(n, K).sum(), tot)
    assert np.isclose(tier_a.w_modular(n, K, 4).sum(), tot)








def test_mean_field_equals_full_all_to_all():
    a = tier_a.run({"topology": "all_to_all", "n": 24, "K": 1.7, "spread": 0.3, "beta": 0.2, "steps": 300, "mean_field": True}, seed=5)
    b = tier_a.run({"topology": "all_to_all", "n": 24, "K": 1.7, "spread": 0.3, "beta": 0.2, "steps": 300, "mean_field": False}, seed=5)
    assert np.allclose(a["theta"], b["theta"], atol=1e-9) and np.allclose(a["energy"], b["energy"], atol=1e-9)
    c = tier_a.run({"topology": "all_to_all", "n": 24, "K": 1.7, "spread": 0.3, "order": 1, "steps": 200, "dt": 0.05}, seed=5)
    d = tier_a.run({"topology": "all_to_all", "n": 24, "K": 1.7, "spread": 0.3, "order": 1, "steps": 200, "dt": 0.05, "mean_field": False}, seed=5)
    assert np.allclose(c["theta"], d["theta"], atol=1e-9)


def test_batch_mean_field_equals_single_runs():
    TH, R = tier_a.run_batch_mf(32, 1.3, 0.5, 1.0, 0.01, 500, [3, 7], record_every=10)
    for i, sd in enumerate([3, 7]):
        o = tier_a.run({"topology": "all_to_all", "n": 32, "K": 1.3, "spread": 0.5, "beta": 1.0, "freq_sampling": "random",
                        "dt": 0.01, "steps": 500, "record_every": 10}, sd)
        assert np.allclose(TH[:, i], o["theta"], atol=1e-9) and np.allclose(R[:, i], o["r"], atol=1e-12)


def test_graph_batch_all_to_all_equals_mean_field():
    f, _ = tier_a.make_field("all_to_all", 32, 1.3, [3, 7])
    R, T, _ = tier_a.run_batch_graph(f, 32, 0.5, 1.0, 0.01, 500, [3, 7], record_every=10)
    _, R2 = tier_a.run_batch_mf(32, 1.3, 0.5, 1.0, 0.01, 500, [3, 7], record_every=10)
    assert np.allclose(R, R2, atol=1e-9)


def test_modular_lambda_field_equals_dense():
    n, K, seeds = 40, 2.0, [1, 2]
    f, links = tier_a.make_field("modular_lambda", n, K, seeds, m=4, lam=0.2, d_out=2)
    rng = np.random.default_rng(0); e = np.exp(1j * rng.uniform(0, 6.3, (2, n)))
    for i, sd in enumerate(seeds):
        W = tier_a.w_modular_lambda(n, K, 4, 0.2, 2, sd)
        assert np.allclose(f(e)[i], W @ e[i]) and np.isclose(W.sum() / 2, K * (n - 1) / 2) and links[i] == int((W > 0).sum() // 2)


def test_star_and_random_fields_equal_dense():
    n, K, seeds = 30, 1.5, [4, 5]
    rng = np.random.default_rng(1); e = np.exp(1j * rng.uniform(0, 6.3, (2, n)))
    f, _ = tier_a.make_field("star", n, K, seeds)
    assert np.allclose(f(e), e @ tier_a.w_star(n, K).T)
    f, links = tier_a.make_field("random_matched", n, K, seeds, n_edges=[50, 50])
    for i, sd in enumerate(seeds):
        pr, w = tier_a.random_matched_edges(n, K, 50, sd)
        W = np.zeros((n, n)); W[pr[:, 0], pr[:, 1]] = W[pr[:, 1], pr[:, 0]] = w
        assert np.allclose(f(e)[i], W @ e[i]) and np.isclose(W.sum() / 2, K * (n - 1) / 2)
