import numpy as np

from mct import imperfect as imp
from mct import mosaic, nested, tier_a


def th0(S=2, n=40, seed=0):
    return np.random.default_rng(seed).uniform(0, 2 * np.pi, (S, n))


def test_sampled_holds_between_rounds():
    t0 = th0(); R = imp.Reports({"kind": "sampled", "round_tu": 0.5}, t0, [1, 2], 0.01)
    t1 = t0 + 1.0
    assert np.array_equal(R.step(0, t1), t0)                    # not a round step: still the initial table
    assert np.array_equal(R.step(49, t1), t1)                   # round step (50th): refreshed


def test_quantize_noise_bias_drop_delay():
    t0 = th0(); seeds = [1, 2]
    q = imp.Reports({"kind": "quantize", "level": 8}, t0, seeds, 0.01).step(49, t0)
    assert np.allclose(np.mod(q / (2 * np.pi / 8), 1), 0) or np.allclose(np.mod(q / (2 * np.pi / 8) + 1e-9, 1), 0, atol=1e-6)
    n_ = imp.Reports({"kind": "noise", "level": 0.6}, t0, seeds, 0.01).step(49, t0)
    assert 0.4 < np.std(n_ - t0) < 0.8
    B = imp.Reports({"kind": "bias", "level": 0.6, "frac": 0.25}, t0, seeds, 0.01)
    b = B.step(49, t0)
    assert np.allclose((b - t0)[B.biased], 0.6) and np.allclose((b - t0)[~B.biased], 0) and B.biased.sum(axis=1).tolist() == [10, 10]
    Dr = imp.Reports({"kind": "drop", "level": 1.0}, t0, seeds, 0.01)
    assert np.array_equal(Dr.step(49, t0 + 1), t0)              # every report lost: the old table is kept
    De = imp.Reports({"kind": "delay", "level": 1.0}, t0, seeds, 0.01)   # two rounds late
    De.step(49, t0 + 1); De.step(99, t0 + 2)
    assert np.array_equal(De.step(149, t0 + 3), t0 + 1)


def test_async_view_refreshes_at_the_stated_rate():
    V = imp.Views({"kind": "async", "level": 1.0}, np.zeros((1, 2000)), [3], 0.01)
    v = V.step(np.ones((1, 2000)))
    assert 0.005 < v.mean() < 0.02                               # about dt / level of agents refresh per step


def test_sparse_modules_match_total_weight_and_degree():
    pairs, w = tier_a.modular_sparse_edges(256, 3.0, 4, 8, 5)
    lab = np.arange(256) % 4
    assert np.all(lab[pairs[:, 0]] == lab[pairs[:, 1]])         # no cross-firm links
    assert abs(len(pairs) * w - 3.0 * 255 / 2) < 1e-9           # matched total weight
    assert 6.5 < 2 * len(pairs) / 256 < 9.5                     # mean degree about 8


def test_ideal_channel_options_leave_models_unchanged():
    a = nested.run(64, 3.0, 0.3, 0.5, 1.0, 0.1, [1], mode="top", kappa=1.0, run_tu=5)
    b = nested.run(64, 3.0, 0.3, 0.5, 1.0, 0.1, [1], mode="top", kappa=1.0, run_tu=5, reports=None, views=None, order=2, within="all")
    assert np.array_equal(a["Z"], b["Z"])
    c = mosaic.run("swing", 64, [1], b=2, tau=0.1, D=0.15, run_tu=5, centre="two_part")
    d = mosaic.run("swing", 64, [1], b=2, tau=0.1, D=0.15, run_tu=5, centre="two_part", order=2, local=None, reading="centroid")
    assert np.array_equal(c["phi"], d["phi"])


def test_shared_views_refresh_together_with_same_mean_age():
    import numpy as np
    from mct.imperfect import Views
    S, n, dt, lev = 2, 50, 0.01, 1.0
    for kind in ("async", "shared"):
        v = Views({"kind": kind, "level": lev}, np.zeros((S, n)), [1, 2], dt)
        ages = np.zeros((S, n)); acc = []
        for k in range(20000):
            c = np.full((S, n), float(k))
            out = v.step(c)
            acc.append((c - out).mean() * dt)
            if kind == "shared":
                assert np.all(out == out[:, :1])          # everyone holds the same copy
        assert abs(np.mean(acc[2000:]) - lev) < 0.15      # mean age ≈ mean refresh interval
