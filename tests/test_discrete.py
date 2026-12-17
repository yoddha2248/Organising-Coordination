import numpy as np

from mct import discrete as d


def test_speeds_truncated_and_reproducible():
    a = d.speeds(500, 0.5, 0.05, np.random.default_rng(3)); b = d.speeds(500, 0.5, 0.05, np.random.default_rng(3))
    assert np.array_equal(a, b) and a.min() >= 0.05 and a.max() <= 0.95


def test_prediction_terms():
    tot, kur, noise = d.predicted_kc(0.5, 0.05, 16)
    assert abs(tot - kur - noise) < 1e-12 and abs(noise - 2 * np.pi * 0.25 / 16) < 1e-12 and 0.09 < kur < 0.1


def test_uncoupled_pace_and_chance_handoffs():
    o = d.run(256, 0.0, [1, 2], L=8, ready=1, rounds=1500, window=(500, 1500))
    pace = o["attempts"] * 8
    assert np.all(np.abs(pace - 0.5) < 0.03)                 # natural pace ~ mean speed
    sf = o["handoff"] / o["attempts"]
    assert np.all(np.abs(sf - 3 / 8) < 0.04)                 # ready window +-1 of 8 steps: chance 3/8
    assert np.all(o["r"] < 0.2)


def test_strong_board_coupling_locks():
    o = d.run(128, 1.0, [1], L=16, ready=2, rounds=2000, window=(1000, 2000))
    assert o["r"][0] > 0.9 and (o["handoff"] / o["attempts"])[0] > 0.9


def test_centre_timing_no_pace_bias():
    o = d.run(128, 0.5, [1], L=16, ready=2, rounds=4000, window=(3000, 4000), centre=dict(K_P=0.05, K_I=0.002, leak=0.0))
    assert abs(o["attempts"][0] * 16 - 0.5) < 0.03          # a pace-tracking centre does not drive the team faster
