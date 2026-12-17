import numpy as np

from mct import channel as ch

KW = dict(N=32, K=[0.5, 2.0], seeds=[0, 1], run_tu=20.0, window=(0.0, 20.0))


def test_ideal_channel_equals_reference_both_semantics():
    ref = ch.reference(**KW)
    for sem in ("hold", "zero"):
        o = ch.run(**KW, semantics=sem)
        assert np.allclose(o["r"], ref["r"], atol=1e-12)


def test_zero_semantics_with_total_loss_is_uncoupled():
    o = ch.run(**KW, q=1.0, delta=0.0, semantics="zero")
    unc = ch.reference(N=32, K=[0.0, 0.0], seeds=[0, 1], run_tu=20.0, window=(0.0, 20.0))
    assert np.allclose(o["r"], unc["r"], atol=1e-12)


def test_channel_is_deterministic():
    a = ch.run(**KW, delta=0.5, q=0.3, tau=0.2); b = ch.run(**KW, delta=0.5, q=0.3, tau=0.2)
    assert np.array_equal(a["r"], b["r"])


def test_threshold_interpolation():
    assert ch.k_threshold(np.array([0, 1, 2.0]), np.array([0.1, 0.3, 0.7])) == 1.5
    assert ch.k_threshold(np.array([0, 1.0]), np.array([0.1, 0.2])) == float("inf")
