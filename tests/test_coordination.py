import numpy as np
from mct import coordination as co, tier_a


def test_T1_equals_graph_batch_at_zero_tempo():
    seeds = [3, 4]
    o = co.run("T1", 32, 2.0, 0.2, 0.5, 0.0, 0.0, seeds, run_tu=20, window=(0, 20), record_tu=1.0)
    f, _ = tier_a.make_field("modular_lambda", 32, 2.0, seeds, m=4, lam=0.2, d_out=2)
    R, T, _ = tier_a.run_batch_graph(f, 32, 0.5, 1.0, 0.01, 2000, seeds, record_every=1)
    assert np.allclose(o["r"], R[99::100], atol=1e-9)


def test_tempo_shift_is_a_frame_change_for_peer_routes():
    # with no coordinator, a common tempo only rotates the frame: r is unchanged
    a = co.run("T1", 24, 2.0, 0.2, 0.5, 0.0, 0.0, [1], run_tu=30, window=(0, 30))
    b = co.run("T1", 24, 2.0, 0.2, 0.5, 1.3, 0.0, [1], run_tu=30, window=(0, 30))
    assert np.allclose(a["r"], b["r"], atol=1e-8)


def test_hub_conserves_energy_without_damping():
    o1 = co.run("T2", 16, 2.0, 0.3, 0.0, 0.0, 0.0, [2], beta=0.0, run_tu=5, window=(0, 5), dt=0.01)
    o2 = co.run("T2", 16, 2.0, 0.3, 0.0, 0.0, 0.0, [2], beta=0.0, run_tu=5, window=(0, 5), dt=0.005)
    assert np.allclose(o1["r"], o2["r"], atol=2e-3)


def test_measures_offsets():
    t = np.arange(200)[:, None]
    off = np.array([0.0, 1.0, 2.0, 2.5])
    Z = 8 * np.exp(1j * (0.3 * t + off[None, :]))
    m = co.measures(Z, 32)
    assert m["locked"] and np.isclose(m["yc"], (4 * 8) ** 2 / 32) and m["oci"] > 0.2
    m0 = co.measures(8 * np.exp(1j * 0.3 * t) * np.ones((1, 4)), 32)
    assert np.isclose(m0["oci"], 0, atol=1e-9) and np.isclose(m0["y"], m0["yc"])
