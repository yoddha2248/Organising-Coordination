import numpy as np
from mct import mosaic as mo


def test_frozen_without_spread_or_noise_synchronizes():
    o = mo.run("frozen", 64, [0, 1], s=0.0, run_tu=60)
    assert o["r"][-1].min() > 0.99


def test_swing_settles_at_the_two_wells():
    b = 2.0
    o = mo.run("swing", 64, [0], b=b, tau=0.0, D=0.0, run_tu=150, centre="two_part")
    phi = np.abs(o["phi"][-1, 0])
    assert abs(np.median(phi) - np.arccos(1 / b)) < 0.05


def test_recovery_measure_resolves_known_cases():
    o = mo.run("frozen", 64, [0, 1], s=0.3, run_tu=300, kick_at=150)
    rec = mo.recovery(o, 150)
    assert np.all(np.isfinite(rec)) and np.all(rec < 30)
    o2 = mo.run("frozen", 64, [0], s=0.3, run_tu=300)        # no kick: recovers immediately
    assert mo.recovery(o2, 150)[0] <= 15


def test_control_has_assigned_sides_without_tilt():
    o = mo.run("swing", 32, [3], b=2.0, tau=0.0, D=0.1, run_tu=40)
    st = mo.structure(o, (20, 40), 32)
    assert np.isfinite(st["preferred"][0]) and np.all(o["tilt"] == 0) and np.all(np.abs(o["sign"]) == 1)
