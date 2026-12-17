import numpy as np
from mct import centre as ce, coordination as co


def test_rhythm_member_equals_coordination_T3b():
    kw = dict(run_tu=30, window=(0, 30))
    a = ce.run(48, 3.0, 0.3, 0.5, 1.0, 0.1, [5, 6], ce.RHYTHM(), **kw)
    b = co.run("T3b", 48, 3.0, 0.3, 0.5, 1.0, 0.1, [5, 6], **kw)
    assert np.allclose(a["r"], b["r"], atol=1e-10) and np.allclose(a["w"], b["omega_a"], atol=1e-12)
    a0 = ce.run(48, 3.0, 0.3, 0.5, 1.0, 0.1, [5], ce.RHYTHM(k_i=0.0), **kw)
    b0 = co.run("T3a", 48, 3.0, 0.3, 0.5, 1.0, 0.1, [5], **kw)
    assert np.allclose(a0["r"], b0["r"], atol=1e-10)


def test_hub_member_matches_physical_hub():
    # same ODE, different integrators: agree to integration error, which shrinks with dt
    errs = []
    for dt in (0.004, 0.002):
        kw = dict(run_tu=20, window=(0, 20), dt=dt)
        a = ce.run(32, 3.0, 0.3, 0.5, 1.0, 0.1, [2], ce.HUB(), **kw)
        b = co.run("T2", 32, 3.0, 0.3, 0.5, 1.0, 0.1, [2], **kw)
        errs.append(np.abs(a["r"] - b["r"]).max())
    assert errs[1] < 0.02 and errs[1] < errs[0]


def test_body_without_anchor_is_the_hub():
    inert = {"sensing": "observe", "obs_tu": None, "K_P": 0.0, "K_I": 0.0, "leak": 0.0,
             "body": {"M": 1.0, "beta_c": 1.0, "gamma": 0.0, "dw": 0.0}}
    kw = dict(run_tu=20, window=(0, 20), dt=0.002)
    a = ce.run(32, 3.0, 0.3, 0.5, 1.0, 0.1, [2], inert, **kw)
    b = ce.run(32, 3.0, 0.3, 0.5, 1.0, 0.1, [2], ce.HUB(), **kw)
    assert np.abs(a["r"] - b["r"]).max() < 0.01
