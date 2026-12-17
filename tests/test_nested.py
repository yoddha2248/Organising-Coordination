import numpy as np
from mct import centre as ce, nested as ne


def test_single_firm_equals_ce2_centre():
    n, K, lam = 32, 3.0, 0.3
    G = lam * K * (n - 1) / 2
    c = {"sensing": "observe", "obs_tu": 0.5, "K_P": 0.2, "K_I": 0.1, "leak": 0.0,
         "body": {"M": 1.0, "beta_c": 1.0, "gamma": 0.5 * G, "dw": 0.0}}
    a = ce.run(n, K, lam, 0.5, 1.0, 0.0, [3, 4], c, m=1, run_tu=20, window=(0, 20), record_tu=0.25)
    b = ne.run(n, K, lam, 0.5, 1.0, 0.0, [3, 4], mode="separate", m=1, run_tu=20, window=(0, 20), record_tu=0.25)
    assert np.allclose(a["r"], b["r"], atol=1e-10) and np.allclose(a["c"], b["Of"][:, :, 0], atol=1e-10)


def test_top_with_zero_kappa_is_separate():
    kw = dict(run_tu=15, window=(0, 15))
    a = ne.run(32, 3.0, 0.3, 0.5, 1.0, 0.1, [1], mode="top", kappa=0.0, **kw)
    b = ne.run(32, 3.0, 0.3, 0.5, 1.0, 0.1, [1], mode="separate", **kw)
    assert np.allclose(a["r"], b["r"], atol=1e-12)
