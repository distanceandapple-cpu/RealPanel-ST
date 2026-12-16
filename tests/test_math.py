"""Unit tests for frozen mathematical primitives."""

import numpy as np

from realpanel_st.math import choice, exact_sign_flip, holm, interval, paired_block_weights, rng


def test_deterministic_rng():
    a = rng("Human_Breast", "bootstrap", "0.5").integers(100, size=10)
    b = rng("Human_Breast", "bootstrap", "0.5").integers(100, size=10)
    np.testing.assert_array_equal(a, b)


def test_choice_ties():
    v = np.array([[0.1, 0.5, 0.5], [0.2, 0.8, 0.1]])
    w = choice(v)
    np.testing.assert_allclose(w[0], [0.0, 0.5, 0.5])
    np.testing.assert_allclose(w[1], [0.0, 1.0, 0.0])


def test_holm_monotonic():
    p = np.array([0.01, 0.04, 0.03, 0.20])
    adj = holm(p)
    np.testing.assert_allclose(adj, [0.04, 0.09, 0.09, 0.20])


def test_exact_sign_flip():
    res = exact_sign_flip([1.0, -1.0, 0.0])
    assert res["total_patterns"] == 8
    assert res["tail_patterns"] == 8
    assert res["nonzero_groups"] == 2
    assert res["p_raw"] == 1.0


def test_interval_and_block_weights():
    lo, hi = interval(np.arange(101))
    assert 0 <= lo < hi <= 100
    w = paired_block_weights([0, 0, 1, 1, 2], seed=17, n_boot=50)
    assert w.shape == (50, 5)
    np.testing.assert_allclose(w.sum(axis=1), 1.0)
