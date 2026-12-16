"""Frozen statistical primitives for RealPanel-ST benchmark reproduction."""

from __future__ import annotations

import hashlib
from itertools import combinations, product
from math import fsum

import numpy as np

SEED = 20261109
TOL = 1e-12


def rng(*parts):
    raw = hashlib.sha256("|".join(map(str, (SEED, *parts))).encode()).digest()
    return np.random.default_rng(int.from_bytes(raw[:8], "little"))


def interval(x, alpha: float = 0.05):
    x = np.asarray(x)
    a = x[np.isfinite(x)]
    return tuple(np.quantile(a, [alpha / 2, 1 - alpha / 2])) if len(a) else (np.nan, np.nan)


def choice(v):
    ties = np.abs(v - v.max(axis=-1, keepdims=True)) <= TOL
    return ties / ties.sum(axis=-1, keepdims=True)


def holm(x):
    a = np.asarray(x, dtype=float)
    j = np.argsort(a)
    v = np.minimum(1, np.maximum.accumulate(a[j] * np.arange(len(a), 0, -1)))
    r = np.empty(len(a))
    r[j] = v
    return r


def exact_sign_flip(contributions):
    observed = fsum(contributions)
    candidates = (
        fsum(sign * value for sign, value in zip(signs, contributions))
        for signs in product((1, -1), repeat=len(contributions))
    )
    total = 2 ** len(contributions)
    tail = sum(abs(value) >= abs(observed) - TOL for value in candidates)
    active = sum(abs(value) > TOL for value in contributions)
    return dict(
        effect=observed,
        total_patterns=total,
        tail_patterns=tail,
        p_raw=tail / total,
        nonzero_groups=active,
        best_possible_two_sided_p=min(1.0, 2.0 ** (1 - active)),
    )


def paired_block_weights(blocks, seed: int, n_boot: int = 10000) -> np.ndarray:
    """Generate paired target-block bootstrap weights of shape ``(n_boot, n_targets)``."""
    _, inverse = np.unique(blocks, return_inverse=True)
    n_blocks = int(inverse.max()) + 1
    draws = np.random.default_rng(seed).integers(n_blocks, size=(n_boot, n_blocks))
    counts = np.zeros((n_boot, n_blocks), dtype=np.float64)
    np.add.at(counts, (np.repeat(np.arange(n_boot), n_blocks), draws.ravel()), 1.0)
    expanded = counts[:, inverse]
    return expanded / expanded.sum(axis=1, keepdims=True)


def simultaneous_pairwise_intervals(matrix: np.ndarray, weights: np.ndarray, alpha: float = 0.05):
    """Compute within-depth pointwise and max-t simultaneous intervals over all method pairs.

    Args:
        matrix: Array of shape ``(n_targets, n_methods)``.
        weights: Bootstrap weight matrix of shape ``(n_boot, n_targets)``.
        alpha: Family-wise error rate (default 0.05).

    Returns:
        Dictionary containing ``means``, ``boot``, ``pairs``, ``delta``,
        ``pointwise_lo``, ``pointwise_hi``, ``simultaneous_lo``, ``simultaneous_hi``,
        and ``critical``.
    """
    means = matrix.mean(axis=0)
    boot = weights @ matrix
    pairs = list(combinations(range(matrix.shape[1]), 2))
    left, right = np.array(pairs).T
    delta = means[left] - means[right]
    draws = boot[:, left] - boot[:, right]
    deviations = draws - delta
    se = deviations.std(axis=0, ddof=1)
    scaled = np.divide(deviations, se, out=np.zeros_like(deviations), where=se > 0)
    critical = float(np.quantile(np.max(np.abs(scaled), axis=1), 1.0 - alpha))
    pw_lo = np.quantile(draws, alpha / 2, axis=0)
    pw_hi = np.quantile(draws, 1.0 - alpha / 2, axis=0)
    sim_lo = delta - critical * se
    sim_hi = delta + critical * se
    return dict(
        means=means,
        boot=boot,
        pairs=pairs,
        delta=delta,
        se=se,
        critical=critical,
        pointwise_lo=pw_lo,
        pointwise_hi=pw_hi,
        simultaneous_lo=sim_lo,
        simultaneous_hi=sim_hi,
    )
