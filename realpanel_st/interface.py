"""Frozen query construction, leakage audit, count thinning, and scoring interface."""

from __future__ import annotations

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata


def strlist(x):
    return [v.decode() if isinstance(v, bytes) else str(v) for v in x]


def dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def normalize(x):
    x = sparse.csr_matrix(x, dtype=np.float64)
    total = np.asarray(x.sum(1)).ravel()
    fac = np.divide(1e4, total, out=np.zeros_like(total), where=total > 0)
    x = (sparse.diags(fac) @ x).tocsr()
    x.data = np.log1p(x.data)
    return x


def prepared_ranks(y):
    a = rankdata(np.asarray(y), axis=0)
    a -= a.mean(0)
    length = np.sqrt((a * a).sum(0))
    return a, length


def correlate(y, p, prepared=None):
    y = dense(y)
    p = dense(p)
    if y.shape != p.shape or not np.isfinite(y).all() or not np.isfinite(p).all():
        raise ValueError("invalid finite prediction/truth shape")
    a, an = prepared if prepared is not None else prepared_ranks(y)
    b, bn = prepared_ranks(p)
    den = an * bn
    v = np.divide((a * b).sum(0), den, out=np.zeros(y.shape[1]), where=den > 0)
    return np.clip(v, -1, 1), an == 0, bn == 0


def inspect_query(path, hidden, development=(), expected_genes=None):
    issues = []
    with h5py.File(path, "r") as h:
        g = h["var"]
        gs = strlist(g[g.attrs["_index"]][:])
        obscols = strlist(h["obs"].attrs.get("column-order", []))
        if set(obscols) - {"sample_id", "donor_id", "section_id"}:
            issues.append("forbidden_obs")
        if set(h.get("obsm", {})) - {"spatial"}:
            issues.append("forbidden_obsm")
        for k in ["layers", "uns", "obsp", "varm", "varp"]:
            if len(h.get(k, {})):
                issues.append("nonempty_" + k)
        if "raw" in h:
            issues.append("raw_present")
        if set(gs) & set(hidden):
            issues.append("hidden_target_visible")
        if set(gs) & set(development):
            issues.append("development_target_visible")
        if len(gs) != len(set(gs)):
            issues.append("duplicate_genes")
        if expected_genes is not None and gs != list(expected_genes):
            issues.append("panel_order_mismatch")
    return dict(passed=not issues, issues=issues, features=len(gs), obs_fields=obscols)


def clean_object(source, panel=None, unit_ids=None, normalize_counts=False):
    """Explicit mask on supplied source; no implicit variable or unit intersection."""
    if not source.obs_names.is_unique or not source.var_names.is_unique:
        raise ValueError("source axis IDs must be unique")
    panel = source.var_names.tolist() if panel is None else list(panel)
    unit_ids = source.obs_names.tolist() if unit_ids is None else list(unit_ids)
    if len(panel) != len(set(panel)) or len(unit_ids) != len(set(unit_ids)):
        raise ValueError("duplicate requested IDs")
    if not set(panel) <= set(source.var_names) or not set(unit_ids) <= set(source.obs_names):
        raise ValueError("requested ID missing; no silent intersection")
    z = source[unit_ids, panel]
    x = sparse.csr_matrix(z.X)
    if not np.isfinite(x.data).all():
        raise ValueError("nonfinite input")
    if normalize_counts:
        if (x.data < 0).any() or not np.equal(x.data, np.rint(x.data)).all():
            raise ValueError("counts must be nonnegative integers")
        x = normalize(x)
    a = ad.AnnData(
        x.copy(),
        obs=pd.DataFrame(index=pd.Index(unit_ids, name="unit_id")),
        var=pd.DataFrame(index=pd.Index(panel, name="gene_id")),
    )
    if "spatial" in z.obsm:
        xy = np.asarray(z.obsm["spatial"])
        assert len(xy) == len(unit_ids) and np.isfinite(xy).all()
        a.obsm["spatial"] = xy.copy()
    return a


def thin_counts(x, gene_prob, unit_prob, seed, scale=1.0, clip=None):
    x = sparse.csr_matrix(x)
    g = np.asarray(gene_prob, dtype=float)
    u = np.asarray(unit_prob, dtype=float)
    if g.shape != (x.shape[1],) or u.shape != (x.shape[0],):
        raise ValueError("probability shape mismatch")
    if not np.isfinite(x.data).all() or (x.data < 0).any() or not np.equal(x.data, np.rint(x.data)).all():
        raise ValueError("counts must be finite nonnegative integers")
    rows = np.repeat(np.arange(x.shape[0]), np.diff(x.indptr))
    p = g[x.indices] * u[rows] * scale
    if clip is not None:
        p = np.clip(p, *clip)
    if not np.isfinite(p).all() or (p < 0).any() or (p > 1).any():
        raise ValueError("probability outside[0,1]")
    y = x.copy()
    y.data = np.random.default_rng(seed).binomial(x.data.astype(np.int64), p).astype(np.int64)
    y.eliminate_zeros()
    return y


def align_arrays(prediction, truth, gene_order):
    if len(gene_order) != len(set(gene_order)) or not len(gene_order):
        raise ValueError("target list must be nonempty and unique")
    if (
        not prediction.obs_names.is_unique
        or not truth.obs_names.is_unique
        or not prediction.var_names.is_unique
        or not truth.var_names.is_unique
    ):
        raise ValueError("duplicate unit/gene IDs")
    if set(prediction.obs_names) != set(truth.obs_names):
        raise ValueError("prediction/truth unit-ID sets differ")
    if not set(gene_order) <= set(truth.var_names) or not set(gene_order) <= set(prediction.var_names):
        raise ValueError("required target missing; fixed target denominator cannot change")
    y = dense(truth[:, gene_order].X)
    p = dense(prediction[truth.obs_names, gene_order].X)
    return y, p


def score_objects(
    prediction,
    truth,
    gene_order,
    run_id="standalone",
    gene_map=None,
    unit_map=None,
    prepared=None,
    scope="fixed_units",
    sample_id="unknown",
    donor_id="unknown",
):
    y, p = align_arrays(prediction, truth, gene_order)
    v, ct, cp = correlate(y, p, prepared)
    mapping = gene_map or {g: dict(gene_id=g, mapping_status="source_identifier") for g in gene_order}
    rows = []
    for j, g in enumerate(gene_order):
        reason = (
            "constant_truth_and_prediction_zero_by_frozen_policy"
            if ct[j] and cp[j]
            else "constant_truth_zero_by_frozen_policy"
            if ct[j]
            else "constant_prediction_zero_by_frozen_policy"
            if cp[j]
            else "ok"
        )
        rows.append(
            dict(
                run_id=run_id,
                sample_id=sample_id,
                donor_id=donor_id,
                gene_id=mapping[g]["gene_id"],
                source_gene_id=g,
                metric="spearman",
                value=float(v[j]),
                validity_reason=reason,
                valid=True,
                constant_truth=bool(ct[j]),
                constant_prediction=bool(cp[j]),
                units=truth.n_obs,
                n_targets_fixed=len(gene_order),
                evaluation_scope=scope,
                mapping_status=mapping[g]["mapping_status"],
            )
        )
    return rows, v, ct, cp
