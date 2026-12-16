"""Standalone query construction, leakage audit, count thinning, and fixed-200-target scoring."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd

from .interface import clean_object, inspect_query, score_objects, thin_counts


def identifiers(path: Path, candidates, *, role=None):
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    if role is not None and "role" in frame:
        frame = frame[frame.role == role]
    for field in candidates:
        if field in frame:
            values = frame[field].tolist()
            if not values or "" in values or len(values) != len(set(values)):
                raise ValueError(f"{path}: selected identifiers must be nonempty and unique")
            return values
    raise ValueError(f"{path}: expected one of {candidates}")


def genes(path: Path | None, role="test_target"):
    return identifiers(path, ("source_gene_id", "symbol", "gene_id"), role=role) if path else []


def score_files(prediction: Path, truth: Path, targets: Path, output: Path):
    target_names = genes(targets)
    if len(target_names) != 200:
        raise ValueError("the fixed scoring protocol requires 200 targets")
    rows, values, _, _ = score_objects(ad.read_h5ad(prediction), ad.read_h5ad(truth), target_names)
    with output.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    mean_val = float(values.mean())
    print(f"Scored {len(rows)} targets; mean spatial Spearman = {mean_val:.12g}")
    return mean_val


def save_query(query: ad.AnnData, output: Path):
    with output.open("xb") as stream:
        try:
            query.write_h5ad(stream.name, compression="gzip")
        except Exception:
            output.unlink()
            raise


def mask_query(source: Path, panel: Path, targets: Path, output: Path, units=None, development=None, normalize=False):
    panel_genes = genes(panel, role=None)
    forbidden = set(genes(targets)) | set(genes(development, role="development_target"))
    overlap = forbidden.intersection(panel_genes)
    if overlap:
        raise ValueError(f"{len(overlap)} protected genes in the requested panel")
    unit_ids = identifiers(units, ("unit_id",)) if units else None
    query = clean_object(ad.read_h5ad(source), panel_genes, unit_ids, normalize_counts=normalize)
    save_query(query, output)
    return query


def _probabilities(path: Path | None, ids, key: str):
    if path is None:
        return np.ones(len(ids))
    frame = pd.read_csv(path, dtype={key: str}).set_index(key)
    if not frame.index.is_unique or set(frame.index) != set(ids):
        raise ValueError(f"{path}: probability IDs do not match the input")
    values = frame.loc[ids, "probability"].to_numpy(dtype=float)
    if not (np.isfinite(values) & (values >= 0) & (values <= 1)).all():
        raise ValueError(f"{path}: invalid probabilities")
    return values


def thin_query(
    counts: Path,
    output: Path,
    seed: int,
    retention: float = 1.0,
    clip=None,
    gene_probability: Path | None = None,
    unit_probability: Path | None = None,
    normalize: bool = False,
):
    obj = clean_object(ad.read_h5ad(counts))
    gene_p = _probabilities(gene_probability, obj.var_names, "gene_id")
    unit_p = _probabilities(unit_probability, obj.obs_names, "unit_id")
    if not 0 <= retention <= 1:
        raise ValueError("retention must lie in [0, 1]")
    obj.X = thin_counts(obj.X, gene_p, unit_p, seed, scale=retention, clip=clip)
    query = clean_object(obj, normalize_counts=normalize)
    save_query(query, output)
    return query


def audit_query(query: Path, targets: Path, development: Path | None = None, panel: Path | None = None):
    result = inspect_query(
        query,
        genes(targets),
        genes(development, role="development_target"),
        genes(panel, role=None) if panel else None,
    )
    print(json.dumps(result, indent=2))
    return result


def smoke_test() -> str:
    names = [f"G{i:03d}" for i in range(200)]
    units = [f"U{i}" for i in range(4)]
    matrix = np.broadcast_to([[4], [3], [2], [1]], (4, 200)).copy()
    matrix[:, 0] = 1
    truth = ad.AnnData(matrix, obs=pd.DataFrame(index=units), var=pd.DataFrame(index=names))
    pred = truth[units[::-1], names[::-1]].copy()
    _, values, const_truth, const_pred = score_objects(pred, truth, names)
    np.testing.assert_allclose(values, [0] + [1] * 199, atol=1e-12)
    assert const_truth.sum() == const_pred.sum() == 1
    try:
        score_objects(pred[:, names[1:]].copy(), truth, names)
    except ValueError as error:
        assert "target missing" in str(error)
    else:
        raise AssertionError("missing target accepted")
    truth.obs["forbidden_label"] = "synthetic"
    truth.layers["raw_counts"] = truth.X.copy()
    truth.raw = truth.copy()
    truth.obsm["spatial"] = np.arange(8).reshape(4, 2)
    query = clean_object(truth, panel=names[:5])
    assert list(query.obsm) == ["spatial"] and len(query.obs.columns) == 0 and query.raw is None and not query.layers
    np.testing.assert_array_equal(thin_counts(query.X, np.ones(5), np.ones(4), 17).toarray(), query.X.toarray())
    assert thin_counts(query.X, np.zeros(5), np.ones(4), 17).nnz == 0
    with TemporaryDirectory() as directory:
        output = Path(directory) / "query.h5ad"
        save_query(query, output)
        assert inspect_query(output, names[5:], expected_genes=names[:5])["passed"]
    msg = "PASS: fixed denominator, ID reordering, missing targets, clean query, and 0/1 thinning."
    print(msg)
    return msg
