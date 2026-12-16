"""Unit tests for query masking, leakage audit, count thinning, and 200-target scoring."""

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from realpanel_st.evaluate import save_query, smoke_test
from realpanel_st.interface import clean_object, inspect_query, score_objects, thin_counts


def test_smoke_test_passes():
    msg = smoke_test()
    assert msg.startswith("PASS:")


def test_audit_catches_leakage(tmp_path: Path):
    names = [f"G{i:03d}" for i in range(10)]
    units = [f"U{i}" for i in range(4)]
    adata = ad.AnnData(
        np.ones((4, 10), dtype=np.int64),
        obs=pd.DataFrame({"forbidden_col": ["a"] * 4}, index=units),
        var=pd.DataFrame(index=names),
    )
    adata.layers["extra"] = adata.X.copy()
    p = tmp_path / "leaky.h5ad"
    adata.write_h5ad(p)
    res = inspect_query(p, hidden=["G009"], expected_genes=names[:5])
    assert not res["passed"]
    assert "forbidden_obs" in res["issues"]
    assert "nonempty_layers" in res["issues"]
    assert "hidden_target_visible" in res["issues"]
    assert "panel_order_mismatch" in res["issues"]


def test_clean_and_score_invariants(tmp_path: Path):
    names = [f"G{i:03d}" for i in range(200)]
    units = [f"U{i}" for i in range(5)]
    mat = np.tile(np.arange(5, dtype=float)[:, None], (1, 200))
    truth = ad.AnnData(mat, obs=pd.DataFrame(index=units), var=pd.DataFrame(index=names))
    pred = truth[units[::-1], names[::-1]].copy()
    rows, vals, ct, cp = score_objects(pred, truth, names)
    assert len(rows) == 200
    np.testing.assert_allclose(vals, 1.0, atol=1e-12)
    assert not ct.any() and not cp.any()

    # Missing target must raise
    with pytest.raises(ValueError, match="target missing"):
        score_objects(pred[:, :-1].copy(), truth, names)

    # Clean query preserves only spatial obsm and strips extras
    truth.obs["label"] = "x"
    truth.obsm["spatial"] = np.zeros((5, 2))
    q = clean_object(truth, panel=names[:10])
    out = tmp_path / "clean.h5ad"
    save_query(q, out)
    assert inspect_query(out, hidden=names[10:], expected_genes=names[:10])["passed"]

    # Zero and full thinning
    assert thin_counts(q.X, np.zeros(10), np.ones(5), seed=17).nnz == 0
    np.testing.assert_array_equal(thin_counts(q.X, np.ones(10), np.ones(5), seed=17).toarray(), q.X.toarray())
