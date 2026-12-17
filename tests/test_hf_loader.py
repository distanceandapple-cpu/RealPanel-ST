"""Tests for the Hugging Face / local Parquet dataset loader."""

import os
from pathlib import Path

import pytest

from realpanel_st.data import DATASET_CONFIGS, list_configs, load_cohort_scores, load_config, load_dataframe


def test_list_configs_nonempty():
    cfgs = list_configs()
    names = {c["config"] for c in cfgs}
    assert len(cfgs) == len(DATASET_CONFIGS)
    for required in ("cohorts", "wts_gene_scores", "t3a_gene_scores", "depth_winner_margins", "benchmark_panels"):
        assert required in names


def test_unknown_config_raises():
    with pytest.raises(ValueError, match="Unknown config"):
        load_config("nonexistent_config", root=".")


def test_local_hf_dataset_if_provided():
    local_root = os.environ.get("REALPANEL_ST_LOCAL_DATASET")
    if not local_root or not Path(local_root).is_dir():
        pytest.skip("Set REALPANEL_ST_LOCAL_DATASET to run local Parquet dataset integration tests.")
    cohorts = load_dataframe("cohorts", root=local_root)
    assert len(cohorts) == 13
    wts, t3a = load_cohort_scores("Human_Breast", root=local_root)
    assert wts.shape == (1, 7, 200, 6)
    assert t3a.shape == (1, 200, 6)
    ds = load_config("depth_winner_margins", root=local_root, split="test")
    assert len(ds) == 15
