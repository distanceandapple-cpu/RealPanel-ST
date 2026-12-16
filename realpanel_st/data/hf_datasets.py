"""HuggingFace-backed dataset loaders for RealPanel-ST.

Mirrors the TEDBench ``hf_datasets.py`` convention: the ``root`` parameter can
be either a Hugging Face Hub dataset repo ID (e.g.,
``"BraisedTurnipTips/RealPanel-ST"``) or a local directory containing the
packaged Parquet dataset (``data/<config>/*.parquet``). Detection is automatic:
if ``Path(root).is_dir()`` the Parquet files are loaded directly from disk
without network access; otherwise the config is fetched from Hugging Face Hub
via ``datasets.load_dataset``.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

DEFAULT_HF_REPO = os.environ.get("REALPANEL_ST_DATASET", "BraisedTurnipTips/RealPanel-ST")

DATASET_CONFIGS: Dict[str, str] = {
    # Core registries
    "cohorts": "Cohort registry for 13 common cohorts plus separate CRC pairing",
    "sample_sources": "Registered upstream sample accessions, URLs, and SHA-256 digests",
    "fixed_targets": "Frozen 200 test target genes and block labels per cohort (2,600 rows)",
    "benchmark_panels": "Ordered effective benchmark gene panels across 13 cohorts (143 panels)",
    "panel_labels": "Task and role labels for effective benchmark panels",
    "replay_cases": "28 measured targeted T3a replay cases with within-cohort patient group aliases",
    "run_index": "Index and SHA-256 digests of 3,444 historical predictions across 574 common tasks",
    "frozen_provenance": "SHA-256 provenance manifest of frozen upstream workspace inputs",
    # Score-level arrays and null draws
    "wts_gene_scores": "Per-target WTS spatial Spearman scores (13 cohorts x donors x 7 conditions x 200 targets x 6 methods)",
    "t3a_gene_scores": "Per-target T3a replay spatial Spearman scores (28 cases x 200 targets x 6 methods)",
    "random_panel_null": "10,000 H1 random-panel null draws per cohort (130,000 rows)",
    # Five-depth curves (DLPFC forward/reverse + Pancreas)
    "depth_curves": "Five-depth x four-rule x six-method scores and paired contrasts across 3 directions (360 rows)",
    "depth_winner_margins": "Uniform-thinning winner, runner-up, gaps, resampling frequencies, and simultaneous separation (15 rows)",
    "depth_pairwise_intervals": "Within-depth pairwise pointwise and simultaneous 95% intervals (DLPFC + Pancreas)",
    "depth_gene_scores": "Per-gene five-depth spatial Spearman scores (DLPFC forward + Pancreas)",
    # Separate CRC T3b regional transfer
    "crc_t3b_qc": "CRC two-donor 512 um joint regional QC summary",
    "crc_t3b_decisions": "CRC two-donor held-out landmark and joint QC gate decisions",
    "crc_t3b_regret": "CRC P2CRC<->P5CRC five-method cross-platform selection regret",
    "crc_t3b_region_scores": "CRC 512 um regional scores across donors, roles, conditions, and 5 methods",
    "crc_t3b_paired_contrasts": "CRC paired regional contrasts",
    "crc_t3b_gene_scores": "Per-gene CRC T3b regional Spearman scores",
    # H4 independent DLPFC same-donor section repeats
    "h4_per_gene": "H4 same-donor DLPFC Visium repeat correlations across 200 targets and sensitivity modes",
    "h4_repeat_summary": "H4 median/IQR repeatability summaries across donors and sensitivity modes",
    "h4_bins": "H4 per-depth-band spot counts",
    "h4_atlas_summary": "H4 supplementary Br6432 three-block atlas check",
    "h4_spot_audit": "H4 3,200-spot geometric filtering and QC audit table",
    "h4_filter_flow": "H4 geometric exclusion flow table",
    "h4_target_detection_audit": "H4 before/after target gene list and detection audit",
    "h4_group_quality": "H4 included vs excluded spot UMI/feature/mitochondrial quality summary",
    # Frozen expected tables for automated numerical verification
    "expected_absolute_scores": "Frozen 546 main WTS absolute scores and intervals",
    "expected_primary_cohort_differences": "Frozen 13 WTS T1-minus-T0 primary cohort differences",
    "expected_t3a_case_scores": "Frozen 168 T3a case x method spatial Spearman scores",
    "expected_regret_summary": "Frozen 28 T3a regret summary rows across scopes and estimators",
    "expected_signflip_results": "Frozen 6 exact 9-source-group sign-flip tests",
    "expected_panel_bias": "Frozen H1 panel attribute bias reference table",
    "expected_source_group_contributions": "Frozen per-source-group contributions for sign-flip enumeration",
    "expected_cohort_regret_13": "Frozen 13-cohort T3a regret recomputation table (Table 2 / S5)",
    "expected_replay_cases_28": "Frozen 28-case T3a regret recomputation table (Fig. 4A)",
    "expected_scope_regret_summary": "Frozen 3-scope regret summary (all 13, separate-source 6, omit pancreas 5)",
    "expected_subgroup_weights": "Frozen source-restricted subset cohort weights (Fig. 5B)",
    "expected_cohort_atlas_regret": "Frozen per-cohort atlas regret diagnostic table",
}


def list_configs() -> List[Dict[str, str]]:
    """Return all registered Hugging Face dataset configs and descriptions."""
    return [{"config": name, "description": desc} for name, desc in DATASET_CONFIGS.items()]


def _resolve_root(root: Optional[str | Path]) -> str:
    return str(root) if root is not None else DEFAULT_HF_REPO


def load_config(
    config_name: str,
    root: Optional[str | Path] = None,
    split: str = "test",
    cache_dir: Optional[str] = None,
):
    """Load a RealPanel-ST dataset config as a Hugging Face ``Dataset``.

    Args:
        config_name: One of the config names returned by :func:`list_configs`.
        root: Hugging Face Hub repo ID or path to a local ``hf_dataset`` directory.
            Defaults to ``REALPANEL_ST_DATASET`` env var or :data:`DEFAULT_HF_REPO`.
        split: Split name (default ``"test"``).
        cache_dir: Optional Hugging Face cache directory.
    """
    from datasets import load_dataset

    if config_name not in DATASET_CONFIGS:
        raise ValueError(f"Unknown config '{config_name}'. Available: {sorted(DATASET_CONFIGS)}")

    resolved = _resolve_root(root)
    local_path = Path(resolved)
    if local_path.is_dir():
        parquet_files = sorted(str(p) for p in (local_path / "data" / config_name).glob("*.parquet"))
        if not parquet_files:
            raise FileNotFoundError(f"No Parquet files found under {local_path / 'data' / config_name}")
        return load_dataset("parquet", data_files={split: parquet_files}, split=split, cache_dir=cache_dir)

    return load_dataset(resolved, config_name, split=split, cache_dir=cache_dir)


def load_dataframe(
    config_name: str,
    root: Optional[str | Path] = None,
    split: str = "test",
    cache_dir: Optional[str] = None,
) -> pd.DataFrame:
    """Load a RealPanel-ST dataset config as a :class:`pandas.DataFrame`."""
    resolved = _resolve_root(root)
    local_path = Path(resolved)
    if local_path.is_dir():
        parquet_files = sorted((local_path / "data" / config_name).glob("*.parquet"))
        if not parquet_files:
            raise FileNotFoundError(f"No Parquet files found under {local_path / 'data' / config_name}")
        return pd.concat([pd.read_parquet(p) for p in parquet_files], ignore_index=True)

    ds = load_config(config_name, root=resolved, split=split, cache_dir=cache_dir)
    return ds.to_pandas()


def load_benchmark_metadata(root: Optional[str | Path] = None, cache_dir: Optional[str] = None) -> dict:
    """Load ``benchmark.json`` metadata from a local dataset dir, HF Hub, or bundled package config."""
    resolved = _resolve_root(root)
    local_path = Path(resolved)
    if local_path.is_dir() and (local_path / "benchmark.json").is_file():
        return json.loads((local_path / "benchmark.json").read_text(encoding="utf-8"))

    # Try downloading benchmark.json from Hugging Face Hub when root is a repo ID
    if not local_path.is_dir():
        try:
            from huggingface_hub import hf_hub_download

            meta_path = hf_hub_download(
                repo_id=resolved,
                filename="benchmark.json",
                repo_type="dataset",
                cache_dir=cache_dir,
            )
            return json.loads(Path(meta_path).read_text(encoding="utf-8"))
        except Exception:
            pass

    # Fallback to repository configs/benchmark.json if present
    pkg_fallback = Path(__file__).resolve().parents[2] / "configs" / "benchmark.json"
    if pkg_fallback.is_file():
        return json.loads(pkg_fallback.read_text(encoding="utf-8"))
    raise FileNotFoundError(f"benchmark.json not found in {resolved} or package configs/")


def load_cohort_scores(
    dataset: str,
    root: Optional[str | Path] = None,
    cache_dir: Optional[str] = None,
    *,
    wts_df: Optional[pd.DataFrame] = None,
    t3a_df: Optional[pd.DataFrame] = None,
    metadata: Optional[dict] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """Reconstruct exact float64 ``(wts, t3a)`` score tensors for a cohort.

    Returns:
        ``wts`` with shape ``(n_donors, 7, 200, 6)`` and
        ``t3a`` with shape ``(n_cases, 200, 6)``.
    """
    meta = metadata or load_benchmark_metadata(root=root, cache_dir=cache_dir)
    conditions = meta["conditions"]
    methods = meta["methods"]
    n_targets = int(meta["target_count"])

    if wts_df is None:
        wts_df = load_dataframe("wts_gene_scores", root=root, cache_dir=cache_dir)
    if t3a_df is None:
        t3a_df = load_dataframe("t3a_gene_scores", root=root, cache_dir=cache_dir)

    cond_idx = {c: i for i, c in enumerate(conditions)}
    meth_idx = {m: i for i, m in enumerate(methods)}

    wsub = wts_df.loc[wts_df["dataset"] == dataset]
    if wsub.empty:
        raise ValueError(f"Cohort '{dataset}' not found in wts_gene_scores")
    n_donors = int(wsub["donor_idx"].max()) + 1
    wts = np.full((n_donors, len(conditions), n_targets, len(methods)), np.nan, dtype=np.float64)
    wts[
        wsub["donor_idx"].to_numpy(dtype=np.int64),
        wsub["condition"].map(cond_idx).to_numpy(dtype=np.int64),
        wsub["target_position"].to_numpy(dtype=np.int64),
        wsub["method"].map(meth_idx).to_numpy(dtype=np.int64),
    ] = wsub["spearman"].to_numpy(dtype=np.float64)
    if not np.isfinite(wts).all():
        raise ValueError(f"Incomplete or non-finite WTS score tensor for {dataset}")

    tsub = t3a_df.loc[t3a_df["dataset"] == dataset]
    if tsub.empty:
        raise ValueError(f"Cohort '{dataset}' not found in t3a_gene_scores")
    n_cases = int(tsub["case_position"].max()) + 1
    t3a = np.full((n_cases, n_targets, len(methods)), np.nan, dtype=np.float64)
    t3a[
        tsub["case_position"].to_numpy(dtype=np.int64),
        tsub["target_position"].to_numpy(dtype=np.int64),
        tsub["method"].map(meth_idx).to_numpy(dtype=np.int64),
    ] = tsub["spearman"].to_numpy(dtype=np.float64)
    if not np.isfinite(t3a).all():
        raise ValueError(f"Incomplete or non-finite T3a score tensor for {dataset}")

    return wts, t3a
