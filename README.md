# RealPanel-ST

[![Hugging Face Dataset](https://img.shields.io/badge/Hugging%20Face-RealPanel--ST-blue.svg)](https://huggingface.co/datasets/BraisedTurnipTips/RealPanel-ST)&nbsp;
[![License: BSD-3-Clause](https://img.shields.io/badge/Code%20License-BSD--3--Clause-green.svg)](LICENSE)&nbsp;
[![Data License: CC-BY-4.0](https://img.shields.io/badge/Data%20License-CC--BY--4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**RealPanel-ST** is a depth-aware benchmark and evaluation toolkit for **reference-assisted spatial transcriptomics gene imputation**, separating controlled whole-transcriptome spatial (WTS) input manipulations (`T0`–`T2`) from measured targeted replay (`T3a`), cross-platform regional transfer (`T3b`), input diagnostics (`T3c`), and independent reference repeatability (`H4`).

> **Manuscript:** *Input depth changes spatial gene imputation rankings in RealPanel-ST* (2026)  
> *Note: Repository URLs and author metadata are configured with default placeholders (`BraisedTurnipTips/RealPanel-ST`) and can be updated before public upload.*

---

## Overview

RealPanel-ST evaluates six reference-assisted imputation methods (**Tangram**, **Ridge**, **kNN**, **SpaGE**, **stPlus**, **SpaLSTF**) across 13 common cohorts (11 human, 2 mouse) plus a separate colorectal cancer (CRC) two-donor regional validation cohort:

| Component | Scale |
|---|---|
| Common benchmark cohorts | 13 cohorts (11 human, 2 mouse; 24 WTS donor records) |
| Common query tasks / historical predictions | 574 tasks · 3,444 runs (6 methods × 200 fixed targets/cohort) |
| Measured targeted replay (`T3a`) | 28 assay–patient cases across 9 source groups |
| Controlled five-depth curves (`T2`) | 3 directions (DLPFC `Br6432→Br5314`, DLPFC `Br5314→Br6432`, Pancreas `HG1→HG2`; 360 slots each) |
| Paired regional transfer (`T3b`) | Separate CRC two-donor joint-QC cohort (`P2CRC ↔ P5CRC`, 512 µm regions, 5 methods, 80 runs) |
| Independent reference audit (`H4`) | Same-donor DLPFC Visium repeats (`GSE307403` vs `GSE333974`, 200 targets × 6 depth bands) |

Key findings reproducible directly from the Hugging Face dataset:
- **Input depth shifts method rankings**: Uniform count thinning shifts the point-estimate leader from **Tangram** (low depth) → **kNN** (intermediate depth) → **SpaGE** (full DLPFC depth) or **kNN** (full Pancreas depth). Across all 15 uniform settings, only Pancreas at 2,667 molecules separates its leader from all five alternatives under within-depth simultaneous 95% intervals.
- **Near-zero average selection regret gain on measured replay**: Replacing equal-size random panels (`T0`) with actual panels (`T1`) changes the WTS winner in 7/13 cohorts, yet yields a cohort-equal `T0 − T1` regret difference of `−0.00001021` (95% conditional interval `[−0.00760, +0.00532]`, exact 9-source-group sign-flip Holm-adjusted `P = 1.000`).
- **Independent scoring-reference repeatability**: Same-donor DLPFC Visium repeats exhibit positive 6-band cortical-depth Spearman correlations for `169/200` (`Br5314`, median `0.543`) and `168/200` (`Br6432`, median `0.486`) targets.

---

## Installation

**From source (recommended):**

```bash
# 1. Create and activate environment
conda create -n realpanel-st python=3.11 -y
conda activate realpanel-st

# 2. Install package (with figure & test extras)
pip install -e ".[figures,dev]"
```

Or install with `uv`:

```bash
uv pip install -r requirements.txt
uv pip install -e .
```

---

## Datasets

All curated benchmark registries, effective panel gene lists, score-level arrays, five-depth curves, CRC `T3b` regional transfer outputs, `H4` repeatability audits, and frozen reference tables are packaged as a multi-config Parquet dataset on Hugging Face (license: **CC-BY-4.0**).

| Config Group | Hugging Face Config Names | Description |
|---|---|---|
| Core registries | `cohorts`, `sample_sources`, `fixed_targets`, `benchmark_panels`, `panel_labels`, `replay_cases`, `run_index`, `frozen_provenance` | 13+1 cohort ledger, 135 source pointers, 2,600 targets, 143 ordered effective panels, 28 replay cases, 3,444 run hashes |
| Score-level arrays | `wts_gene_scores`, `t3a_gene_scores`, `random_panel_null` | Exact float64 per-target WTS (`201,600` rows) & T3a (`33,600` rows) Spearman scores + 130,000 H1 null draws |
| Five-depth curves | `depth_curves`, `depth_winner_margins`, `depth_pairwise_intervals`, `depth_gene_scores` | DLPFC forward/reverse & Pancreas 5-depth × 4-rule × 6-method curves, margins, 450 simultaneous pairs, 48,000 per-gene scores |
| CRC `T3b` transfer | `crc_t3b_qc`, `crc_t3b_decisions`, `crc_t3b_regret`, `crc_t3b_region_scores`, `crc_t3b_paired_contrasts`, `crc_t3b_gene_scores` | Two-donor 512 µm joint-QC metrics, 80 regional scores, selection regret, and 16,000 per-gene scores |
| `H4` DLPFC repeats | `h4_per_gene`, `h4_repeat_summary`, `h4_bins`, `h4_atlas_summary`, `h4_spot_audit`, `h4_filter_flow`, `h4_target_detection_audit`, `h4_group_quality` | Same-donor Visium depth-band repeatability & 3,200-spot geometric filtering audit |
| Expected verification tables | `expected_absolute_scores`, `expected_primary_cohort_differences`, `expected_t3a_case_scores`, `expected_regret_summary`, `expected_signflip_results`, `expected_panel_bias`, `expected_source_group_contributions`, `expected_cohort_regret_13`, `expected_replay_cases_28`, `expected_scope_regret_summary`, `expected_subgroup_weights`, `expected_cohort_atlas_regret` | Frozen reference tables for automated `< 1e-10` numerical verification |

> Raw expression matrices, histology/IF images, full per-spot prediction matrices, and third-party model checkpoints remain at their registered original accessions (`sample_sources`, e.g., `GSE307403`, `GSE333974`, `GSE254829`, `GSE267680`) under their respective licenses.

### Load directly with Hugging Face `datasets`

```python
from datasets import load_dataset

# Load per-target WTS Spearman scores across all 13 cohorts
wts = load_dataset("BraisedTurnipTips/RealPanel-ST", "wts_gene_scores", split="test")
print(wts[0])
# {'dataset': 'Human_Bladder', 'donor_idx': 0, 'condition': 'T0_random', 'target_position': 0, 'method': 'Tangram', 'spearman': ...}

# Load five-depth winner margins across DLPFC (forward/reverse) and Pancreas
margins = load_dataset("BraisedTurnipTips/RealPanel-ST", "depth_winner_margins", split="test")

# Load ordered effective benchmark panels
panels = load_dataset("BraisedTurnipTips/RealPanel-ST", "benchmark_panels", split="test")
```

### Load with `realpanel_st.data` (Hub or local directory)

`realpanel_st.data` automatically detects whether `root` is a local Hugging Face dataset directory or a Hugging Face Hub repo ID:

```python
from realpanel_st.data import load_dataframe, load_cohort_scores, list_configs

# Works identically with a Hub repo ID or a local hf_dataset/ directory
df = load_dataframe("depth_winner_margins", root="BraisedTurnipTips/RealPanel-ST")
wts_arr, t3a_arr = load_cohort_scores("Human_Breast", root="BraisedTurnipTips/RealPanel-ST")
print(wts_arr.shape, t3a_arr.shape)  # (1, 7, 200, 6) (1, 200, 6)
```

---

## Reproducing Paper Results & Figures

```bash
# 1. Inspect available dataset configs and benchmark summary
realpanel-st info --data-root BraisedTurnipTips/RealPanel-ST

# 2. Reproduce ALL primary + supplementary tables and verify numerical parity
realpanel-st reproduce \
    --data-root BraisedTurnipTips/RealPanel-ST \
    --output outputs/reproduced

# 3. Regenerate manuscript Figures 1–6 (PNG + PDF)
realpanel-st figures \
    --data-root BraisedTurnipTips/RealPanel-ST \
    --output outputs/figures

# 4. Run the standalone query-masking, auditing, thinning, and scoring smoke test
realpanel-st evaluate smoke-test
```

Pass a local path (e.g., `--data-root /path/to/hf_dataset`) to run completely offline.

---

## Standalone Evaluation Interface

Use `realpanel-st evaluate` to construct leakage-free visible panel queries, audit inputs, apply deterministic count thinning, and score predictions under the frozen 200-target protocol:

```bash
realpanel-st evaluate mask \
    --source counts.h5ad --panel panel.csv \
    --targets targets.csv --development development.csv \
    --normalize --output query.h5ad

realpanel-st evaluate audit \
    --query query.h5ad --panel panel.csv \
    --targets targets.csv --development development.csv

realpanel-st evaluate thin \
    --counts panel_counts.h5ad --retention 0.5 \
    --seed 17 --normalize --output thinned.h5ad

realpanel-st evaluate score \
    --prediction prediction.h5ad --truth scoring_truth.h5ad \
    --targets targets.csv --output scores.csv
```

See [REPRODUCTION.md](REPRODUCTION.md) for detailed table-by-table and figure-by-figure reproduction instructions, uploading scripts, and verification details.

---

## Citation

```bibtex
@article{realpanelst2026,
  title={Input depth changes spatial gene imputation rankings in RealPanel-ST},
  author={RealPanel-ST Authors},
  year={2026},
  note={Code and benchmark dataset v0.2.0}
}
```

---

## License

- **Code**: [BSD-3-Clause](LICENSE)
- **Curated benchmark dataset**: [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/) (original third-party raw spatial/scRNA datasets retain their respective source licenses as listed in `sample_sources`)
