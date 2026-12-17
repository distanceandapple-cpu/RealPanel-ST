# RealPanel-ST

[![Hugging Face Dataset](https://img.shields.io/badge/Hugging%20Face-RealPanel--ST-blue.svg)](https://huggingface.co/datasets/yueguangpo/RealPanel-ST)&nbsp;
[![License: BSD-3-Clause](https://img.shields.io/badge/Code%20License-BSD--3--Clause-green.svg)](LICENSE)&nbsp;
[![Data License: CC-BY-4.0](https://img.shields.io/badge/Data%20License-CC--BY--4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**RealPanel-ST** is a depth-aware benchmark and evaluation toolkit for **reference-assisted spatial transcriptomics gene imputation**, separating controlled whole-transcriptome spatial (WTS) input manipulations (`T0`–`T2`) from measured targeted replay (`T3a`), regional pairing evidence (`T3b`), input diagnostics (`T3c`), and independent same-donor reference repeatability (`H4`).

> **Manuscript:** *Input depth changes spatial gene imputation rankings in RealPanel-ST* (2026)  
> *Code: [`distanceandapple-cpu/RealPanel-ST`](https://github.com/distanceandapple-cpu/RealPanel-ST) · Dataset: [`yueguangpo/RealPanel-ST`](https://huggingface.co/datasets/yueguangpo/RealPanel-ST)*

---

## Overview

The common reference-assisted benchmark evaluates six methods (**Tangram**, **Ridge**, **kNN**, **SpaGE**, **stPlus**, **SpaLSTF**) across **13 cohorts** (11 human, 2 mouse) on the same 574 frozen query tasks:

| Component | Scale |
|---|---|
| Common benchmark cohorts (Table II) | 13 cohorts (11 human, 2 mouse; 24 registered WTS donor records) |
| Common query tasks / predictions | 574 frozen query tasks · 3,444 predictions (6 methods × 200 fixed targets/cohort + 50 disjoint development genes) |
| Measured targeted replay (`T3a`, Table IV) | 28 assay–patient replay cases across 9 source groups |
| Controlled five-depth curves (`T2`, Table III) | 3 directions (DLPFC `Br6432→Br5314`, DLPFC `Br5314→Br6432`, Pancreas `HG1→HG2`; 360 slots / 294 distinct runs each) |
| Regional pairing evidence (`T3b`, Fig. 6A) | Tier 1–3 evidence grading across all 13 cohorts (7 diagnostic-only, 4 one-donor, 2 two-donor exploratory) |
| Independent reference repeats (`H4`, Table V) | Same-donor DLPFC Visium repeats (`GSE307403` vs `GSE333974`, 200 targets across six 250 µm cortical depth bands) |

### Key Findings Reproducible from the Dataset
- **Input depth alters imputation rankings (Table III, Fig. 2–3)**: With visible genes and test locations held fixed, Tangram led at the lowest depth in both human DLPFC and pancreas, while full-depth leaders differed (SpaGE in DLPFC, kNN in pancreas). Only at the lowest pancreatic depth (`2,667` molecules) did within-depth simultaneous 95% intervals support the leading method over all five alternatives; across the ten DLPFC settings, the point-estimate leader shifted with depth while at least one alternative remained compatible with the top score under simultaneous comparison. At matched molecule counts, position-only retention lowered point estimates in all 24 method–depth pairs in both DLPFC directions and yielded mixed directions (12 negative, 12 positive) in pancreas.
- **Actual panel lists change WTS selections with cohort-dependent replay outcomes (Table IV, Fig. 4–5)**: Replacing equal-size random lists (`T0`) with actual panel gene lists (`T1`) changed the WTS-selected method in 7 of 13 cohorts. Across 28 measured targeted replays, actual-panel selection lowered regret in 3 cohorts, raised it in 4, and yielded the same point estimate in 6 (cohort-equal `T0 − T1 = −0.00001021`, 95% conditional interval `[−0.00760, +0.00532]`).
- **Independent measurements support local cortical depth profiles (Table V, Fig. 6B–C)**: Same-donor DLPFC Visium repeats showed positive 6-band cortical-depth Spearman correlations for `169/200` targets in `Br5314` (median `0.543`) and `168/200` in `Br6432` (median `0.486`).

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

Or install directly from GitHub:

```bash
pip install "realpanel-st[figures] @ git+https://github.com/distanceandapple-cpu/RealPanel-ST.git"
```

---

## Datasets

All curated benchmark registries, ordered effective panel gene lists, exact score-level arrays, five-depth thinning curves, `H4` repeatability audits, and frozen reference tables are packaged as a 35-config Parquet dataset on Hugging Face (license: **CC-BY-4.0**).

| Config Group | Hugging Face Config Names | Description |
|---|---|---|
| Core registries | `cohorts`, `sample_sources`, `fixed_targets`, `benchmark_panels`, `panel_labels`, `replay_cases`, `run_index`, `frozen_provenance` | 13-cohort ledger (Table II), 135 source pointers, 2,600 targets, 143 ordered effective panels, 28 replay cases, 3,444 run hashes |
| Score-level arrays | `wts_gene_scores`, `t3a_gene_scores`, `random_panel_null` | Exact float64 per-target WTS (`201,600` rows) & T3a (`33,600` rows) Spearman scores + 130,000 H1 null draws |
| Five-depth curves | `depth_curves`, `depth_winner_margins`, `depth_pairwise_intervals`, `depth_gene_scores` | DLPFC forward/reverse & Pancreas 5-depth × 4-rule × 6-method curves, Table III margins, 450 simultaneous pairs, 48,000 per-gene scores |
| `H4` DLPFC repeats | `h4_per_gene`, `h4_repeat_summary`, `h4_bins`, `h4_atlas_summary`, `h4_spot_audit`, `h4_filter_flow`, `h4_target_detection_audit`, `h4_group_quality` | Same-donor Visium depth-band repeatability (Fig. 6B–C) & 3,200-spot geometric filtering audit (Table V) |
| Expected verification tables | `expected_absolute_scores`, `expected_primary_cohort_differences`, `expected_t3a_case_scores`, `expected_regret_summary`, `expected_signflip_results`, `expected_panel_bias`, `expected_source_group_contributions`, `expected_cohort_regret_13`, `expected_replay_cases_28`, `expected_scope_regret_summary`, `expected_subgroup_weights`, `expected_cohort_atlas_regret` | Frozen reference tables for automated `< 1e-10` numerical verification |

> Raw expression matrices, histology/IF images, full per-spot prediction matrices, and third-party model checkpoints remain at their registered original accessions (`sample_sources`, including `GSE307403`, `GSE333974`, `GSE254829`, `GSE267680`) under their respective source terms.

### Load directly with Hugging Face `datasets`

```python
from datasets import load_dataset

# Load per-target WTS Spearman scores across all 13 cohorts
wts = load_dataset("yueguangpo/RealPanel-ST", "wts_gene_scores", split="test")
print(wts[0])
# {'dataset': 'Human_Bladder', 'donor_idx': 0, 'condition': 'T0_random', 'target_position': 0, 'method': 'Tangram', 'spearman': ...}

# Load Table III five-depth winner margins across DLPFC (forward/reverse) and Pancreas
margins = load_dataset("yueguangpo/RealPanel-ST", "depth_winner_margins", split="test")

# Load ordered effective benchmark panels
panels = load_dataset("yueguangpo/RealPanel-ST", "benchmark_panels", split="test")
```

### Load with `realpanel_st.data` (Hub or local directory)

`realpanel_st.data` automatically detects whether `root` is a local Hugging Face dataset directory or a Hugging Face Hub repo ID:

```python
from realpanel_st.data import load_dataframe, load_cohort_scores, list_configs

# Works identically with a Hub repo ID or a local hf_dataset/ directory
df = load_dataframe("depth_winner_margins", root="yueguangpo/RealPanel-ST")
wts_arr, t3a_arr = load_cohort_scores("Human_Breast", root="yueguangpo/RealPanel-ST")
print(wts_arr.shape, t3a_arr.shape)  # (1, 7, 200, 6) (1, 200, 6)
```

---

## Reproducing Paper Results & Figures

```bash
# 1. Inspect available dataset configs and benchmark summary
realpanel-st info --data-root yueguangpo/RealPanel-ST

# 2. Reproduce ALL manuscript tables and verify numerical parity (< 1e-10)
realpanel-st reproduce \
    --data-root yueguangpo/RealPanel-ST \
    --output outputs/reproduced

# 3. Regenerate manuscript Figures 1–6 (PNG + PDF)
realpanel-st figures \
    --data-root yueguangpo/RealPanel-ST \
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

See [REPRODUCTION.md](REPRODUCTION.md) for table-by-table and figure-by-figure reproduction instructions.

---

## Citation

```bibtex
@article{realpanelst2026,
  title={Input depth changes spatial gene imputation rankings in RealPanel-ST},
  author={RealPanel-ST Authors},
  year={2026},
  note={Code and benchmark dataset v0.2.1}
}
```

---

## License

- **Code**: [BSD-3-Clause](LICENSE)
- **Curated benchmark dataset**: [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/) (original third-party raw spatial/scRNA datasets retain their respective source licenses as listed in `sample_sources`)
