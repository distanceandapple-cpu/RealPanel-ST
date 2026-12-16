# Reproducing RealPanel-ST Results

This guide details how to reproduce every primary benchmark table, supplementary table, and manuscript figure from the **RealPanel-ST v0.2.0** dataset, as well as how to upload the dataset to Hugging Face Hub and push the repository to GitHub.

## 1. Environment Setup

```bash
conda create -n realpanel-st python=3.11 -y
conda activate realpanel-st
pip install -e ".[figures,dev]"
```

All score-level reproduction, figure generation, and evaluation tests run on CPU only.

---

## 2. Full Score-Level & Supplementary Reproduction

Run the unified reproduction command against either the Hugging Face Hub repo ID or a local `hf_dataset/` directory:

```bash
realpanel-st reproduce \
    --data-root /path/to/hf_dataset \
    --output outputs/reproduced
```

This writes verified CSV outputs into `outputs/reproduced/` and asserts numerical parity (`|actual - expected| < 1e-10`) across:

| Output File | Manuscript Correspondence | Checked Quantities |
|---|---|---|
| `wts_absolute_scores.csv` | Common track WTS baselines | 546 estimates (13 cohorts × 7 conditions × 6 methods) + 10,000-replicate target-block 95% intervals |
| `wts_primary_differences.csv` | Section 4 (WTS `T1 − T0` shift) | 13 cohort differences + 95% and Bonferroni-adjusted intervals |
| `t3a_case_scores.csv` | Fig. 4A, Table S5 | 168 case × method spatial Spearman scores (28 replay cases × 6 methods) |
| `t3a_regret_summary.csv` | Main text, Fig. 4–5 | 28 scope × estimator × condition regret summaries + conditional re-selection intervals |
| `paired_signflip.csv` | Fig. 4B | 6 exact 9-source-group sign-flip tests (2 main + 4 sensitivity) + Holm-adjusted P values |
| `h1_panel_tests.csv` | Section 4 (H1 attribute bias) | 26 empirical and Holm-adjusted P values from 10,000 random-panel null draws/cohort |
| `t3a_cohort_regret_13.csv` | Table 2, Table S5, Fig. 5A | 13 cohort-level `T0`/`T1` losses, `T0 − T1` delta (`−0.000010209`), 3/4/6 direction counts |
| `t3a_case_regret_28.csv` | Fig. 4A | 28 replay-case losses, best methods, selected scores |
| `t3a_scope_summary.csv` | Fig. 5B | All-13, separate-source (6 cohorts, 12 cases), and omit-pancreas (5 cohorts, 11 cases) aggregates |
| `depth_winner_margins.csv` | Table S2, Fig. 2 | 15 uniform-thinning settings across DLPFC forward/reverse & Pancreas (1/15 separated from all) |
| `depth_position_contrasts.csv` | Fig. 3 | 72 position-only minus uniform contrasts across 3 directions × 4 non-full depths × 6 methods |
| `crc_t3b_summary.csv` | Table S3 | P2CRC↔P5CRC 512 µm joint-QC regional transfer regret & Kendall τ-b |
| `h4_repeat_summary.csv` | Table S4, Fig. 6B–C | Same-donor DLPFC Visium repeats (`169/200` and `168/200` positive targets; medians `0.543`, `0.486`) |

---

## 3. Regenerating Manuscript Figures (Figures 1–6)

```bash
realpanel-st figures \
    --data-root /path/to/hf_dataset \
    --output outputs/figures
```

Outputs generated in `outputs/figures/`:
- `figure_1.png` / `figure_1.pdf`: Cohort coverage and `T0`–`T3` evaluation endpoints
- `figure_2.png` / `figure_2.pdf`: Five-depth rankings, resampling frequencies, and top-two gaps (DLPFC forward/reverse + Pancreas)
- `figure_3.png` / `figure_3.pdf`: Position-only retention versus uniform thinning at matched depth
- `figure_4.png` / `figure_4.pdf`: Case-level `T3a` regret and 9-source-group sign-flip null
- `figure_5.png` / `figure_5.pdf`: Cohort regret heterogeneity and pancreas omission sensitivity
- `figure_6.png` / `figure_6.pdf`: `T3b` regional pairing tiers and `H4` same-donor DLPFC depth-band correlations

---

## 4. Query Construction, Auditing, Thinning, and Scoring

```bash
# Self-contained unit & boundary test
realpanel-st evaluate smoke-test

# Full test suite
pytest -v
```

### Fixed Scoring Policy
- Every cohort uses a frozen denominator of **200 unique target genes** (`fixed_targets`).
- Spatial units and gene IDs are aligned strictly by explicit identifier (no silent intersection or positional fallback).
- Constant truth or constant prediction vectors contribute `0.0` under the frozen benchmark policy with an explicit `validity_reason`.
- `evaluate audit` rejects queries containing hidden targets, development genes, `raw`, `layers`, `uns`, `obsp`, `varm`, `varp`, non-allowlisted `obs` columns, or non-`spatial` `obsm` matrices.

---

## 5. Publishing to Hugging Face Hub & GitHub

### Upload Dataset to Hugging Face Hub

```bash
# Configure proxy if required by your network
export HTTPS_PROXY="http://127.0.0.1:7890"
export HF_TOKEN="hf_xxxxxxxxxxxxxxxxxxxxxxxxx"

python scripts/upload_datasets.py \
    --dataset-dir /path/to/hf_dataset \
    --repo-id <your-hf-username-or-org>/RealPanel-ST
```

Add `--private` to upload as a private dataset repository first.

### Push Code Repository to GitHub

```bash
# Update placeholder repo URLs if your GitHub/HF usernames differ, then push:
bash scripts/push_github.sh https://github.com/<your-github-username>/RealPanel-ST.git
```
