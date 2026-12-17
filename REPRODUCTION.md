# Reproducing RealPanel-ST Results

This guide details how to reproduce every benchmark table (**Table II–Table V**) and manuscript figure (**Fig. 1–Fig. 6**) from the **RealPanel-ST v0.2.1** dataset, as well as how to run the standalone evaluation CLI and upload the dataset to Hugging Face Hub.

## 1. Environment Setup

```bash
conda create -n realpanel-st python=3.11 -y
conda activate realpanel-st
pip install -e ".[figures,dev]"
```

All score-level reproduction, figure generation, and evaluation tests run on CPU only.

---

## 2. Full Score-Level & Manuscript Table Reproduction

Run the unified reproduction command against either the Hugging Face Hub repo ID (`yueguangpo/RealPanel-ST`) or a local `hf_dataset/` directory:

```bash
realpanel-st reproduce \
    --data-root yueguangpo/RealPanel-ST \
    --output outputs/reproduced
```

This writes verified CSV outputs into `outputs/reproduced/` and asserts numerical parity (`|actual - expected| < 1e-10`) across:

| Output File | Manuscript Correspondence | Checked Quantities |
|---|---|---|
| `wts_absolute_scores.csv` | Common track WTS baselines (Table II scope) | 546 estimates (13 cohorts × 7 conditions × 6 methods) + 10,000-replicate target-block 95% intervals |
| `wts_primary_differences.csv` | Section III-D (WTS `T1 − T0` shift) | 13 cohort differences + 95% and Bonferroni-adjusted intervals |
| `t3a_case_scores.csv` | Fig. 4A, Table IV | 168 case × method spatial Spearman scores (28 replay cases × 6 methods) |
| `t3a_regret_summary.csv` | Section III-D/E, Fig. 4–5 | 28 scope × estimator × condition regret summaries + conditional re-selection intervals |
| `paired_signflip.csv` | Section III-D, Fig. 4B | 6 exact 9-source-group sign-flip tests (2 main + 4 sensitivity) + Holm-adjusted P values |
| `h1_panel_tests.csv` | Section III-D (H1 attribute audit) | 26 empirical and Holm-adjusted P values from 10,000 random-panel null draws/cohort |
| `t3a_cohort_regret_13.csv` | Table IV, Fig. 5A | 13 cohort-level `T0`/`T1` regrets, `T0 − T1` delta (`−0.000010209`), 3/4/6 direction counts |
| `t3a_case_regret_28.csv` | Fig. 4A | 28 replay-case losses, best methods, selected scores |
| `t3a_scope_summary.csv` | Section III-E, Fig. 5B | All-13, separate-source (6 cohorts, 12 cases), and omit-pancreas (5 cohorts, 11 cases) aggregates |
| `depth_winner_margins.csv` | Table III, Fig. 2 | 15 uniform-thinning settings across DLPFC forward/reverse & Pancreas (only Pancreas 2,667 separated from all 5 competitors) |
| `depth_position_contrasts.csv` | Section III-C, Fig. 3 | 72 position-only minus uniform contrasts across 3 directions × 4 non-full depths × 6 methods |
| `h4_repeat_summary.csv` | Table V, Fig. 6B–C | Same-donor DLPFC Visium repeats (`169/200` and `168/200` positive targets; medians `0.543`, `0.486`; `358`/`424` retained spots) |

---

## 3. Regenerating Manuscript Figures (Figures 1–6)

```bash
realpanel-st figures \
    --data-root yueguangpo/RealPanel-ST \
    --output outputs/figures
```

Outputs generated in `outputs/figures/`:
- `figure_1.png` / `figure_1.pdf`: 13 common benchmark cohorts (Table II) and `T0`–`T3` evaluation endpoints
- `figure_2.png` / `figure_2.pdf`: Five-depth rankings, resampling frequencies, and top-two gaps (DLPFC forward/reverse + Pancreas, Table III)
- `figure_3.png` / `figure_3.pdf`: Position-only retention versus uniform thinning at matched depth
- `figure_4.png` / `figure_4.pdf`: Case-level `T3a` regret and 9-source-group sign-flip null
- `figure_5.png` / `figure_5.pdf`: Cohort regret heterogeneity (Table IV) and pancreas omission sensitivity
- `figure_6.png` / `figure_6.pdf`: `T3b` regional pairing tiers (1–3 across 13 cohorts) and `H4` same-donor DLPFC depth-band correlations (Table V)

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
export HTTPS_PROXY="http://127.0.0.1:7890"
export HF_TOKEN="hf_xxxxxxxxxxxxxxxxxxxxxxxxx"

python scripts/upload_datasets.py \
    --dataset-dir /path/to/hf_dataset \
    --repo-id yueguangpo/RealPanel-ST
```

### Push Code Repository to GitHub

```bash
bash scripts/push_github.sh git@github.com:distanceandapple-cpu/RealPanel-ST.git
```
