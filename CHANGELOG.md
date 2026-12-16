# Changelog

All notable changes to **RealPanel-ST** are documented in this file.

## [0.2.0] - 2026-12-16

### Added
- **TEDBench-style packaging & Hugging Face integration**:
  - Installable Python package `realpanel_st` (`pyproject.toml`) with unified CLI `realpanel-st` (`reproduce`, `evaluate`, `figures`, `info`).
  - Native Hugging Face `datasets` Parquet repository (`hf_dataset/`) with YAML Dataset Card (`CC-BY-4.0`) and seamless Hub-or-local loading via `realpanel_st.data.hf_datasets`.
  - Dataset upload utility (`scripts/upload_datasets.py`) and GitHub push helper (`scripts/push_github.sh`).
  - Automated CI workflow (`.github/workflows/ci.yml`) and `pytest` unit test suite (`tests/`).
- **Post-2026-11-22 manuscript experiments integrated into dataset & reproduction pipeline**:
  - **DLPFC reverse five-depth curve** (`Br5314 -> Br6432`, 360 scoring slots / 294 distinct predictions) and **bidirectional 150-pair simultaneous winner distinguishability intervals**.
  - **Human Pancreas (`HG1 -> HG2`) five-depth curve** (360 scoring slots / 294 distinct predictions, panel-normalized SpaLSTF) and **300-pair within-depth simultaneous intervals**.
  - **Separate CRC (`P2CRC <-> P5CRC`) T3b 512 µm joint-QC & five-method regional transfer rerun** (80 scored combinations, per-gene and per-region scores, selection regret).
  - **H4 independent same-donor DLPFC Visium section repeats** (`GSE307403` vs `GSE333974`, `Br5314` and `Br6432` across six 250 µm cortical depth bands) and **3,200-spot geometric filtering & QC audit**.
  - **13-cohort & 28-case T3a regret recomputation** and source-restricted subset sensitivity tables.
  - **Manuscript Figure 1–6 generator** (`realpanel-st figures`) reproducing publication-ready PNG and PDF figures directly from the Hugging Face dataset.

### Changed
- Replaced the monolithic local ZIP archive (`v0.1.0-rc1`) with separated GitHub code repository (`BSD-3-Clause`) and Hugging Face Parquet dataset (`CC-BY-4.0`).
- Included ordered effective panel gene lists (`benchmark_panels`) and labels (`panel_labels`) in the Hugging Face dataset for one-command full reproduction.

## [0.1.0-rc1] - 2026-11-22

- Initial local release candidate reproducing 13-cohort WTS estimates, 28 T3a replay cases, 6 exact sign-flip tests, 26 H1 panel attribute tests, and the standalone `evaluate.py` CLI.
