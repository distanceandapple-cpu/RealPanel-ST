# Changelog

All notable changes to **RealPanel-ST** are documented in this file.

## [0.2.1] - 2026-12-17

### Changed
- **Aligned repository, figures, and Hugging Face dataset with the 9-page IEEE/ACM TCBB manuscript**:
  - Unified the benchmark strictly around the **13 common cohorts × 6 methods** (`574` frozen tasks, `3,444` predictions, `24` WTS records, `28` measured targeted replay cases).
  - Removed the separate 5-method `CRC_P2_P5` cohort row from `cohorts` (13 rows) and removed the six `crc_t3b_*` dataset configs (35 curated Parquet configs total).
  - Updated `realpanel_st/figures.py` so **Figure 1A** renders the 13 common cohorts and **Figure 6A** renders T3b pairing tiers 1–3 (`7 / 4 / 2`), matching the manuscript exactly.
  - Updated `README.md` and `REPRODUCTION.md` table mappings to match the consolidated **Table I–Table V** numbering and manuscript wording.

## [0.2.0] - 2026-12-16

### Added
- TEDBench-style installable Python package `realpanel_st` (`pyproject.toml`, `realpanel-st` CLI, Hub/local dataset loader, CI, tests) and multi-config Hugging Face Parquet dataset (`CC-BY-4.0`).
- Integrated post-2026-11-22 experiments: DLPFC bidirectional and Pancreas five-depth curves with simultaneous intervals, H4 same-donor DLPFC Visium repeats and 3,200-spot audit, 13-cohort / 28-case T3a regret recomputation, and manuscript Figures 1–6 regeneration.

## [0.1.0-rc1] - 2026-11-22

- Initial local release candidate reproducing 13-cohort WTS estimates, 28 T3a replay cases, 6 exact sign-flip tests, 26 H1 panel attribute tests, and the standalone `evaluate.py` CLI.
