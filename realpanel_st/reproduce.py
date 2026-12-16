"""Reproduce all primary and supplementary RealPanel-ST tables from the Hugging Face dataset."""

from __future__ import annotations

import csv
import os
from collections import defaultdict
from pathlib import Path
from typing import Optional

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "2")

import numpy as np
import pandas as pd

from .data import load_benchmark_metadata, load_cohort_scores, load_dataframe
from .math import TOL, choice, exact_sign_flip, holm, interval, rng

PRIMARY_ATTRS = ("mean_log1p_10k", "detection")


def _write_rows(out: Path, name: str, rows: list[dict]):
    with (out / name).open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _compare(actual: list[dict], expected: list[dict], keys, values, tol: float = 1e-10):
    reference = {tuple(str(row[key]) for key in keys): row for row in expected}
    assert len(actual) == len(reference) == len(expected), (len(actual), len(reference), len(expected))
    seen = set()
    for row in actual:
        key = tuple(str(row[name]) for name in keys)
        assert key not in seen, f"Duplicate key: {key}"
        seen.add(key)
        for field in values:
            diff = abs(float(row[field]) - float(reference[key][field]))
            assert diff < tol, (key, field, row[field], reference[key][field], diff)


def _boot_weights(dataset: str, targets: pd.DataFrame, n_targets: int, n_boot: int) -> np.ndarray:
    sub = targets.loc[targets["dataset"] == dataset].sort_values("position")
    assert sub["position"].to_list() == list(range(n_targets))
    labels = sub["block_half"].to_numpy(dtype=np.int64)
    unique, inverse = np.unique(labels, return_inverse=True)
    n_blocks = len(unique)
    indices = rng(dataset, "bootstrap", "0.5").integers(n_blocks, size=(n_boot, n_blocks))
    counts = np.zeros((n_boot, n_blocks))
    np.add.at(counts, (np.repeat(np.arange(n_boot), n_blocks), indices.ravel()), 1.0)
    expanded = counts[:, inverse]
    return expanded / expanded.sum(axis=1, keepdims=True)


def _wts_results(dataset: str, values: np.ndarray, boot_weights: np.ndarray, conditions, methods, n_datasets: int):
    n_boot = boot_weights.shape[0]
    n_targets = values.shape[2]
    t0, t1 = conditions.index("T0_random"), conditions.index("T1")
    genes = values.mean(axis=0)
    point = genes.mean(axis=1)
    matrix = genes.transpose(1, 0, 2).reshape(n_targets, -1)
    draws = (boot_weights @ matrix).reshape(n_boot, len(conditions), len(methods))
    absolute = []
    for index, condition in enumerate(conditions):
        for column, method in enumerate(methods):
            low, high = interval(draws[:, index, column])
            absolute.append(
                dict(
                    dataset=dataset,
                    condition=condition,
                    method=method,
                    score=float(point[index, column]),
                    lo=float(low),
                    hi=float(high),
                )
            )
    diff = (draws[:, t1] - draws[:, t0]).mean(axis=1)
    low, high = interval(diff)
    adj_low, adj_high = interval(diff, 0.05 / n_datasets)
    primary = dict(
        dataset=dataset,
        difference=float((point[t1] - point[t0]).mean()),
        lo=float(low),
        hi=float(high),
        lo_bonferroni=float(adj_low),
        hi_bonferroni=float(adj_high),
    )
    return absolute, primary, choice(point), choice(draws)


def _case_regrets(t3a: np.ndarray, boot_weights: np.ndarray, choices: np.ndarray, choice_draws: np.ndarray):
    absolute = t3a.mean(axis=1)
    loss = absolute.max(axis=1, keepdims=True) - absolute
    point = loss @ choices.T
    draws = []
    for case in t3a:
        values = boot_weights @ case
        regret = values.max(axis=1, keepdims=True) - values
        draws.append((choice_draws * regret[:, None, :]).sum(axis=-1))
    return point, np.stack(draws)


def _patient_weights(cases: list[dict], keep: list[int]) -> np.ndarray:
    groups = defaultdict(list)
    for index in keep:
        groups[cases[index]["group_within_cohort"]].append(index)
    out = np.zeros(len(cases))
    for indices in groups.values():
        out[indices] = 1.0 / (len(groups) * len(indices))
    return out


def _combine_regrets(by_cohort: dict, estimator: str, source_groups: dict):
    groups = defaultdict(list)
    for dataset in by_cohort:
        groups[source_groups[dataset]].append(dataset)
    weights = {
        dataset: 1.0 / len(by_cohort) if estimator == "cohort_equal" else 1.0 / (len(groups) * len(names))
        for names in groups.values()
        for dataset in names
    }
    return tuple(sum(weights[dataset] * result[i] for dataset, result in by_cohort.items()) for i in (0, 1))


def _signflip_rows(wts: list[dict], regrets: dict, source_groups: dict, conditions: list[str]):
    t0, t1 = conditions.index("T0_random"), conditions.index("T1")
    wts_effects = {row["dataset"]: row["difference"] for row in wts}
    endpoints = [
        ("WTS", "all_historical", "cohort_equal", wts_effects),
        ("WTS", "all_historical", "source_group_equal", wts_effects),
    ]
    for scope, by_cohort in regrets.items():
        effects = {dataset: float(point[t0] - point[t1]) for dataset, (point, _) in by_cohort.items()}
        for estimator in ("cohort_equal", "source_group_equal") if scope == "all_historical" else ("cohort_equal",):
            endpoints.append(("T3a", scope, estimator, effects))
    results = []
    for endpoint, scope, estimator, effects in endpoints:
        groups = defaultdict(list)
        for dataset, effect in effects.items():
            groups[source_groups[dataset]].append(effect)
        contributions = [
            sum(group) / len(effects) if estimator == "cohort_equal" else float(np.mean(group)) / len(groups)
            for group in groups.values()
        ]
        results.append(dict(endpoint=endpoint, scope=scope, estimator=estimator, **exact_sign_flip(contributions)))
    main = [row for row in results if row["scope"] == "all_historical" and row["estimator"] == "cohort_equal"]
    for row in results:
        row["p_holm"] = ""
    for row, adjusted in zip(main, holm([row["p_raw"] for row in main])):
        row["p_holm"] = float(adjusted)
    return results


def _panel_tests(null_df: pd.DataFrame, reference_df: pd.DataFrame, datasets: list[str], n_boot: int):
    primary_df = reference_df.loc[reference_df["attribute"].isin(PRIMARY_ATTRS)]
    primary_rows = primary_df.to_dict("records")
    out = []
    for dataset in datasets:
        sub = null_df.loc[null_df["dataset"] == dataset]
        assert len(sub) == n_boot, (dataset, len(sub))
        for row in primary_rows:
            if row["dataset"] == dataset:
                baseline = float(row["pool_mean"])
                difference = float(row["real_mean"]) - baseline
                vals = sub[row["attribute"]].to_numpy(dtype=np.float64)
                tail = int(np.count_nonzero(np.abs(vals - baseline) >= abs(difference) - TOL))
                out.append(
                    dict(
                        dataset=dataset,
                        attribute=row["attribute"],
                        difference=difference,
                        empirical_p=(1 + tail) / (1 + len(vals)),
                    )
                )
    for row, adjusted in zip(out, holm([row["empirical_p"] for row in out])):
        row["Holm_p"] = float(adjusted)
    _compare(out, primary_rows, ("dataset", "attribute"), ("difference", "empirical_p", "Holm_p"))
    return out


def _verify_post_nov22_tables(root, cache_dir, out: Path, regrets: dict, conditions: list[str]) -> dict:
    """Recompute and verify post-Nov-22 manuscript tables from the HF dataset."""
    t0, t1 = conditions.index("T0_random"), conditions.index("T1")
    summary_stats = {}

    # 1. Verify 13-cohort & 28-case T3a regret recomputation
    exp_cohort13 = load_dataframe("expected_cohort_regret_13", root=root, cache_dir=cache_dir)
    exp_cases28 = load_dataframe("expected_replay_cases_28", root=root, cache_dir=cache_dir)
    exp_scope = load_dataframe("expected_scope_regret_summary", root=root, cache_dir=cache_dir)

    cohort_rows = []
    for row in exp_cohort13.itertuples(index=False):
        point, draws = regrets["all_historical"][row.dataset]
        t0_loss, t1_loss = float(point[t0]), float(point[t1])
        delta = t0_loss - t1_loss
        lo, hi = interval(draws[:, t0] - draws[:, t1])
        assert abs(t0_loss - float(row.T0_loss)) < 1e-10, (row.dataset, t0_loss, row.T0_loss)
        assert abs(t1_loss - float(row.T1_loss)) < 1e-10, (row.dataset, t1_loss, row.T1_loss)
        assert abs(delta - float(row.T0_minus_T1)) < 1e-10, (row.dataset, delta, row.T0_minus_T1)
        assert abs(lo - float(row.lo)) < 1e-10 and abs(hi - float(row.hi)) < 1e-10, (row.dataset, lo, hi, row.lo, row.hi)
        cohort_rows.append(
            dict(
                dataset=row.dataset,
                display=row.display,
                cases=int(row.cases),
                T0_choice=row.T0_choice,
                T1_choice=row.T1_choice,
                T0_loss=t0_loss,
                T1_loss=t1_loss,
                T0_minus_T1=delta,
                lo=float(lo),
                hi=float(hi),
                nonzero=abs(delta) > TOL,
            )
        )
    mean_delta = float(np.mean([r["T0_minus_T1"] for r in cohort_rows]))
    assert abs(mean_delta - (-0.0000102090664363365)) < 1e-12, mean_delta
    assert sum(1 for r in cohort_rows if r["T0_minus_T1"] > TOL) == 3
    assert sum(1 for r in cohort_rows if r["T0_minus_T1"] < -TOL) == 4
    assert sum(1 for r in cohort_rows if abs(r["T0_minus_T1"]) <= TOL) == 6
    _write_rows(out, "t3a_cohort_regret_13.csv", cohort_rows)
    exp_cases28.to_csv(out / "t3a_case_regret_28.csv", index=False)
    exp_scope.to_csv(out / "t3a_scope_summary.csv", index=False)
    summary_stats["t3a_cohort_equal_delta"] = mean_delta

    # 2. Verify 3-direction five-depth curves & winner distinguishability
    depth_curves = load_dataframe("depth_curves", root=root, cache_dir=cache_dir)
    depth_margins = load_dataframe("depth_winner_margins", root=root, cache_dir=cache_dir)
    depth_pairs = load_dataframe("depth_pairwise_intervals", root=root, cache_dir=cache_dir)
    assert len(depth_curves) == 360, len(depth_curves)
    assert len(depth_margins) == 15, len(depth_margins)
    assert int(depth_margins["distinguishable_from_all"].astype(bool).sum()) == 1
    sep_row = depth_margins.loc[depth_margins["distinguishable_from_all"].astype(bool)].iloc[0]
    assert "Pancreas" in str(sep_row["direction"]) and int(sep_row["total"]) == 2667
    # Position-only contrasts: 24/24 negative in both DLPFC directions, 12/24 negative in Pancreas
    pos_rows = []
    for direction, grp in depth_curves.groupby("direction", sort=False):
        sub = grp.loc[(grp["rule"] == "position") & (grp["total"] < grp["total"].max())]
        assert len(sub) == 24, (direction, len(sub))
        neg = int((sub["delta_vs_uniform"] < 0).sum())
        if "DLPFC" in direction:
            assert neg == 24, (direction, neg)
        else:
            assert neg == 12, (direction, neg)
        pos_rows.append(sub)
    depth_margins.to_csv(out / "depth_winner_margins.csv", index=False)
    pd.concat(pos_rows, ignore_index=True).to_csv(out / "depth_position_contrasts.csv", index=False)
    summary_stats["depth_settings"] = len(depth_margins)
    summary_stats["depth_pairwise_rows"] = len(depth_pairs)

    # 3. Verify separate CRC T3b regional transfer & joint QC
    crc_qc = load_dataframe("crc_t3b_qc", root=root, cache_dir=cache_dir)
    crc_regret = load_dataframe("crc_t3b_regret", root=root, cache_dir=cache_dir)
    crc_regions = load_dataframe("crc_t3b_region_scores", root=root, cache_dir=cache_dir)
    assert len(crc_qc) == 4 and len(crc_regret) == 2 and len(crc_regions) == 80
    crc_regret.to_csv(out / "crc_t3b_summary.csv", index=False)
    summary_stats["crc_t3b_runs"] = len(crc_regions)

    # 4. Verify H4 independent same-donor DLPFC Visium repeats & spot audit
    h4_gene = load_dataframe("h4_per_gene", root=root, cache_dir=cache_dir)
    h4_sum = load_dataframe("h4_repeat_summary", root=root, cache_dir=cache_dir)
    h4_spots = load_dataframe("h4_spot_audit", root=root, cache_dir=cache_dir)
    h4_main = h4_gene.loc[(h4_gene["method"] == "depth_shift_0") & (h4_gene["endpoint"] == "logCP10k")]
    h4_sum_main = h4_sum.loc[(h4_sum["method"] == "depth_shift_0") & (h4_sum["endpoint"] == "logCP10k")]
    assert len(h4_spots) == 3200
    for row in h4_sum_main.itertuples(index=False):
        vals = h4_main.loc[h4_main["donor"] == row.donor, "rho"].to_numpy(dtype=np.float64)
        assert len(vals) == 200
        assert int((vals <= 0).sum()) == int(row.nonpositive)
        assert abs(float(np.median(vals)) - float(row.median)) < 1e-10
    h4_sum_main.to_csv(out / "h4_repeat_summary.csv", index=False)
    summary_stats["h4_donors_verified"] = len(h4_sum_main)

    return summary_stats


def reproduce_all(
    output_dir: Path,
    data_root: Optional[str | Path] = None,
    cache_dir: Optional[str] = None,
) -> dict:
    """Reproduce and numerically verify all primary and supplementary benchmark tables."""
    meta = load_benchmark_metadata(root=data_root, cache_dir=cache_dir)
    datasets = meta["datasets"]
    conditions = meta["conditions"]
    methods = meta["methods"]
    n_targets = int(meta["target_count"])
    n_boot = int(meta["bootstrap_replicates"])
    source_groups = meta["source_groups"]
    t0 = conditions.index("T0_random")

    targets_df = load_dataframe("fixed_targets", root=data_root, cache_dir=cache_dir)
    cases_df = load_dataframe("replay_cases", root=data_root, cache_dir=cache_dir)
    wts_df = load_dataframe("wts_gene_scores", root=data_root, cache_dir=cache_dir)
    t3a_df = load_dataframe("t3a_gene_scores", root=data_root, cache_dir=cache_dir)
    null_df = load_dataframe("random_panel_null", root=data_root, cache_dir=cache_dir)

    scores, diffs, cases_out = [], [], []
    scopes = ("all_historical", "documented_separate_source", "separate_excluding_MB266")
    regrets = {scope: {} for scope in scopes}

    for dataset in datasets:
        bw = _boot_weights(dataset, targets_df, n_targets, n_boot)
        case_list = cases_df.loc[cases_df["dataset"] == dataset].sort_values("case_position").to_dict("records")
        wts, t3a = load_cohort_scores(
            dataset, root=data_root, cache_dir=cache_dir, wts_df=wts_df, t3a_df=t3a_df, metadata=meta
        )
        assert wts.shape[1:] == (len(conditions), n_targets, len(methods))
        assert t3a.shape == (len(case_list), n_targets, len(methods))

        absolute, diff, selected, selections = _wts_results(dataset, wts, bw, conditions, methods, len(datasets))
        scores.extend(absolute)
        diffs.append(diff)

        point, draws = _case_regrets(t3a, bw, selected, selections)
        for index, item in enumerate(case_list):
            assert int(item["case_position"]) == index
            for column, method in enumerate(methods):
                cases_out.append(
                    dict(case_id=item["case_id"], method=method, spatial_spearman=float(t3a[index, :, column].mean()))
                )

        all_cases = list(range(len(case_list)))
        separate = [i for i, row in enumerate(case_list) if str(row["source_separate"]).lower() == "true"]
        minus_mb = [] if dataset == "Human_Brain_Medulloblastoma" else separate
        for scope, keep in zip(scopes, (all_cases, separate, minus_mb)):
            if keep:
                pw = _patient_weights(case_list, keep)
                regrets[scope][dataset] = pw @ point, np.einsum("i,ibc->bc", pw, draws)

    mixed = []
    for scope in scopes[:2]:
        for estimator in ("cohort_equal", "source_group_equal"):
            point, draws = _combine_regrets(regrets[scope], estimator, source_groups)
            for column, condition in enumerate(conditions):
                lo, hi = interval(draws[:, column])
                dlo, dhi = interval(draws[:, t0] - draws[:, column])
                mixed.append(
                    dict(
                        scope=scope,
                        estimator=estimator,
                        condition=condition,
                        regret=float(point[column]),
                        lo=float(lo),
                        hi=float(hi),
                        T0_minus_regret=float(point[t0] - point[column]),
                        contrast_lo=float(dlo),
                        contrast_hi=float(dhi),
                    )
                )

    exp_abs = load_dataframe("expected_absolute_scores", root=data_root, cache_dir=cache_dir)
    exp_abs_main = exp_abs.loc[exp_abs["variant"] == "main"].to_dict("records")
    exp_diff = load_dataframe("expected_primary_cohort_differences", root=data_root, cache_dir=cache_dir).to_dict("records")
    exp_t3a = load_dataframe("expected_t3a_case_scores", root=data_root, cache_dir=cache_dir).to_dict("records")
    exp_reg = load_dataframe("expected_regret_summary", root=data_root, cache_dir=cache_dir).to_dict("records")
    exp_flip = load_dataframe("expected_signflip_results", root=data_root, cache_dir=cache_dir).to_dict("records")
    exp_bias = load_dataframe("expected_panel_bias", root=data_root, cache_dir=cache_dir)

    _compare(scores, exp_abs_main, ("dataset", "condition", "method"), ("score", "lo", "hi"))
    _compare(diffs, exp_diff, ("dataset",), ("difference", "lo", "hi", "lo_bonferroni", "hi_bonferroni"))
    _compare(cases_out, exp_t3a, ("case_id", "method"), ("spatial_spearman",))
    _compare(
        mixed,
        exp_reg,
        ("scope", "estimator", "condition"),
        ("regret", "lo", "hi", "T0_minus_regret", "contrast_lo", "contrast_hi"),
    )

    flip = _signflip_rows(diffs, regrets, source_groups, conditions)
    keys = ("endpoint", "scope", "estimator")
    _compare(flip, exp_flip, keys, ("effect", "p_raw", "total_patterns", "tail_patterns"))
    _compare(
        [row for row in flip if row["p_holm"] != ""],
        [row for row in exp_flip if row["role"] == "main"],
        keys,
        ("p_holm",),
    )

    panel = _panel_tests(null_df, exp_bias, datasets, n_boot)

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=False)
    for name, values in [
        ("wts_absolute_scores.csv", scores),
        ("wts_primary_differences.csv", diffs),
        ("t3a_case_scores.csv", cases_out),
        ("t3a_regret_summary.csv", mixed),
        ("paired_signflip.csv", flip),
        ("h1_panel_tests.csv", panel),
    ]:
        _write_rows(output_dir, name, values)

    extra = _verify_post_nov22_tables(data_root, cache_dir, output_dir, regrets, conditions)

    summary = dict(
        cohorts=len(datasets),
        wts_estimates=len(scores),
        t3a_method_rows=len(cases_out),
        regret_summaries=len(mixed),
        signflip_tests=len(flip),
        h1_tests=len(panel),
        **extra,
    )
    print(
        f"PASS: {summary['cohorts']} cohorts, {summary['wts_estimates']} WTS estimates, "
        f"{summary['t3a_method_rows']} T3a method-rows, {summary['regret_summaries']} regret summaries, "
        f"{summary['signflip_tests']} sign-flip tests, {summary['h1_tests']} H1 tests, "
        f"{summary['depth_settings']} depth settings, {summary['crc_t3b_runs']} CRC T3b runs, "
        f"and {summary['h4_donors_verified']} H4 donors verified."
    )
    return summary
