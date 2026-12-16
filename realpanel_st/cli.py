"""Unified command-line interface for RealPanel-ST."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from . import __version__
from .data import DEFAULT_HF_REPO, list_configs, load_benchmark_metadata
from .evaluate import audit_query, mask_query, score_files, smoke_test, thin_query


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="realpanel-st",
        description="RealPanel-ST: Depth-aware spatial gene imputation benchmark and evaluation CLI.",
    )
    parser.add_argument("--version", action="version", version=f"realpanel-st {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    # info
    info_p = sub.add_parser("info", help="Print benchmark metadata and available Hugging Face dataset configs")
    info_p.add_argument("--data-root", default=None, help=f"HF Hub repo ID or local dataset dir (default: {DEFAULT_HF_REPO})")

    # reproduce
    rep_p = sub.add_parser("reproduce", help="Reproduce and verify all primary and supplementary benchmark tables")
    rep_p.add_argument("--output", required=True, type=Path, help="New output directory for reproduced tables")
    rep_p.add_argument("--data-root", default=None, help=f"HF Hub repo ID or local dataset dir (default: {DEFAULT_HF_REPO})")
    rep_p.add_argument("--cache-dir", default=None, help="Optional Hugging Face cache directory")

    # figures
    fig_p = sub.add_parser("figures", help="Regenerate manuscript Figures 1–6 (PNG and PDF)")
    fig_p.add_argument("--output", required=True, type=Path, help="Output directory for figures")
    fig_p.add_argument("--data-root", default=None, help=f"HF Hub repo ID or local dataset dir (default: {DEFAULT_HF_REPO})")
    fig_p.add_argument("--cache-dir", default=None, help="Optional Hugging Face cache directory")

    # evaluate
    eval_p = sub.add_parser("evaluate", help="Standalone query masking, auditing, count thinning, and 200-target scoring")
    eval_sub = eval_p.add_subparsers(dest="eval_command", required=True)

    sc = eval_sub.add_parser("score", help="Score aligned prediction and truth H5AD objects")
    for flag in ("prediction", "truth", "targets", "output"):
        sc.add_argument(f"--{flag}", required=True, type=Path)

    mk = eval_sub.add_parser("mask", help="Construct an explicit visible panel query")
    for flag in ("source", "panel", "targets", "output"):
        mk.add_argument(f"--{flag}", required=True, type=Path)
    mk.add_argument("--units", type=Path)
    mk.add_argument("--development", type=Path)
    mk.add_argument("--normalize", action="store_true")

    th = eval_sub.add_parser("thin", help="Thin counts using explicit frozen probabilities")
    th.add_argument("--counts", required=True, type=Path)
    th.add_argument("--output", required=True, type=Path)
    th.add_argument("--seed", required=True, type=int)
    th.add_argument("--retention", default=1.0, type=float)
    th.add_argument("--clip", type=float, nargs=2)
    th.add_argument("--gene-probability", type=Path)
    th.add_argument("--unit-probability", type=Path)
    th.add_argument("--normalize", action="store_true")

    au = eval_sub.add_parser("audit", help="Audit query fields and hidden-target exclusion")
    au.add_argument("--query", required=True, type=Path)
    au.add_argument("--targets", required=True, type=Path)
    au.add_argument("--development", type=Path)
    au.add_argument("--panel", type=Path)

    eval_sub.add_parser("smoke-test", help="Run self-contained scoring and query isolation test")
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "info":
        meta = load_benchmark_metadata(root=args.data_root)
        payload = {
            "version": __version__,
            "data_root": args.data_root or DEFAULT_HF_REPO,
            "benchmark": meta,
            "dataset_configs": len(list_configs()),
            "configs": [c["config"] for c in list_configs()],
        }
        print(json.dumps(payload, indent=2, ensure_ascii=False))
    elif args.command == "reproduce":
        from .reproduce import reproduce_all

        reproduce_all(args.output, data_root=args.data_root, cache_dir=args.cache_dir)
    elif args.command == "figures":
        from .figures import generate_figures

        generate_figures(args.output, data_root=args.data_root, cache_dir=args.cache_dir)
    elif args.command == "evaluate":
        if args.eval_command == "score":
            score_files(args.prediction, args.truth, args.targets, args.output)
        elif args.eval_command == "mask":
            mask_query(
                args.source,
                args.panel,
                args.targets,
                args.output,
                units=args.units,
                development=args.development,
                normalize=args.normalize,
            )
        elif args.eval_command == "thin":
            thin_query(
                args.counts,
                args.output,
                args.seed,
                retention=args.retention,
                clip=args.clip,
                gene_probability=args.gene_probability,
                unit_probability=args.unit_probability,
                normalize=args.normalize,
            )
        elif args.eval_command == "audit":
            res = audit_query(args.query, args.targets, development=args.development, panel=args.panel)
            if not res["passed"]:
                raise SystemExit(1)
        elif args.eval_command == "smoke-test":
            smoke_test()


if __name__ == "__main__":
    main()
