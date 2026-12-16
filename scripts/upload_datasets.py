"""Validate and upload the curated RealPanel-ST Parquet dataset to Hugging Face Hub.

Mirrors the TEDBench ``scripts/upload_datasets.py`` workflow:
1. Validates local Parquet files and SHA-256 integrity.
2. Verifies ``datasets.load_dataset`` compatibility on every config.
3. Creates (if needed) and uploads the dataset repository to Hugging Face Hub.

Example:
    export HTTPS_PROXY="http://127.0.0.1:7890"
    export HF_TOKEN="hf_xxxxxxxxxxxxxxxxxxxxxxxxx"
    python scripts/upload_datasets.py \
        --dataset-dir ../hf_dataset \
        --repo-id BraisedTurnipTips/RealPanel-ST
"""

from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path

from realpanel_st.data import DATASET_CONFIGS, load_config


def verify_sha256sums(dataset_dir: Path) -> int:
    sums_file = dataset_dir / "SHA256SUMS"
    if not sums_file.is_file():
        raise FileNotFoundError(f"Missing SHA256SUMS in {dataset_dir}")
    checked = 0
    for line in sums_file.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        expected_hash, rel_path = line.split("  ", 1)
        fp = dataset_dir / rel_path
        if not fp.is_file():
            raise FileNotFoundError(f"Listed file missing: {fp}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected_hash:
            raise ValueError(f"SHA-256 mismatch for {rel_path}: {actual} != {expected_hash}")
        checked += 1
    return checked


def validate_local_dataset(dataset_dir: Path) -> dict:
    n_files = verify_sha256sums(dataset_dir)
    rows = {}
    for cfg in DATASET_CONFIGS:
        ds = load_config(cfg, root=dataset_dir, split="test")
        rows[cfg] = len(ds)
        assert len(ds) > 0, f"Empty config: {cfg}"
    return {"files_verified": n_files, "configs_verified": len(rows), "total_rows": sum(rows.values())}


def upload(dataset_dir: Path, repo_id: str, token: str | None, private: bool, commit_message: str, dry_run: bool):
    stats = validate_local_dataset(dataset_dir)
    print(
        f"Local validation PASSED: {stats['files_verified']} files, "
        f"{stats['configs_verified']} configs, {stats['total_rows']:,} total rows."
    )
    if dry_run:
        print("Dry run complete; skipping Hugging Face Hub upload.")
        return

    from huggingface_hub import HfApi

    resolved_token = token or os.environ.get("HF_TOKEN") or os.environ.get("HUGGINGFACE_HUB_TOKEN")
    api = HfApi(token=resolved_token)
    who = api.whoami()
    print(f"Authenticated on Hugging Face Hub as: {who.get('name', who)}")

    api.create_repo(repo_id=repo_id, repo_type="dataset", private=private, exist_ok=True)
    result = api.upload_folder(
        folder_path=str(dataset_dir),
        repo_id=repo_id,
        repo_type="dataset",
        commit_message=commit_message,
    )
    print(f"Upload complete: https://huggingface.co/datasets/{repo_id}")
    print(f"Commit info: {result}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset-dir", required=True, type=Path, help="Local hf_dataset directory")
    parser.add_argument("--repo-id", required=True, help="Target Hugging Face dataset repo ID (e.g. user/RealPanel-ST)")
    parser.add_argument("--token", default=None, help="Hugging Face write token (or set HF_TOKEN env var)")
    parser.add_argument("--private", action="store_true", help="Create/keep repository private")
    parser.add_argument("--commit-message", default="Upload RealPanel-ST v0.2.0 benchmark dataset", help="Hub commit message")
    parser.add_argument("--dry-run", action="store_true", help="Validate locally without uploading")
    args = parser.parse_args()
    upload(args.dataset_dir.resolve(), args.repo_id, args.token, args.private, args.commit_message, args.dry_run)


if __name__ == "__main__":
    main()
