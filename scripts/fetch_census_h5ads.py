#!/usr/bin/env python3
"""
fetch_census_h5ads.py — Downloads the 7 CELLxGENE Census 2025-11-08 source h5ads
listed in data/manifest/human_census_2025_11_08_h5ads.json.

Downloads to <data-dir>/<dataset_id>.h5ad (default data/raw/) using curl -C -
(resume), verifies each file by exact byte size (size_bytes), and prints the
expected S3 ETag for the user to compare with a HEAD request, e.g.:
    curl -sI <url>   (compare the ETag header)

No upstream SHA-256 exists for these files (verified settled negative
2026-11-30; see the manifest's sha256_note), so verification is by exact byte
size only, plus the ETag fingerprint. After a successful download the local
SHA-256 is computed and printed so it can be recorded in the manifest.

Total download is ~91.2 GB (91,247,869,589 bytes); the total is printed up
front. Use --only <dataset_id-or-cohort> to download a single file.
"""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path


def compute_sha256(file_path: Path, chunk_size: int = 65536) -> str:
    hasher = hashlib.sha256()
    with open(file_path, "rb") as f:
        while chunk := f.read(chunk_size):
            hasher.update(chunk)
    return hasher.hexdigest()


def main():
    parser = argparse.ArgumentParser(description="Fetch CELLxGENE Census 2025-11-08 source h5ads.")
    parser.add_argument("--only", type=str, default=None,
                        help="Download only this dataset ID or cohort name (e.g. 37a17b78-4864-4a42-b67b-31c00962795a or MSSM_DLPFC)")
    parser.add_argument("--data-dir", type=str, default=None,
                        help="Download directory (default: data/raw)")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    manifest_path = repo_root / "data" / "manifest" / "human_census_2025_11_08_h5ads.json"
    with open(manifest_path, "r") as f:
        manifest = json.load(f)

    data_dir = Path(args.data_dir) if args.data_dir else repo_root / "data" / "raw"
    partial_dir = data_dir / ".partial"
    data_dir.mkdir(parents=True, exist_ok=True)
    partial_dir.mkdir(parents=True, exist_ok=True)

    url_template = manifest["url_template"]
    datasets = manifest["datasets"]

    selected = {}
    for dataset_id, info in datasets.items():
        if args.only and args.only != dataset_id and args.only.lower() != info["cohort"].lower():
            continue
        selected[dataset_id] = info
    if args.only and not selected:
        print(f"[ERROR] No Census dataset matches --only {args.only!r}.")
        print(f"        Dataset IDs: {', '.join(datasets)}")
        print(f"        Cohorts: {', '.join(info['cohort'] for info in datasets.values())}")
        sys.exit(1)

    total_bytes = sum(info["size_bytes"] for info in selected.values())
    print(f"[INFO] Census {manifest['census_version']}: {len(selected)} file(s), "
          f"total {total_bytes} bytes ({total_bytes / 1e9:.1f} GB).")
    print(f"[INFO] Destination: {data_dir}")
    print("[WARN] No upstream SHA-256 exists for these files; verification is by exact byte size only,")
    print("       plus the S3 ETag fingerprint printed per file (compare with curl -sI <url>).")

    for dataset_id, info in selected.items():
        cohort = info["cohort"]
        filename = f"{dataset_id}.h5ad"
        url = url_template.format(dataset_id=dataset_id)
        expected_size = info["size_bytes"]
        expected_etag = info.get("etag")
        target_path = data_dir / filename

        print(f"[FILE] {cohort} ({dataset_id}): {expected_size} bytes")
        if expected_etag:
            print(f"       Expected S3 ETag: {expected_etag}  (check: curl -sI {url} | grep -i etag)")

        if target_path.exists():
            actual_size = target_path.stat().st_size
            if actual_size == expected_size:
                print(f"[OK] {filename} exists and size verified ({actual_size} bytes).")
                continue
            print(f"[WARN] {filename} exists but size mismatch (expected {expected_size}, got {actual_size}). Re-downloading...")

        partial_path = partial_dir / filename
        partial_path.parent.mkdir(parents=True, exist_ok=True)
        print(f"[FETCH] Downloading {filename} from {url}...")
        cmd = ["curl", "-f", "-C", "-", "-L", "--retry", "5", "--retry-delay", "2",
               "-o", str(partial_path), url]
        res = subprocess.run(cmd)
        if res.returncode != 0:
            print(f"[ERROR] Download failed for {filename} (curl exit code {res.returncode})")
            partial_path.unlink(missing_ok=True)
            sys.exit(1)

        downloaded_size = partial_path.stat().st_size
        if downloaded_size != expected_size:
            print(f"[ERROR] Size mismatch for downloaded file {filename}:")
            print(f"  Expected: {expected_size} bytes")
            print(f"  Got:      {downloaded_size} bytes")
            partial_path.unlink(missing_ok=True)
            sys.exit(1)

        local_sha = compute_sha256(partial_path)
        partial_path.rename(target_path)
        print(f"[DONE] Successfully downloaded and size-verified {filename} ({downloaded_size} bytes).")
        print(f"       Local SHA-256: {local_sha}")
        print(f"       Record it in data/manifest/human_census_2025_11_08_h5ads.json under {dataset_id}.")


if __name__ == "__main__":
    main()
