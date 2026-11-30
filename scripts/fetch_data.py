#!/usr/bin/env python3
"""
fetch_data.py — Downloads missing datasets declared in data/manifest/*.json.
Downloads to data/raw/.partial/ using curl -C -, verifies SHA-256, and renames into place.
Supports optional --only <name> filter.

Verification: manifests with a "sha256" value are verified by SHA-256 as before.
Manifests with "sha256": null (no upstream checksum is published, e.g. CELLxGENE
datasets and GEO supplementary files) are verified by exact byte size
("size_bytes", required in that case) instead. A clear warning is printed that
no upstream checksum exists, and after a successful download the local SHA-256
is computed and printed so it can be recorded in the manifest.
"""

import argparse
import hashlib
import json
import os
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
    parser = argparse.ArgumentParser(description="Fetch missing data defined in manifests.")
    parser.add_argument("--only", type=str, default=None, help="Download only the specified filename")
    parser.add_argument("--include-optional", action="store_true", help="Also fetch datasets marked optional in the manifest")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    manifest_dir = repo_root / "data" / "manifest"
    raw_dir = repo_root / "data" / "raw"
    partial_dir = raw_dir / ".partial"

    raw_dir.mkdir(parents=True, exist_ok=True)
    partial_dir.mkdir(parents=True, exist_ok=True)

    manifest_files = sorted(manifest_dir.glob("*.json"))
    if not manifest_files:
        print(f"Error: No manifests found in {manifest_dir}")
        sys.exit(1)

    for m_path in manifest_files:
        with open(m_path, "r") as f:
            meta = json.load(f)

        if "filename" not in meta:
            # Kind-B descriptive manifest (per-donor/per-file lists, no
            # top-level download entry); fetched by a dedicated script.
            continue

        filename = meta["filename"]
        if args.only and filename != args.only:
            continue

        if meta.get("optional") and not args.include_optional and not args.only:
            print(f"[SKIP] {filename} is optional (use --include-optional).")
            continue

        target_path = raw_dir / filename
        target_path.parent.mkdir(parents=True, exist_ok=True)
        expected_sha = meta.get("sha256")
        expected_size = meta.get("size_bytes")
        url = meta.get("url")

        if expected_sha is None and expected_size is None:
            print(f"[ERROR] Manifest for {filename} has neither sha256 nor size_bytes; cannot verify download.")
            sys.exit(1)

        if expected_sha is None:
            print(f"[WARN] {filename} has no upstream SHA-256 (none is published for this source).")
            print(f"       Verification is by exact byte size only (expected {expected_size} bytes).")

        if target_path.exists():
            if expected_sha is not None:
                actual_sha = compute_sha256(target_path)
                if actual_sha.lower() == expected_sha.lower():
                    print(f"[OK] {filename} exists and SHA-256 verified.")
                    continue
                else:
                    print(f"[WARN] {filename} exists but SHA-256 mismatch. Re-downloading...")
            else:
                actual_size = target_path.stat().st_size
                if actual_size == expected_size:
                    print(f"[OK] {filename} exists and size verified ({actual_size} bytes; no upstream SHA-256, see warning above).")
                    continue
                else:
                    print(f"[WARN] {filename} exists but size mismatch (expected {expected_size}, got {actual_size}). Re-downloading...")

        if not url:
            print(f"[ERROR] No URL provided in manifest for {filename} and file is missing/mismatched.")
            sys.exit(1)

        partial_path = partial_dir / filename
        partial_path.parent.mkdir(parents=True, exist_ok=True)
        print(f"[FETCH] Downloading {filename} from {url}...")
        cmd = ["curl", "-f", "-C", "-", "-L", "--retry", "5", "--retry-delay", "2", "-o", str(partial_path), url]
        res = subprocess.run(cmd)
        if res.returncode != 0:
            print(f"[ERROR] Download failed for {filename} (curl exit code {res.returncode})")
            partial_path.unlink(missing_ok=True)
            sys.exit(1)

        if expected_sha is not None:
            downloaded_sha = compute_sha256(partial_path)
            if downloaded_sha.lower() != expected_sha.lower():
                print(f"[ERROR] Checksum mismatch for downloaded file {filename}:")
                print(f"  Expected: {expected_sha}")
                print(f"  Got:      {downloaded_sha}")
                partial_path.unlink(missing_ok=True)
                sys.exit(1)

            partial_path.rename(target_path)
            print(f"[DONE] Successfully downloaded and verified {filename}")
        else:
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
            print(f"       WARNING: no upstream SHA-256 exists for this file; verification was by exact byte size only.")
            print(f"       Local SHA-256: {local_sha}")
            print(f"       Record it in data/manifest/{m_path.name} (replace \"sha256\": null).")


if __name__ == "__main__":
    main()
