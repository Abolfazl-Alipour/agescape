#!/usr/bin/env python3
"""
fetch_sea_ad.py — Downloads the 15 SEA-AD MTG snRNA donor h5ad files listed in
data/manifest/sea-ad-mtg-2024-02-13.json (release 2024-02-13, sources with
kind "donor_h5ad").

Downloads to <data-dir>/<donor>_SEAAD_MTG_RNAseq_final-nuclei.2024-02-13.h5ad
(default data/raw/sea-ad/) using curl -C - (resume), verifies each file by
per-donor SHA-256 (and exact byte size) from the manifest, and renames into
place. Use --only <donor> (e.g. H19.33.004) to download a single donor file.

Total download is 6,498,324,658 bytes (~6.5 GB); the total is printed up front.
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
    parser = argparse.ArgumentParser(description="Fetch SEA-AD MTG 2024-02-13 donor h5ad files.")
    parser.add_argument("--only", type=str, default=None,
                        help="Download only this donor (e.g. H19.33.004)")
    parser.add_argument("--data-dir", type=str, default=None,
                        help="Download directory (default: data/raw/sea-ad)")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    manifest_path = repo_root / "data" / "manifest" / "sea-ad-mtg-2024-02-13.json"
    with open(manifest_path, "r") as f:
        manifest = json.load(f)

    data_dir = Path(args.data_dir) if args.data_dir else repo_root / "data" / "raw" / "sea-ad"
    partial_dir = data_dir / ".partial"
    data_dir.mkdir(parents=True, exist_ok=True)
    partial_dir.mkdir(parents=True, exist_ok=True)

    donors = [s for s in manifest["sources"] if s.get("kind") == "donor_h5ad"]
    if args.only:
        donors = [s for s in donors
                  if s["donor"] == args.only or s["url"].rsplit("/", 1)[-1] == args.only]
        if not donors:
            print(f"[ERROR] No SEA-AD donor matches --only {args.only!r}.")
            print(f"        Donors: {', '.join(s['donor'] for s in manifest['sources'] if s.get('kind') == 'donor_h5ad')}")
            sys.exit(1)

    total_bytes = sum(s["size_bytes"] for s in donors)
    print(f"[INFO] SEA-AD MTG {manifest['release']}: {len(donors)} donor file(s), "
          f"total {total_bytes} bytes ({total_bytes / 1e9:.2f} GB).")
    print(f"[INFO] Destination: {data_dir}")

    for entry in donors:
        donor = entry["donor"]
        url = entry["url"]
        filename = url.rsplit("/", 1)[-1]
        expected_size = entry["size_bytes"]
        expected_sha = entry["sha256"]
        target_path = data_dir / filename

        if target_path.exists():
            actual_size = target_path.stat().st_size
            if actual_size == expected_size:
                actual_sha = compute_sha256(target_path)
                if actual_sha.lower() == expected_sha.lower():
                    print(f"[OK] {donor} {filename} exists and SHA-256 verified.")
                    continue
                print(f"[WARN] {donor} {filename} exists but SHA-256 mismatch. Re-downloading...")
            else:
                print(f"[WARN] {donor} {filename} exists but size mismatch "
                      f"(expected {expected_size}, got {actual_size}). Re-downloading...")

        partial_path = partial_dir / filename
        partial_path.parent.mkdir(parents=True, exist_ok=True)
        print(f"[FETCH] Downloading {donor} {filename} from {url}...")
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

        downloaded_sha = compute_sha256(partial_path)
        if downloaded_sha.lower() != expected_sha.lower():
            print(f"[ERROR] Checksum mismatch for downloaded file {filename}:")
            print(f"  Expected: {expected_sha}")
            print(f"  Got:      {downloaded_sha}")
            partial_path.unlink(missing_ok=True)
            sys.exit(1)

        partial_path.rename(target_path)
        print(f"[DONE] Successfully downloaded and verified {donor} {filename}")


if __name__ == "__main__":
    main()
