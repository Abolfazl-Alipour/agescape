#!/usr/bin/env python3
"""
verify_data.py — Verifies data files against manifests in data/manifest/*.json.
Exits 0 if all files match SHA-256, non-zero if missing or mismatched.
"""

import hashlib
import json
import os
import sys
from pathlib import Path


def compute_sha256(file_path: Path, chunk_size: int = 65536) -> str:
    hasher = hashlib.sha256()
    with open(file_path, "rb") as f:
        while chunk := f.read(chunk_size):
            hasher.update(chunk)
    return hasher.hexdigest()


def _normalize_records(meta):
    """Normalize the manifest shapes in data/manifest/ into record dicts.

    Shapes seen in the repo:
    - Kind A: a top-level dict with "filename", "sha256", "size_bytes".
    - "files" as a list of dicts with "filename".
    - "files" as a dict keyed by filename (de_man_sources) or by role with
      a "name" field (gtex_v8, E-MTAB-13874); values may be dicts or lists
      of dicts (E-MTAB-13874 cell_type_h5ads).
    - "datasets" as a dict keyed by dataset id (the Census manifest):
      each entry becomes a record for "<dataset_id>.h5ad".
    - "sources" as a list of dicts with a "kind" field (the SEA-AD
      manifest): donor_h5ad entries become records for
      "sea-ad/<basename of local_path>".

    Returns a list of dicts with keys "filename", "sha256" (may be None:
    no upstream SHA-256 is published for Yazar, Gao heart, the Census
    h5ads, and GTEx gene reads), "size_bytes" (may be None), "optional",
    and "downloaded".
    """
    records = []
    files = meta.get("files")
    if isinstance(files, list):
        for item in files:
            if isinstance(item, dict) and "filename" in item:
                records.append(dict(item))
    elif isinstance(files, dict):
        for key, value in files.items():
            if isinstance(value, dict):
                rec = dict(value)
                rec.setdefault("filename", value.get("name") or key)
                if "size_bytes" not in rec and "size_bytes_from_head" in rec:
                    rec["size_bytes"] = rec["size_bytes_from_head"]
                records.append(rec)
            elif isinstance(value, list):
                for item in value:
                    if isinstance(item, dict):
                        rec = dict(item)
                        rec.setdefault("filename", item.get("name") or key)
                        if "size_bytes" not in rec and "size_bytes_from_head" in rec:
                            rec["size_bytes"] = rec["size_bytes_from_head"]
                        records.append(rec)
    datasets = meta.get("datasets")
    if isinstance(datasets, dict):
        for dataset_id, value in datasets.items():
            if isinstance(value, dict):
                rec = dict(value)
                rec.setdefault("filename", f"{dataset_id}.h5ad")
                records.append(rec)
    sources = meta.get("sources")
    if isinstance(sources, list):
        for item in sources:
            if isinstance(item, dict) and item.get("kind") == "donor_h5ad":
                rec = dict(item)
                local_path = item.get("local_path") or item.get("url", "")
                rec.setdefault("filename", "sea-ad/" + Path(local_path).name)
                records.append(rec)
    if not records and "filename" in meta:
        records.append(dict(meta))
    return records


def main():
    repo_root = Path(__file__).resolve().parent.parent
    manifest_dir = repo_root / "data" / "manifest"
    raw_dir = repo_root / "data" / "raw"

    manifest_files = sorted(manifest_dir.glob("*.json"))
    if not manifest_files:
        print(f"Error: No manifests found in {manifest_dir}")
        sys.exit(1)

    print(f"{'Filename':<35} {'Size (MB)':<12} {'Status':<10} {'SHA-256 match'}")
    print("-" * 80)

    all_passed = True
    for m_path in manifest_files:
        with open(m_path, "r") as f:
            meta = json.load(f)

        records = _normalize_records(meta)
        if not records:
            print(f"{m_path.name:<35} {'-':<12} {'SKIP':<10} metadata only")
            continue
        for record in records:
            filename = record["filename"]
            expected_sha = record.get("sha256")
            expected_size = record.get("size_bytes")
            raw_path = raw_dir / filename
            reference_path = repo_root / "data" / "reference" / filename
            target_path = raw_path if raw_path.exists() else reference_path

            if not target_path.exists():
                if record.get("optional") or meta.get("optional"):
                    print(f"{filename:<35} {'-':<12} {'SKIP':<10} optional, not present")
                    continue
                if record.get("downloaded") is False:
                    print(f"{filename:<35} {'-':<12} {'SKIP':<10} not downloaded (see manifest)")
                    continue
                # E-MTAB-13874.json records the scope decision that its
                # expression matrices were never downloaded; its list-valued
                # cell_type_h5ads entries carry no "downloaded" flag of
                # their own, so respect the manifest-level scope here.
                scope = meta.get("scope") or {}
                if scope.get("expression_matrices_downloaded") is False:
                    print(f"{filename:<35} {'-':<12} {'SKIP':<10} not downloaded (see manifest)")
                    continue
                print(f"{filename:<35} {'MISSING':<12} {'FAIL':<10} File not found")
                all_passed = False
                continue

            actual_size = target_path.stat().st_size
            actual_sha = compute_sha256(target_path)
            size_mb = f"{actual_size / (1024 * 1024):.1f}"

            if expected_size is not None and actual_size != expected_size:
                status = "FAIL"
                match_str = f"SIZE MISMATCH (expected {expected_size}, got {actual_size})"
                all_passed = False
            elif expected_sha is None and expected_size is None:
                status = "SKIP"
                match_str = "present, nothing to verify against"
            elif expected_sha is None:
                status = "PASS"
                match_str = (
                    f"OK by size ({actual_size} bytes; no upstream SHA-256; "
                    f"local sha256 {actual_sha[:8]}...)"
                )
            elif actual_sha.lower() == expected_sha.lower():
                status = "PASS"
                match_str = f"OK ({actual_sha[:8]}...)"
            else:
                status = "FAIL"
                match_str = f"MISMATCH (expected {expected_sha[:8]}, got {actual_sha[:8]})"
                all_passed = False

            print(f"{filename:<35} {size_mb:<12} {status:<10} {match_str}")

    print("-" * 80)
    if all_passed:
        print("All raw datasets verified successfully.")
        sys.exit(0)
    else:
        print("Data verification FAILED.")
        sys.exit(1)


if __name__ == "__main__":
    main()
