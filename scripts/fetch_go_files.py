#!/usr/bin/env python3
"""Fetch the Gene Ontology (GO) files used by scripts/run_mature_interneuron_go.py.

Provenance (all verified 2026-12-09 against the originals on Beast,
/tmp/go_data/, and the committed run metadata
results/followup-mature-interneuron-go.meta.json):

1. go-basic.obo
   Role: the GO ontology DAG. The script parses it with GOATOOLS GODag,
   reads the data-version line, and propagates human gene2go annotations
   to Biological Process ancestors through it.
   Pinned source: Gene Ontology release directory 2026-08-05. The file
   inside that release carries data-version releases/2026-07-26. Note
   the two dates differ: 2026-08-05 is the release directory date and
   2026-07-26 is the ontology date inside the file. The URL built from
   the data-version date (release.geneontology.org/2026-07-26/...) does
   NOT exist (verified: it returns NoSuchKey). Pin the directory date.
   URL: https://release.geneontology.org/2026-08-05/ontology/go-basic.obo
   Fallback (same bytes on 2026-12-09, but serves latest, not pinned):
   https://current.geneontology.org/ontology/go-basic.obo
   Expected sha256 (Nov 24 2026 original): b08d45b268b8c24ccb2513dbbbc7d4df
   9f6521c099b413f79eb31e06e0fa3bcc. This script fails if the downloaded
   file does not match, because the pinned release must reproduce
   byte for byte.

2. gene2go_human.tsv
   Role: human GO annotations. The script reads it with GOATOOLS
   read_ncbi_gene2go, taxids 9606, and keeps direct annotations only.
   Source: NCBI gene2go, https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz
   (all species). The human file is NOT a direct download: it is the
   header line plus every row with tax_id 9606, in file order. Verified
   2026-12-09 on Beast: filtering the Nov 24 2026 gene2go.gz this way
   reproduces gene2go_human.tsv byte for byte.
   NCBI serves latest only, so no public URL pins the Nov 24 2026 file.
   A download after Nov 24 2026 will NOT match the original full-file
   checksum. Verified 2026-12-09: the current gene2go.gz (Last-Modified
   Dec 8 2026, 1,408,052,973 bytes) differs from the Nov 24 original,
   but its taxid 9606 rows are byte-identical to the original
   gene2go_human.tsv (same sha256, 28ce910c...). Only non-human rows
   changed. This script therefore checks the human extract against the
   original checksum and reports MATCH or MISMATCH for both files.
   The Nov 24 2026 originals survive only on Beast at /tmp/go_data/
   (see reports/run-log-go-files-20261209.md).
   Original gene2go_human.tsv: 36,260,538 bytes, 446,673 lines
   (446,672 annotations plus header), sha256
   28ce910ca8d0348e2019069ec4983ba1946652e62ca2e4d9aad0e7ee20d46157.
   Original gene2go.gz: 1,395,429,231 bytes, sha256
   5fa77fd39f2d4f572f45fe3f4e8461a50a530ad4f7cb5ec9d632ab529ab5e9c2.

3. symbol_map_symbol2entrez.tsv
   Role: official human gene SYMBOL to Entrez ID map. The script tries
   it first for every gene symbol.
   Source: generated locally by dump_symbol_map.R from Bioconductor
   package org.Hs.eg.db 3.18.0 (Entrez Gene 2023-Sep-11, GO 2023-07-27).
   There is no download URL for this TSV; it is a build artifact. The
   R code is embedded below (verbatim from Beast /tmp/go_data/
   dump_symbol_map.R) and written out next to the outputs so the build
   is reproducible. Requires Rscript with org.Hs.eg.db 3.18.0 installed
   (Beast has R 4.3.3 with org.Hs.eg.db 3.18.0).
   Original: 4,048,809 bytes, 191,180 lines, sha256
   91be898f427a17affe466aab14ac8036d825454e3ebcc37fa0be98bf7c49c871.

4. symbol_map_alias2entrez.tsv
   Role: human gene ALIAS to Entrez ID map. The script tries it as a
   fallback for symbols with no official SYMBOL entry.
   Source: same R dump as item 3, same package version.
   Original: 5,018,199 bytes, 264,811 lines, sha256
   34c955833b3d4c58befeeedf3c520ec80dc8612ecae6f0f1241ef250178f729a.

Related correction: REPRODUCE.md lines 291 and 442 to 444 say these GO
files feed the Level 3 pathway step (scripts/run_mature_matched_p1m_
pathways.py). That is wrong. That script takes only --permutations and
--refresh-human-cache (see its main(), lines 874 to 879) and builds its
GO mapping from R org.Mm.eg.db and GO.db, both version 3.18.0, with the
versions recorded in reports/followup-mature-matched-p1m-pathways.md.
The four files fetched here feed scripts/run_mature_interneuron_go.py
only (--obo, --gene2go-human, --symbol-map, --alias-map, all required).
The 0 agree, 0 disagree, 1,423 unclear pathway verdict in the paper
comes from the p1m pathways script, not from these files.

Usage:
  python3 scripts/fetch_go_files.py --out-dir <dir> [--skip-symbol-maps]
  python3 scripts/fetch_go_files.py --out-dir /tmp/go_data_fetched
  python3 scripts/fetch_go_files.py --out-dir ~/workspace/go-fetch-scratch --skip-symbol-maps

The default output layout matches the original /tmp/go_data/ names so
the interneuron script can be pointed at the fetched directory with no
other change. Nothing is written into the repo data dir or /tmp/go_data/.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import subprocess
import sys
from pathlib import Path

OBO_PINNED_URL = "https://release.geneontology.org/2026-08-05/ontology/go-basic.obo"
OBO_CURRENT_URL = "https://current.geneontology.org/ontology/go-basic.obo"
OBO_EXPECTED_SHA256 = "b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc"
OBO_EXPECTED_DATA_VERSION = "releases/2026-07-26"

GENE2GO_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz"
GENE2GO_HUMAN_EXPECTED_SHA256 = "28ce910ca8d0348e2019069ec4983ba1946652e62ca2e4d9aad0e7ee20d46157"
GENE2GO_GZ_ORIGINAL_SHA256 = "5fa77fd39f2d4f572f45fe3f4e8461a50a530ad4f7cb5ec9d632ab529ab5e9c2"

SYMBOL_EXPECTED_SHA256 = "91be898f427a17affe466aab14ac8036d825454e3ebcc37fa0be98bf7c49c871"
ALIAS_EXPECTED_SHA256 = "34c955833b3d4c58befeeedf3c520ec80dc8612ecae6f0f1241ef250178f729a"

# Verbatim from Beast /tmp/go_data/dump_symbol_map.R (Nov 24 2026).
DUMP_SYMBOL_MAP_R = """#!/usr/bin/env Rscript
# Dump human SYMBOL -> ENTREZID and ALIAS -> ENTREZID maps from org.Hs.eg.db.
# Used by scripts/run_mature_interneuron_go.py to map gene symbols to Entrez IDs.
# Usage: Rscript dump_symbol_map.R <out_prefix>
# Writes <out_prefix>_symbol2entrez.tsv and <out_prefix>_alias2entrez.tsv.
suppressMessages(library(org.Hs.eg.db))
suppressMessages(library(AnnotationDbi))

args <- commandArgs(trailingOnly = TRUE)
prefix <- if (length(args) >= 1) args[1] else "/tmp/go_data/symbol_map"

sym_keys <- keys(org.Hs.eg.db, keytype = "SYMBOL")
sym_map <- AnnotationDbi::select(org.Hs.eg.db, keys = sym_keys,
                                 columns = "ENTREZID", keytype = "SYMBOL")
sym_map <- sym_map[!is.na(sym_map$ENTREZID), c("SYMBOL", "ENTREZID")]
sym_map <- sym_map[!duplicated(sym_map), ]
write.table(sym_map, paste0(prefix, "_symbol2entrez.tsv"), sep = "\\t",
            row.names = FALSE, quote = FALSE)

alias_keys <- keys(org.Hs.eg.db, keytype = "ALIAS")
alias_map <- AnnotationDbi::select(org.Hs.eg.db, keys = alias_keys,
                                   columns = "ENTREZID", keytype = "ALIAS")
alias_map <- alias_map[!is.na(alias_map$ENTREZID), c("ALIAS", "ENTREZID")]
alias_map <- alias_map[!duplicated(alias_map), ]
write.table(alias_map, paste0(prefix, "_alias2entrez.tsv"), sep = "\\t",
            row.names = FALSE, quote = FALSE)

cat("symbol rows:", nrow(sym_map), " alias rows:", nrow(alias_map), "\\n")
cat("org.Hs.eg.db:", as.character(packageVersion("org.Hs.eg.db")), "\\n")
"""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(url: str, dest: Path, check_gzip: bool = False) -> None:
    """Download with curl, resuming partial files, up to 3 attempts.

    NCBI cut a 1.4 GB transfer short twice during verification
    (2026-12-09), so a download is only trusted after its size matches
    the server Content-Length and, for .gz files, gzip -t passes.
    """
    for attempt in (1, 2, 3):
        print(f"Downloading {url} -> {dest} (attempt {attempt})", flush=True)
        result = subprocess.run(
            ["curl", "-sSL", "--fail", "-C", "-", "-o", str(dest), url],
            capture_output=True, text=True, check=False,
        )
        if result.returncode != 0:
            print(f"curl failed (exit {result.returncode}): "
                  f"{result.stderr.strip()}", flush=True)
            continue
        expected = content_length(url)
        if expected is not None and dest.stat().st_size != expected:
            print(f"Size mismatch: got {dest.stat().st_size} bytes, "
                  f"server says {expected}. Retrying.", flush=True)
            continue
        if check_gzip and not gzip_ok(dest):
            print("gzip integrity check failed. Retrying.", flush=True)
            continue
        return
    raise RuntimeError(f"Download failed after 3 attempts: {url}")


def content_length(url: str) -> int | None:
    """Server Content-Length from a HEAD request, or None if unknown."""
    result = subprocess.run(
        ["curl", "-sSI", url], capture_output=True, text=True, check=False,
    )
    for line in result.stdout.splitlines():
        if line.lower().startswith("content-length:"):
            try:
                return int(line.split(":", 1)[1].strip())
            except ValueError:
                return None
    return None


def gzip_ok(path: Path) -> bool:
    result = subprocess.run(
        ["gzip", "-t", str(path)], capture_output=True, text=True, check=False,
    )
    if result.returncode != 0:
        print(result.stderr.strip(), flush=True)
    return result.returncode == 0


def obo_data_version(path: Path) -> str | None:
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("data-version:"):
                return line.split(":", 1)[1].strip()
    return None


def obo_term_count(path: Path) -> int:
    count = 0
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.rstrip() == "[Term]":
                count += 1
    return count


def obo_has_bp_term(path: Path, go_id: str, name: str) -> bool:
    in_term = False
    seen_id = False
    seen_name = False
    seen_bp = False
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line == "[Term]":
                in_term, seen_id, seen_name, seen_bp = True, False, False, False
            elif line == "" and in_term:
                if seen_id and seen_name and seen_bp:
                    return True
                in_term = False
            elif in_term:
                if line == f"id: {go_id}":
                    seen_id = True
                elif line == f"name: {name}":
                    seen_name = True
                elif line == "namespace: biological_process":
                    seen_bp = True
    return False


def extract_human_gene2go(gz_path: Path, out_path: Path) -> int:
    """Write header plus tax_id 9606 rows, in file order. Return row count."""
    rows = 0
    try:
        with gzip.open(gz_path, "rt", encoding="utf-8") as src, open(out_path, "w", encoding="utf-8") as dst:
            for line in src:
                if line.startswith("#"):
                    dst.write(line)
                elif line.startswith("9606\t"):
                    dst.write(line)
                    rows += 1
    except Exception:
        out_path.unlink(missing_ok=True)
        raise
    return rows


def build_symbol_maps(out_dir: Path) -> tuple[Path, Path]:
    r_path = out_dir / "dump_symbol_map.R"
    r_path.write_text(DUMP_SYMBOL_MAP_R, encoding="utf-8")
    prefix = str(out_dir / "symbol_map")
    result = subprocess.run(
        ["Rscript", str(r_path), prefix],
        capture_output=True, text=True, check=False,
    )
    print(result.stdout, end="", flush=True)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr, flush=True)
        raise RuntimeError(
            "Rscript dump_symbol_map.R failed (exit "
            f"{result.returncode}). It needs R with Bioconductor "
            "org.Hs.eg.db 3.18.0 installed. Use --skip-symbol-maps to "
            "fetch only the downloadable files."
        )
    return out_dir / "symbol_map_symbol2entrez.tsv", out_dir / "symbol_map_alias2entrez.tsv"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", required=True,
                        help="Directory to write the four GO files into.")
    parser.add_argument("--skip-symbol-maps", action="store_true",
                        help="Skip the R org.Hs.eg.db symbol map build "
                        "(needs Rscript; not present on the Muse VM).")
    parser.add_argument("--obo-url", default=OBO_PINNED_URL,
                        help="Override the pinned OBO URL (default: the "
                        "2026-08-05 release directory).")
    args = parser.parse_args()
    out_dir = Path(args.out_dir).expanduser()
    out_dir.mkdir(parents=True, exist_ok=True)

    failures: list[str] = []

    # 1. OBO, pinned release. Checksum is a hard gate.
    obo_path = out_dir / "go-basic.obo"
    download(args.obo_url, obo_path)
    obo_sha = sha256_file(obo_path)
    obo_version = obo_data_version(obo_path)
    obo_terms = obo_term_count(obo_path)
    print(f"go-basic.obo: {obo_path.stat().st_size} bytes, "
          f"data-version {obo_version}, [Term] stanzas {obo_terms}", flush=True)
    print(f"go-basic.obo sha256: {obo_sha}", flush=True)
    if obo_sha != OBO_EXPECTED_SHA256:
        failures.append(
            f"go-basic.obo sha256 mismatch: got {obo_sha}, expected "
            f"{OBO_EXPECTED_SHA256}. The pinned release did not reproduce."
        )
    else:
        print("go-basic.obo sha256 MATCHES the Nov 24 2026 original.", flush=True)
    if obo_version != OBO_EXPECTED_DATA_VERSION:
        failures.append(
            f"go-basic.obo data-version mismatch: got {obo_version}, "
            f"expected {OBO_EXPECTED_DATA_VERSION}."
        )
    if obo_has_bp_term(obo_path, "GO:0045321", "leukocyte activation"):
        print("go-basic.obo contains GO:0045321 leukocyte activation "
              "(biological_process).", flush=True)
    else:
        failures.append("go-basic.obo is missing GO:0045321 leukocyte activation.")

    # 2. NCBI gene2go (latest only), then the taxid 9606 extract.
    gz_path = out_dir / "gene2go.gz"
    download(GENE2GO_URL, gz_path, check_gzip=True)
    gz_sha = sha256_file(gz_path)
    print(f"gene2go.gz: {gz_path.stat().st_size} bytes, sha256 {gz_sha}", flush=True)
    print("gene2go.gz original (Nov 24 2026) sha256: "
          f"{GENE2GO_GZ_ORIGINAL_SHA256}", flush=True)
    if gz_sha == GENE2GO_GZ_ORIGINAL_SHA256:
        print("gene2go.gz sha256 MATCHES the Nov 24 2026 original.", flush=True)
    else:
        print("gene2go.gz sha256 DIFFERS from the Nov 24 2026 original. "
              "Expected: NCBI serves latest only, so a later download is "
              "a newer gene2go, not the file used in the paper run.", flush=True)
    human_path = out_dir / "gene2go_human.tsv"
    n_human = extract_human_gene2go(gz_path, human_path)
    human_sha = sha256_file(human_path)
    print(f"gene2go_human.tsv: {human_path.stat().st_size} bytes, "
          f"{n_human} human rows, sha256 {human_sha}", flush=True)
    if human_sha == GENE2GO_HUMAN_EXPECTED_SHA256:
        print("gene2go_human.tsv sha256 MATCHES the Nov 24 2026 original.", flush=True)
    else:
        print("gene2go_human.tsv sha256 DIFFERS from the Nov 24 2026 "
              "original. That means human NCBI annotations changed since "
              "Nov 24 2026; the original survives only on Beast at "
              "/tmp/go_data/gene2go_human.tsv.", flush=True)

    # 3 and 4. Symbol maps from org.Hs.eg.db 3.18.0 via R.
    if args.skip_symbol_maps:
        print("Skipped symbol map build (--skip-symbol-maps). "
              "Run dump_symbol_map.R on a machine with R and "
              "org.Hs.eg.db 3.18.0 (Beast has R 4.3.3 with it) to "
              "produce symbol_map_symbol2entrez.tsv and "
              "symbol_map_alias2entrez.tsv.", flush=True)
    else:
        sym_path, alias_path = build_symbol_maps(out_dir)
        for path, expected, label in (
            (sym_path, SYMBOL_EXPECTED_SHA256, "symbol_map_symbol2entrez.tsv"),
            (alias_path, ALIAS_EXPECTED_SHA256, "symbol_map_alias2entrez.tsv"),
        ):
            got = sha256_file(path)
            lines = sum(1 for _ in open(path, encoding="utf-8"))
            print(f"{label}: {path.stat().st_size} bytes, {lines} lines, "
                  f"sha256 {got}", flush=True)
            if got == expected:
                print(f"{label} sha256 MATCHES the Nov 24 2026 original.", flush=True)
            else:
                print(f"{label} sha256 DIFFERS from the Nov 24 2026 "
                      "original (same org.Hs.eg.db version should "
                      "reproduce it; a different package version will "
                      "not).", flush=True)

    print(f"Outputs in {out_dir}", flush=True)
    if failures:
        print("FAILURES:", flush=True)
        for failure in failures:
            print(f"  - {failure}", flush=True)
        return 1
    print("Fetch complete. OBO pinned checksum verified; gene2go and "
          "symbol map checksums reported above.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
