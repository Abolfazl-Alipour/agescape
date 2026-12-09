# Run log: Gene Ontology (GO) files, 2026-12-09

Date: 2026-12-09. Repo head: d9c22fb, branch master.
Task: close the GO files gap for the Agescape paper 1 repo pathway step.
No number in the paper was changed. No tex, PDF, docx, or zip was touched.
REPRODUCE.md was not edited.

## 1. Correction to the task premise: which script takes the GO files

The four GO files do NOT feed `scripts/run_mature_matched_p1m_pathways.py`.
That script takes only `--permutations` (default 2000) and
`--refresh-human-cache` (see its `main()`, lines 847 to 851). It builds its
GO mapping in R from `org.Mm.eg.db` and `GO.db`, both version 3.18.0, with
the versions recorded in `reports/followup-mature-matched-p1m-pathways.md`
lines 95 to 141 (GO source date 2023-07-27, Entrez Gene 2023-Sep-11).
No GO file path, version, or checksum is recorded by that script, and no
committed pathway output names a GO file.

The four GO files feed `scripts/run_mature_interneuron_go.py` only. Its
four arguments are all required (lines 131 to 134): `--obo`,
`--gene2go-human`, `--symbol-map`, `--alias-map`. Its usage block
(lines 64 to 71) points at `/tmp/go_data/` on Beast.

Consequence: `REPRODUCE.md` line 291 and lines 442 to 444 are wrong where
they say the GO files belong to the Level 3 pathway step and that the
pathway script takes them as arguments. The parent will add pointers;
the correction itself is recorded here so the pointer lands on the right
script. The 0 agree, 0 disagree, 1,423 unclear of 1,423 rows verdict in
the paper comes from the p1m pathways script, not from these files.
Verified from `results/followup-mature-matched-p1m-pathways-summary.csv`,
row `all`: n_testable_rows 1423, n_agree 0, n_disagree 0, n_unclear 1423.

## 2. The four files: roles, names, versions, sizes, checksums

Originals found on Beast (Tailscale VM 100, 100.114.14.24, user reza) at
`/tmp/go_data/`, dated Nov 24 2026. They do NOT exist on the Muse VM:
`/tmp/go_data/` is absent there. They do not exist under `/home/reza/` on
Beast either. All checksums below are sha256, taken on Beast 2026-12-09
unless noted.

1. `go-basic.obo`
   Role: the GO ontology DAG. `run_mature_interneuron_go.py` parses it
   with GOATOOLS GODag (line 183), reads the `data-version` line
   (lines 184 to 189), and propagates human gene2go annotations to
   Biological Process ancestors through it.
   Version: `data-version: releases/2026-07-26`, format-version 1.2.
   GOATOOLS reported 41,378 terms in the run log; a plain count of
   `[Term]` stanzas in the file is 48,340 (includes obsolete terms).
   Size: 32,227,785 bytes.
   md5: 26de643e50af9a1588f9a31062348cc4.
   sha256: b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc.

2. `gene2go_human.tsv`
   Role: human GO annotations. The script reads it with GOATOOLS
   `read_ncbi_gene2go`, taxids 9606 (line 190). Direct annotations only;
   NOT-qualified rows are excluded by the GOATOOLS reader.
   Version: NCBI gene2go downloaded 2026-11-24, file dated Nov 24 2026
   (per `reports/followup-mature-interneuron-go.md` section 8, item 4).
   446,672 annotations, 20,362 genes, 17,987 GO terms; 18,130 human
   genes carry at least one BP annotation; 13,551 BP terms appear.
   Size: 36,260,538 bytes, 446,673 lines (446,672 rows plus header).
   md5: ac216c6b89fec45972e79af39602fbc3.
   sha256: 28ce910ca8d0348e2019069ec4983ba1946652e62ca2e4d9aad0e7ee20d46157.
   This file is NOT a direct download. It is the header line plus every
   row with tax_id 9606 from `gene2go.gz`, in file order. Verified
   2026-12-09 on Beast: filtering the Nov 24 2026 `gene2go.gz` this
   way reproduces `gene2go_human.tsv` byte for byte (`cmp` identical,
   diff exit 0).

3. `symbol_map_symbol2entrez.tsv`
   Role: official human gene SYMBOL to Entrez ID map. The script tries
   it first for every gene symbol (`load_symbol_maps`, lines 84 to 97).
   Version: org.Hs.eg.db 3.18.0 (Entrez Gene 2023-Sep-11, GO 2023-07-27).
   Size: 4,048,809 bytes, 191,180 lines (191,179 rows plus header).
   md5: 3f4657d22d59ced90648379690ae95e4.
   sha256: 91be898f427a17affe466aab14ac8036d825454e3ebcc37fa0be98bf7c49c871.

4. `symbol_map_alias2entrez.tsv`
   Role: human gene ALIAS to Entrez ID map. The script tries it as a
   fallback for symbols with no official SYMBOL entry.
   Version: org.Hs.eg.db 3.18.0, same as item 3.
   Size: 5,018,199 bytes, 264,811 lines (264,810 rows plus header).
   md5: a5e574df357001f64cc2a04a16dae7e6.
   sha256: 34c955833b3d4c58befeeedf3c520ec80dc8612ecae6f0f1241ef250178f729a.

Two more files sit in Beast `/tmp/go_data/` and are inputs to the above,
not arguments to the script:

5. `gene2go.gz` (the unfiltered NCBI download behind item 2).
   Size: 1,395,429,231 bytes.
   md5: adec3633247088f06861cc4497f95ce8.
   sha256: 5fa77fd39f2d4f572f45fe3f4e8461a50a530ad4f7cb5ec9d632ab529ab5e9c2.

6. `dump_symbol_map.R` (the R program that built items 3 and 4).
   Size: 1,509 bytes.
   md5: 093fc620cf5c8f60f02116dc01ad83a3.
   sha256: 4aa51595ba3d594814e96d07bbee2bc8a7c20816a11c09a872d6937f1ffd6015.
   It calls `AnnotationDbi::select` on org.Hs.eg.db for keytypes SYMBOL
   and ALIAS and writes the two TSVs. Its text is embedded verbatim in
   `scripts/fetch_go_files.py`.

Run metadata for the Nov 24 2026 run: `results/followup-mature-interneuron-go.meta.json`
(`go_obo_release` releases/2026-07-26, `go_obo_file` /tmp/go_data/go-basic.obo,
`gene2go_file` /tmp/go_data/gene2go_human.tsv). Run log: `/tmp/go_run3.log`
on Beast (third run; the first two runs failed on GOATOOLS namespace and
`get_all_parents()` handling, per the interneuron GO report section 8,
item 7). The committed output is `results/followup-mature-interneuron-go.csv`
(12,414 rows) with the null result: no GO Biological Process term reaches
q below 0.05 in any of the 14 lists.

## 3. Download URLs (canonical sources)

1. `go-basic.obo`, pinned release:
   https://release.geneontology.org/2026-08-05/ontology/go-basic.obo
   The release directory date (2026-08-05) is NOT the ontology date
   inside the file (2026-07-26). The URL built from the data-version
   date, https://release.geneontology.org/2026-07-26/ontology/go-basic.obo,
   does NOT exist (verified 2026-12-09: S3 NoSuchKey). Pin the directory
   date. Current (unpinned) mirror, same bytes on 2026-12-09:
   https://current.geneontology.org/ontology/go-basic.obo
   (current release date 2026-08-05 per
   https://current.geneontology.org/metadata/date.txt).
   The OBO file is therefore exactly reproducible from the pinned URL.

2. `gene2go.gz`:
   https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz
   NCBI serves latest only. No public URL pins the Nov 24 2026 file.
   The current file (Last-Modified Dec 8 2026 07:19:32 GMT,
   1,408,052,973 bytes) differs from the Nov 24 original, so a fresh
   download will NOT match the original full-file checksum. The human
   extract does match (see section 5).

3. and 4. Symbol maps: no download URL exists. They are build artifacts
   of Bioconductor package org.Hs.eg.db 3.18.0, built by
   `dump_symbol_map.R` (item 6 above). Rebuilding on Beast with R 4.3.3
   and org.Hs.eg.db 3.18.0 reproduces both files byte for byte (see
   section 5).

## 4. Fetch script

Path: `scripts/fetch_go_files.py`

Run it:

1. `python3 scripts/fetch_go_files.py --out-dir <dir> --skip-symbol-maps`
2. `python3 scripts/fetch_go_files.py --out-dir <dir>`
   (builds the symbol maps too; needs Rscript with org.Hs.eg.db 3.18.0.
   Beast has R 4.3.3 with it. The Muse VM has no Rscript, so the
   `--skip-symbol-maps` form is the one verified there.)

What it does:

1. Downloads `go-basic.obo` from the pinned 2026-08-05 release URL.
   Hard gate: the download must match sha256
   b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc and
   data-version releases/2026-07-26, or the script exits 1. It also
   checks the file contains GO:0045321 leukocyte activation as a
   Biological Process term.
2. Downloads `gene2go.gz` from NCBI with curl, resuming partial files,
   up to 3 attempts, verifying Content-Length and `gzip -t` before use.
   This retry logic was added after verification found NCBI cutting the
   1.4 GB transfer short twice (curl error 18, about 5.5 MB short each
   time) and urllib silently accepting a truncated file. It then extracts
   the header plus tax_id 9606 rows, in file order, to
   `gene2go_human.tsv`, and reports both checksums against the Nov 24
   2026 originals.
3. Unless `--skip-symbol-maps` is given, writes out the embedded
   `dump_symbol_map.R` and runs it with Rscript to build the two symbol
   maps, then reports their checksums against the Nov 24 2026 originals.

Output layout matches the original `/tmp/go_data/` file names, so the
interneuron script can be pointed at the fetched directory with no other
change. Nothing is written into the repo data dir or `/tmp/go_data/`.

## 5. Verification (run 2026-12-09)

Fetch script run, from the repo root:

`python3 scripts/fetch_go_files.py --out-dir ~/workspace/go-fetch-verify --skip-symbol-maps`

Exit code 0. Outputs in `~/workspace/go-fetch-verify` (kept).

1. `go-basic.obo`: 32,227,785 bytes, data-version releases/2026-07-26,
   48,340 `[Term]` stanzas. sha256
   b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc.
   MATCHES the Nov 24 2026 original exactly. GO:0045321 leukocyte
   activation present as a Biological Process term.
2. `gene2go.gz`: 1,408,052,973 bytes, sha256
   d8d4127a419eca03d50f94c42471736444cfc881aed019283cdbcde8ad9e95b5.
   DIFFERS from the Nov 24 2026 original
   (5fa77fd39f2d4f572f45fe3f4e8461a50a530ad4f7cb5ec9d632ab529ab5e9c2),
   as expected for a latest-only NCBI file. First attempt was cut short
   by the server (curl 18, 5,541,375 bytes remaining); the script's
   resume on attempt 2 completed it, and `gzip -t` passed.
3. `gene2go_human.tsv`: 36,260,538 bytes, 446,672 human rows, sha256
   28ce910ca8d0348e2019069ec4983ba1946652e62ca2e4d9aad0e7ee20d46157.
   MATCHES the Nov 24 2026 original exactly. Human NCBI annotations did
   not change between Nov 24 and Dec 8 2026; only non-human rows changed
   (the full gz grew by about 12.6 MB).
4. Symbol maps: skipped on the Muse VM (no Rscript). Verified separately
   on Beast: `Rscript dump_symbol_map.R /tmp/symbol_map_check/symbol_map`
   with R 4.3.3 and org.Hs.eg.db 3.18.0 reproduced both files byte for
   byte (`cmp` identical, sha256s match items 3 and 4 above). The check
   directory was deleted after the comparison.

Cross-checks against the committed outputs, using the fetched files:

1. All 3,954 distinct GO ids in
   `results/followup-mature-interneuron-go.csv` are present in the
   fetched OBO, all with namespace biological_process, all with matching
   term names. Zero missing, zero wrong-namespace, zero name mismatches.
2. GO:0045321 leukocyte activation: present in the fetched OBO as a
   Biological Process term; 11 human rows in the fetched
   `gene2go_human.tsv`; 3 rows in the committed interneuron GO CSV; 28
   rows in `results/followup-mature-matched-p1m-pathways.csv`, all named
   leukocyte activation (that file's terms come from R GO.db 3.18.0, not
   from these files, so this checks the term, not the pipeline).
3. TRMT11 (Entrez 60487) direct GO:0001510 RNA methylation annotation,
   the spot check in the interneuron GO report section 9, item 3, is
   present in the fetched `gene2go_human.tsv` (1 row).

The earlier manual scratch download in `~/workspace/go-fetch-scratch`
was deleted after verification; `~/workspace/go-fetch-verify` holds the
fetch script output.

## 6. What is still unknown

1. The exact Nov 24 2026 `gene2go.gz` cannot be re-fetched from any
   public URL, because NCBI serves latest only. Only the Beast copy at
   `/tmp/go_data/gene2go.gz` (sha256 in section 2, item 5) preserves it.
   This matters only for the full multi-species file; the human extract
   used by the script reproduces exactly from the current download
   (verified Dec 9 2026), so a rerun of the interneuron script from
   fetched files reproduces the committed result.
2. No download timestamp is recorded for the Nov 24 2026 OBO or gene2go
   beyond the dates in `reports/followup-mature-interneuron-go.md`
   (downloaded 2026-11-24; gene2go file dated Nov 24 2026). The OBO
   release directory date (2026-08-05) and the gene2go Last-Modified
   date are the pinning facts instead.
3. Whether a future NCBI gene2go update changes human rows: unknown.
   The fetch script reports the human-extract checksum against the Nov 24
   2026 original on every run, so a future change is detected, not
   silent.
4. The p1m pathways script records no GO file provenance at all, because
   it uses R packages, not files. Its GO provenance is the package
   metadata in `reports/followup-mature-matched-p1m-pathways.md` lines 95
   to 141. Reproducing its GO mapping needs R 4.3.3 with org.Mm.eg.db
   3.18.0 and GO.db 3.18.0, not the files fetched here.
