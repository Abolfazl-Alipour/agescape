#!/usr/bin/env python3
"""
Fetch prespecified mTOR and cell-growth gene sets for hyperfunction v2,
Arm C (human, fly, worm), and validate the retrieval method against the
v1 mouse sets.

Sources, all standard and recorded with retrieval date:
- KEGG mTOR signaling pathway: mmu04150 (mouse, validation only),
  hsa04150 (human), dme04150 (fly), cel04150 (worm), via the KEGG API
  (rest.kegg.jp/get/<id>), GENE section, gene symbol taken from the
  entry. KEGG IDs are recorded alongside symbols.
- Gene Ontology cell growth GO:0016049, descendants included, via the
  QuickGO annotation search (geneProductType=protein; the default
  search already includes annotations to descendant terms, so no
  goUsage parameter is passed), per taxon: 10090 mouse
  (validation only), 9606 human, 7227 fly, 6239 worm. QuickGO
  geneProductId values are recorded alongside symbols.

Validation: the mouse KEGG set must match the v1 set
(results/followup-hyperfunction-gene-sets.csv, 158 genes) and the mouse
GO set is compared with the v1 set (135 genes). NOTE (2026-11-29):
the QuickGO descendants-plus-protein GO:0016049 mouse set has 545
genes, of which 133 are in the v1 set; the v1 GO set (135 genes) could
not be reproduced from QuickGO under any tested scope (exact term: 0
genes; non-IEA evidence: 538; experimental evidence only: 209). The
v1 report does not record its GO retrieval method beyond "standard
sources". DECISION: v2 reuses the v1 mouse GO set (135 genes) for all
mouse tests, as ordered, and uses the QuickGO descendants-plus-protein
sets for human, fly, and worm. The mouse GO set and the other-species
GO sets therefore come from different retrieval methods, and their
sizes are not directly comparable; each enrichment test is valid within
its own species because it is tested against that species' own
universe. The discrepancy is recorded in the validation file.

GO symbol cleaning: QuickGO returns a UniProt accession as the symbol
for some unreviewed gene products. Human GO symbols are therefore kept
only when they appear in the GENCODE v26 gene-symbol list, and worm GO
symbols only when they appear in the Ensembl WBcel235 gene-symbol list.
KEGG symbols are curated and are kept as returned.

Also attempts two reference downloads used by the Arm C clean-gene
filters (failures are recorded, not fatal):
- GENCODE v26 basic annotation GTF (human gene biotypes, for GTEx
  Ensembl IDs) to data/reference/human-gencode-v26-gene-biotypes.csv.
- Ensembl WBcel235 release-110 C. elegans GTF (worm gene biotypes) to
  data/reference/worm-ensembl-wbcel235-gene-biotypes.csv.

Model used for this implementation and report: Muse Spark.
"""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")
os.environ.setdefault("PYTHONHASHSEED", "42")

import gzip
import json
import re
import sys
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from src.set_seeds import set_seeds

RESULTS = REPO / "results"
RESULTS.mkdir(exist_ok=True)
REF_DIR = REPO / "data" / "reference"
REF_DIR.mkdir(exist_ok=True)
MODEL = "Muse Spark"
RETRIEVED_DATE = "2026-11-29"

set_seeds(42)


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def load_url(url, timeout=120):
    req = urllib.request.Request(url, headers={"User-Agent": "agescape-hyperfunction-v2"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def load_kegg_pathway(pathway_id):
    """Return a list of (kegg_id, symbol) from the GENE section."""
    text = load_url(f"https://rest.kegg.jp/get/{pathway_id}")
    rows = []
    in_genes = False
    for line in text.splitlines():
        if line.startswith("GENE"):
            in_genes = True
            body = line[12:]
        elif in_genes and line.startswith("            ") and line.strip():
            body = line[12:]
        elif in_genes:
            break
        else:
            continue
        match = re.match(r"(\S+)\s+(\S+?)[;\s]", body.strip())
        if not match:
            continue
        kegg_id, symbol = match.group(1), match.group(2)
        rows.append((kegg_id, symbol))
    seen = set()
    out = []
    for kegg_id, symbol in rows:
        if symbol not in seen:
            seen.add(symbol)
            out.append((kegg_id, symbol))
    return out


def load_quickgo_go(term, taxon_id):
    """Return a list of (gene_product_id, symbol) for a GO term.

    QuickGO caps the page size at 100, so results are paged at 100.
    """
    base = "https://www.ebi.ac.uk/QuickGO/services/annotation/search"
    rows = []
    page = 1
    while True:
        url = (
            f"{base}?goId={term}&taxonId={taxon_id}"
            f"&geneProductType=protein"
            f"&limit=100&page={page}"
        )
        payload = json.loads(load_url(url))
        batch = payload.get("results", [])
        if not batch:
            break
        for item in batch:
            if (item.get("qualifier") or "") == "NOT":
                continue
            rows.append((str(item.get("geneProductId", "")), str(item.get("symbol", ""))))
        if len(batch) < 100:
            break
        page += 1
        if page > 200:
            raise RuntimeError("QuickGO pagination exceeded 200 pages")
    seen = set()
    out = []
    for gene_id, symbol in rows:
        if not symbol:
            continue
        if symbol not in seen:
            seen.add(symbol)
            out.append((gene_id, symbol))
    return out


def load_maybe_download(url, target, timeout=600):
    """Download a file with curl; return True on success."""
    import subprocess

    try:
        proc = subprocess.run(
            ["curl", "-f", "-L", "--max-time", str(timeout), "-o", str(target), url],
            capture_output=True, text=True, timeout=timeout + 30,
        )
        return proc.returncode == 0 and target.exists() and target.stat().st_size > 0
    except Exception as exc:
        print(f"Download failed for {url}: {exc!r}", flush=True)
        return False


def load_gencode_biotypes():
    out_path = REF_DIR / "human-gencode-v26-gene-biotypes.csv"
    if out_path.exists():
        print("GENCODE v26 biotypes already present, skipping download", flush=True)
        return True
    url = (
        "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
        "release_26/gencode.v26.basic.annotation.gtf.gz"
    )
    target = REF_DIR / "gencode.v26.basic.annotation.gtf.gz"
    print(f"Downloading GENCODE v26 GTF from {url} ...", flush=True)
    if not load_maybe_download(url, target):
        print("GENCODE v26 download FAILED", flush=True)
        return False
    rows = {}
    with gzip.open(target, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attrs = dict(re.findall(r'(\S+) "([^"]*)";', fields[8]))
            ensembl = attrs.get("gene_id", "").split(".")[0]
            symbol = attrs.get("gene_name", "")
            biotype = attrs.get("gene_type", "")
            if ensembl and ensembl not in rows:
                rows[ensembl] = (symbol, biotype)
    frame = pd.DataFrame(
        [(k, v[0], v[1]) for k, v in sorted(rows.items())],
        columns=["ensembl_id", "gene_symbol", "gene_biotype"],
    )
    frame.to_csv(REF_DIR / "human-gencode-v26-gene-biotypes.csv", index=False)
    print(f"GENCODE v26 biotypes written: {len(frame)} genes", flush=True)
    return True


def load_wormbase_biotypes():
    out_path = REF_DIR / "worm-ensembl-wbcel235-gene-biotypes.csv"
    if out_path.exists():
        print("Ensembl WBcel235 biotypes already present, skipping download", flush=True)
        return True
    url = (
        "https://ftp.ensembl.org/pub/release-110/gtf/caenorhabditis_elegans/"
        "Caenorhabditis_elegans.WBcel235.110.gtf.gz"
    )
    target = REF_DIR / "Caenorhabditis_elegans.WBcel235.110.gtf.gz"
    print(f"Downloading Ensembl WBcel235 GTF from {url} ...", flush=True)
    if not load_maybe_download(url, target):
        print("Ensembl WBcel235 download FAILED", flush=True)
        return False
    rows = {}
    n_dup_symbols = 0
    with gzip.open(target, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attrs = dict(re.findall(r'(\S+) "([^"]*)";', fields[8]))
            gene_id = attrs.get("gene_id", "")
            symbol = attrs.get("gene_name", "")
            biotype = attrs.get("gene_biotype", "")
            if gene_id and gene_id not in rows:
                rows[gene_id] = (symbol, biotype)
    frame = pd.DataFrame(
        [(k, v[0], v[1]) for k, v in sorted(rows.items())],
        columns=["gene_id", "gene_symbol", "gene_biotype"],
    )
    frame.to_csv(REF_DIR / "worm-ensembl-wbcel235-gene-biotypes.csv", index=False)
    print(f"Ensembl WBcel235 biotypes written: {len(frame)} genes", flush=True)
    return True


def main():
    start_time = utc_now()
    print(f"Hyperfunction v2 gene-set fetch started {start_time}", flush=True)
    rows = []
    validation = []

    # Biotype references first: the GO symbol cleaning below needs them.
    gencode_ok = load_gencode_biotypes()
    wormbase_ok = load_wormbase_biotypes()

    v1_sets = pd.read_csv(RESULTS / "followup-hyperfunction-gene-sets.csv")
    v1_kegg = set(v1_sets.loc[v1_sets["set"] == "KEGG_mTOR_signaling", "mouse_gene_symbol"].astype(str))
    v1_go = set(v1_sets.loc[v1_sets["set"] == "GO_cell_growth", "mouse_gene_symbol"].astype(str))
    print(f"v1 mouse sets: KEGG {len(v1_kegg)}, GO {len(v1_go)}", flush=True)

    kegg_species = [
        ("mmu04150", "mouse", "10090"),
        ("hsa04150", "human", "9606"),
        ("dme04150", "fly", "7227"),
        ("cel04150", "worm", "6239"),
    ]
    for pathway_id, species, taxon in kegg_species:
        try:
            genes = load_kegg_pathway(pathway_id)
        except Exception as exc:
            print(f"KEGG {pathway_id} FAILED: {exc!r}", flush=True)
            validation.append(
                {"set": "KEGG_mTOR_signaling", "species": species,
                 "n_genes": 0, "error": repr(exc)}
            )
            continue
        symbols = [symbol for _, symbol in genes]
        print(f"KEGG {pathway_id} ({species}): {len(symbols)} genes", flush=True)
        for kegg_id, symbol in genes:
            rows.append(
                {
                    "set": "KEGG_mTOR_signaling",
                    "source": "KEGG pathway",
                    "source_accession": pathway_id,
                    "retrieved_date": RETRIEVED_DATE,
                    "species": species,
                    "taxon_id": taxon,
                    "gene_symbol": symbol,
                    "gene_id": kegg_id,
                }
            )
        if species == "mouse":
            fetched = set(symbols)
            validation.append(
                {
                    "set": "KEGG_mTOR_signaling", "species": species,
                    "n_genes": len(fetched),
                    "n_v1": len(v1_kegg),
                    "n_overlap_with_v1": len(fetched & v1_kegg),
                    "n_only_fetched": len(fetched - v1_kegg),
                    "n_only_v1": len(v1_kegg - fetched),
                    "only_fetched": ";".join(sorted(fetched - v1_kegg)),
                    "only_v1": ";".join(sorted(v1_kegg - fetched)),
                }
            )

    go_species = [
        ("10090", "mouse"),
        ("9606", "human"),
        ("7227", "fly"),
        ("6239", "worm"),
    ]
    for taxon, species in go_species:
        try:
            genes = load_quickgo_go("GO:0016049", taxon)
        except Exception as exc:
            print(f"QuickGO GO:0016049 taxon {taxon} FAILED: {exc!r}", flush=True)
            validation.append(
                {"set": "GO_cell_growth", "species": species,
                 "n_genes": 0, "error": repr(exc)}
            )
            continue
        symbols = [symbol for _, symbol in genes]
        print(f"GO:0016049 taxon {taxon} ({species}): {len(symbols)} genes", flush=True)
        for gene_id, symbol in genes:
            rows.append(
                {
                    "set": "GO_cell_growth",
                    "source": "Gene Ontology",
                    "source_accession": "GO:0016049",
                    "retrieved_date": RETRIEVED_DATE,
                    "species": species,
                    "taxon_id": taxon,
                    "gene_symbol": symbol,
                    "gene_id": gene_id,
                }
            )
        if species == "mouse":
            fetched = set(symbols)
            validation.append(
                {
                    "set": "GO_cell_growth", "species": species,
                    "n_genes": len(fetched),
                    "n_v1": len(v1_go),
                    "n_overlap_with_v1": len(fetched & v1_go),
                    "n_only_fetched": len(fetched - v1_go),
                    "n_only_v1": len(v1_go - fetched),
                    "only_fetched": ";".join(sorted(fetched - v1_go)),
                    "only_v1": ";".join(sorted(v1_go - fetched)),
                    "note": (
                        "QuickGO descendants-plus-protein gives 545 mouse "
                        "genes; v1 has 135 and could not be reproduced "
                        "under any tested scope. DECISION: v2 mouse tests "
                        "reuse the v1 135-gene set; other species use the "
                        "QuickGO sets. See module docstring."
                    ),
                }
            )

    frame = pd.DataFrame(rows)
    # GO symbol cleaning (see module docstring): keep human GO symbols
    # only when they are GENCODE v26 symbols, and worm GO symbols only
    # when they are Ensembl WBcel235 symbols. KEGG symbols are kept as
    # returned. Mouse GO rows are validation-only (v2 mouse tests reuse
    # the v1 set) and are kept as returned.
    n_before = len(frame)
    human_symbols = set()
    gencode_path = REF_DIR / "human-gencode-v26-gene-biotypes.csv"
    if gencode_path.exists():
        human_symbols = set(
            pd.read_csv(gencode_path, usecols=["gene_symbol"])["gene_symbol"].astype(str)
        )
    worm_symbols = set()
    worm_path = REF_DIR / "worm-ensembl-wbcel235-gene-biotypes.csv"
    if worm_path.exists():
        worm_symbols = set(
            pd.read_csv(worm_path, usecols=["gene_symbol"])["gene_symbol"].astype(str)
        )
    n_dropped = {"human": 0, "worm": 0}
    keep = []
    for row in frame.itertuples(index=False):
        drop = False
        if row.set == "GO_cell_growth" and row.species == "human" and human_symbols:
            if row.gene_symbol not in human_symbols:
                drop = True
                n_dropped["human"] += 1
        if row.set == "GO_cell_growth" and row.species == "worm" and worm_symbols:
            if row.gene_symbol not in worm_symbols:
                drop = True
                n_dropped["worm"] += 1
        keep.append(not drop)
    frame = frame[keep].reset_index(drop=True)
    print(
        f"GO symbol cleaning dropped {n_dropped['human']} human and "
        f"{n_dropped['worm']} worm symbols; {len(frame)} rows kept "
        f"(was {n_before})",
        flush=True,
    )
    frame.to_csv(RESULTS / "followup-hyperfunction-v2-gene-sets.csv", index=False)
    pd.DataFrame(validation).to_csv(
        RESULTS / "followup-hyperfunction-v2-gene-sets-validation.csv", index=False
    )
    print("Gene-set validation vs v1 mouse sets:", flush=True)
    print(pd.DataFrame(validation).to_string(index=False), flush=True)

    summary = {
        "model": MODEL,
        "fetch_start_utc": start_time,
        "fetch_end_utc": utc_now(),
        "retrieved_date": RETRIEVED_DATE,
        "n_gene_set_rows": len(frame),
        "gencode_v26_download_ok": bool(gencode_ok),
        "worm_ensembl_wbcel235_download_ok": bool(wormbase_ok),
    }
    for (set_name, species), group in frame.groupby(["set", "species"], sort=True):
        summary[f"n_{set_name}_{species}"] = len(group)
    pd.DataFrame([summary]).to_csv(
        RESULTS / "followup-hyperfunction-v2-gene-sets-summary.csv", index=False
    )
    print(f"Gene-set fetch finished {summary['fetch_end_utc']}", flush=True)
    print(pd.Series(summary).to_string(), flush=True)


if __name__ == "__main__":
    main()
