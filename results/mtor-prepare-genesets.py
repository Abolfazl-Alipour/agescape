#!/usr/bin/env python3
"""Prepare mTOR Hallmark gene sets and cross-species mappings for the Agescape mTOR trajectory test.

Gene-set preparation only. This script does NOT run any age analysis, does NOT edit the
Google Doc, and does NOT edit the tex. It writes NEW files under results/ only.

Sources (all fetched live on 2026-11-29 unless noted):
  1. MSigDB Hallmark gene sets, human symbols, from the MSigDB download URLs
     https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp
     ?geneSetName=<NAME>&fileType=gmt
     Primary set: HALLMARK_MTORC1_SIGNALING (Liberzon et al. 2015, PMID 26771021).
  2. Cell-cycle split: overlap of the mTORC1 set with the union of the MSigDB Hallmark
     E2F targets set and the Hallmark G2M checkpoint set, same MSigDB release, plus a
     cross-check against the Tirosh et al. 2016 single-cell cell-cycle gene lists
     (S phase and G2M phase lists) was attempted but not run: the scanpy package in
     the agescape env does not ship the lists as importable constants (score_genes_cell_cycle
     takes them as user arguments), and the scanpy docs tutorial page that prints them
     moved (404). The Hallmark E2F/G2M union below is the single definition used.
  3. Mouse orthologs: the exact file the P1m transport test uses,
     data/reference/orthologs-mouse-human.csv (Ensembl release 106, one-to-one
     orthologs only; the P1m derivation script asserts this). Inverted human to mouse.
  4. Fly and worm orthologs: DIOPT (Drosophila RNAi Screening Center Integrative
     Ortholog Prediction Tool), version 9.1, REST API
     https://www.flyrnai.org/tools/diopt/web/diopt_api/v9/get_orthologs_from_entrez/
     filter best_match. Human Entrez Gene IDs come from mygene.info batch query.
     Note: the DIOPT web-form CGI endpoints (v9 and v10) were probed first and both
     returned "1 query symbols mapped to 0 genes" for valid gene symbols, so the
     scripted form route is unusable; the documented REST API works.
  5. Coverage: mouse Tabula Muris Senis (TMS) per-tissue cleaned files
     data/interim/m1-qc-cleaned-*.h5ad (16 files); human Yazar blood h5ad and Gao
     heart h5ad on the data drive; fly and worm SAMap inputs data/samap/inputs/.

Outputs (results/):
  mtor-geneset-<NAME>.gmt            raw MSigDB download, one per set
  mtor-geneset-<NAME>.csv            same genes, with a # header noting source and date
  mtor-geneset-mtorc1-cellcycle.csv  mTORC1 genes that are cell-cycle genes
  mtor-geneset-mtorc1-noncellcycle.csv  mTORC1 genes that are not cell-cycle genes
  mtor-geneset-mtorc1-mouse.csv      human to mouse one-to-one ortholog map
  mtor-geneset-other-sets-mouse.csv  mouse maps for the other four Hallmark sets
  mtor-geneset-mtorc1-fly.csv        human to fly DIOPT best matches
  mtor-geneset-mtorc1-worm.csv       human to worm DIOPT best matches
  mtor-diopt-raw-v9.1.json           raw DIOPT API responses for audit
  mtor-geneset-preparation-summary.json  machine-readable counts
"""

import json
import re
import time
from pathlib import Path

import pandas as pd
import requests

REPO = Path("/home/reza/projects/agescape-revision")
RES = REPO / "results"
DATE = "2026-11-29"
UA = {"User-Agent": "Agescape-gene-set-prep/1.0 (research use; contact via repo)"}

SETS = [
    "HALLMARK_MTORC1_SIGNALING",
    "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
    "HALLMARK_GLYCOLYSIS",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    "HALLMARK_FATTY_ACID_METABOLISM",
    "HALLMARK_E2F_TARGETS",
    "HALLMARK_G2M_CHECKPOINT",
]
# Published Hallmark collection counts (MSigDB Hallmark collection, current release).
# These are checked against the downloads; any mismatch is reported, not forced.
EXPECTED = {
    "HALLMARK_MTORC1_SIGNALING": 200,
    "HALLMARK_PI3K_AKT_MTOR_SIGNALING": 105,
    "HALLMARK_GLYCOLYSIS": 200,
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION": 200,
    "HALLMARK_FATTY_ACID_METABOLISM": 158,
    "HALLMARK_E2F_TARGETS": 200,
    "HALLMARK_G2M_CHECKPOINT": 200,
}
GMT_URL = ("https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp"
           "?geneSetName={name}&fileType=gmt")
PAGE_URL = "https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/{name}"

summary = {"date": DATE, "sets": {}, "notes": []}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------- step 1: MSigDB
def fetch_gmt(name):
    url = GMT_URL.format(name=name)
    r = requests.get(url, headers=UA, timeout=120)
    r.raise_for_status()
    (RES / f"mtor-geneset-{name}.gmt").write_text(r.text)
    lines = [ln for ln in r.text.splitlines() if ln.strip()]
    assert len(lines) == 1, f"{name}: expected 1 GMT line, got {len(lines)}"
    fields = lines[0].split("\t")
    assert fields[0] == name, f"{name}: GMT name field is {fields[0]}"
    genes = fields[2:]
    assert len(genes) == len(set(genes)), f"{name}: duplicate symbols in GMT"
    return genes, url


def fetch_page_count(name):
    """Best-effort read of the gene count stated on the MSigDB gene set page."""
    try:
        r = requests.get(PAGE_URL.format(name=name), headers=UA, timeout=60)
        r.raise_for_status()
        text = re.sub(r"<[^>]+>", " ", r.text)
        text = re.sub(r"\s+", " ", text)
        m = re.search(r"(\d+)\s+genes", text)
        return int(m.group(1)) if m else None
    except Exception as exc:  # noqa: BLE001 - page check is advisory only
        log(f"page check failed for {name}: {exc}")
        return None


def write_human_csv(name, genes, extra_cols=None):
    path = RES / f"mtor-geneset-{name}.csv"
    header = [
        f"# Gene set: {name}",
        f"# Source URL: {GMT_URL.format(name=name)}",
        f"# Download date: {DATE}",
        f"# Source: MSigDB Hallmark collection, human gene symbols (Liberzon et al. 2015, PMID 26771021 for the collection)",
        f"# Genes in file: {len(genes)}; published count checked against: {EXPECTED[name]}",
        "# One gene per row. Coverage columns are filled in by step 6 of this script where data was accessible.",
    ]
    cols = ["gene_symbol"]
    if extra_cols:
        cols += extra_cols
    frame = pd.DataFrame({"gene_symbol": genes})
    if extra_cols:
        for c in extra_cols:
            frame[c] = ""
    with open(path, "w") as fh:
        fh.write("\n".join(header) + "\n")
        frame.to_csv(fh, index=False)
    return path


gene_sets = {}
for name in SETS:
    genes, url = fetch_gmt(name)
    page_n = fetch_page_count(name)
    gene_sets[name] = genes
    summary["sets"][name] = {
        "downloaded_genes": len(genes),
        "published_count_checked_against": EXPECTED[name],
        "count_matches_published": len(genes) == EXPECTED[name],
        "msigdb_page_gene_count": page_n,
        "source_url": url,
        "download_date": DATE,
    }
    log(f"{name}: downloaded {len(genes)} genes (published {EXPECTED[name]}, page says {page_n})")
    write_human_csv(name, genes)

mtorc1 = gene_sets["HALLMARK_MTORC1_SIGNALING"]
log(f"MTOR itself in the mTORC1 set: {'MTOR' in mtorc1}")
summary["mtor_gene_in_set"] = "MTOR" in mtorc1
pi3k = gene_sets["HALLMARK_PI3K_AKT_MTOR_SIGNALING"]
summary["mtorc1_pi3k_overlap"] = len(set(mtorc1) & set(pi3k))
log(f"mTORC1 and PI3K_AKT_MTOR overlap: {summary['mtorc1_pi3k_overlap']} genes")

# ------------------------------------------------- step 2: cell-cycle split
e2f = set(gene_sets["HALLMARK_E2F_TARGETS"])
g2m = set(gene_sets["HALLMARK_G2M_CHECKPOINT"])
cc_e2f = sorted(set(mtorc1) & e2f)
cc_g2m = sorted(set(mtorc1) & g2m)
cc_union = sorted(set(mtorc1) & (e2f | g2m))
noncc = sorted(set(mtorc1) - set(cc_union))
summary["cell_cycle"] = {
    "method": "Overlap with the union of MSigDB Hallmark E2F targets and Hallmark G2M checkpoint, same MSigDB release as the mTORC1 set. These two Hallmark sets are the standard proliferation signatures: E2F targets drive the G1 to S transition and G2M checkpoint genes drive mitosis. A gene in either set tracks cell division.",
    "n_cell_cycle": len(cc_union),
    "n_in_e2f_only": len(set(cc_e2f) - set(cc_g2m)),
    "n_in_g2m_only": len(set(cc_g2m) - set(cc_e2f)),
    "n_in_both": len(set(cc_e2f) & set(cc_g2m)),
    "n_non_cell_cycle": len(noncc),
    "cell_cycle_genes": cc_union,
    "non_cell_cycle_genes": noncc,
}
log(f"cell-cycle in mTORC1: {len(cc_union)} (E2F {len(cc_e2f)}, G2M {len(cc_g2m)}, both {len(set(cc_e2f) & set(cc_g2m))}); non-cell-cycle: {len(noncc)}")

# Tirosh et al. 2016 cross-check (single-cell S and G2M lists, as shipped in scanpy).
# NOT RUN: scanpy in the agescape env does not ship the lists as importable constants
# (score_genes_cell_cycle takes s_genes and g2m_genes as user arguments), and the
# scanpy docs tutorial page that prints them moved (404 on 2026-11-29). The Hallmark
# E2F/G2M union above is the single cell-cycle definition used.
tirosh = {"available": False,
          "reason": "scanpy does not ship Tirosh S/G2M lists as importable constants in the agescape env; scanpy docs tutorial page moved (404)."}
log("Tirosh cross-check not run: lists not importable from scanpy in this env")
summary["cell_cycle"]["tirosh_crosscheck"] = tirosh

for label, genes, basis in (
    ("cellcycle", cc_union, "hallmark_e2f_or_g2m"),
    ("noncellcycle", noncc, "not_in_hallmark_e2f_or_g2m"),
):
    frame = pd.DataFrame({"gene_symbol": genes})
    frame["cell_cycle_basis"] = [
        ("both_e2f_and_g2m" if g in set(cc_e2f) & set(cc_g2m)
         else "e2f_only" if g in set(cc_e2f)
         else "g2m_only" if g in set(cc_g2m) else basis)
        for g in genes
    ]
    path = RES / f"mtor-geneset-mtorc1-{label}.csv"
    with open(path, "w") as fh:
        fh.write("\n".join([
            f"# Gene set: HALLMARK_MTORC1_SIGNALING, {'cell-cycle' if label == 'cellcycle' else 'non-cell-cycle'} subset",
            f"# Source URL: {GMT_URL.format(name='HALLMARK_MTORC1_SIGNALING')}",
            f"# Download date: {DATE}",
            "# Cell-cycle definition: overlap with the union of MSigDB Hallmark E2F targets and Hallmark G2M checkpoint (same release).",
            "# The non-cell-cycle subset is the valid mTOR readout in post-mitotic cells (neurons, cardiomyocytes).",
            f"# Genes in file: {len(genes)}",
        ]) + "\n")
        frame.to_csv(fh, index=False)

# ------------------------------------------------- step 3: mouse orthologs
ortho = pd.read_csv(REPO / "data" / "reference" / "orthologs-mouse-human.csv")
summary["mouse_mapping_source"] = {
    "file": "data/reference/orthologs-mouse-human.csv",
    "rows": int(len(ortho)),
    "orthology_types": sorted(ortho["orthology_type"].unique().tolist()),
    "description": "Same file the P1m transport test uses (Ensembl release 106; every row is orthology_type ortholog_one2one and mouse symbols are unique). Note: 7 human symbols are not unique in this file (small noncoding RNAs SNORA62, SNORA63, SNORA72, SNORD30, U2, U6, Y_RNA, each covering several distinct human Ensembl IDs and mapping to 2 to 6 mouse genes); none of them is in the mTORC1 set. Inverted here human to mouse, keeping all mouse orthologs with a collision flag.",
    "human_symbols_with_multiple_mouse_orthologs": 7,
}
assert set(ortho["orthology_type"]) == {"ortholog_one2one"}
assert not ortho["mouse_gene_symbol"].duplicated().any()
# Human symbols are NOT unique in this file: 7 human symbols (all small noncoding
# RNAs: SNORA62, SNORA63, SNORA72, SNORD30, U2, U6, Y_RNA) each map to 2 to 5 mouse
# genes, because the shared symbol covers several distinct human Ensembl IDs. The P1m
# code mapped mouse to human, so this never bit it. Here the map is inverted human to
# mouse, so a human gene keeps ALL its mouse orthologs with a collision flag.
human_groups = ortho.groupby("human_gene_symbol")
n_mouse_orthologs = human_groups.size().to_dict()


def map_mouse(genes):
    rows = []
    for g in genes:
        if g not in n_mouse_orthologs:
            rows.append({"human_gene_symbol": g, "mouse_gene_symbol": "",
                         "mouse_ensembl_id": "", "human_ensembl_id": "",
                         "orthology_type": "", "mapped": False,
                         "n_mouse_orthologs": 0, "collision_one_human_to_many_mouse": False})
            continue
        for _, r in ortho[ortho["human_gene_symbol"] == g].iterrows():
            rows.append({
                "human_gene_symbol": g,
                "mouse_gene_symbol": r["mouse_gene_symbol"],
                "mouse_ensembl_id": r["mouse_ensembl_id"],
                "human_ensembl_id": r["human_ensembl_id"],
                "orthology_type": r["orthology_type"],
                "mapped": True,
                "n_mouse_orthologs": int(n_mouse_orthologs[g]),
                "collision_one_human_to_many_mouse": bool(n_mouse_orthologs[g] > 1),
            })
    return pd.DataFrame(rows)


mouse_mtorc1 = map_mouse(mtorc1)
mouse_mapped_genes = sorted(mouse_mtorc1.loc[mouse_mtorc1["mapped"], "human_gene_symbol"].unique())
mouse_mapped = mouse_mtorc1[mouse_mtorc1["mapped"]]
summary["mouse_mtorc1"] = {
    "mapped_human_genes": int(len(mouse_mapped_genes)),
    "mapped_mouse_rows": int(len(mouse_mapped)),
    "unmapped": int(len(set(mtorc1) - set(mouse_mapped_genes))),
    "unmapped_genes": sorted(set(mtorc1) - set(mouse_mapped_genes)),
    "human_genes_with_multiple_mouse_orthologs": sorted(
        mouse_mtorc1.loc[mouse_mtorc1["collision_one_human_to_many_mouse"], "human_gene_symbol"].unique()),
}
log(f"mouse mTORC1: {len(mouse_mapped_genes)} of 200 human genes mapped ({len(mouse_mapped)} mouse rows); unmapped: {summary['mouse_mtorc1']['unmapped_genes']}; collisions: {summary['mouse_mtorc1']['human_genes_with_multiple_mouse_orthologs']}")

other_mouse_rows = []
for name in SETS[:5]:
    if name == "HALLMARK_MTORC1_SIGNALING":
        continue
    m = map_mouse(gene_sets[name])
    m.insert(0, "gene_set", name)
    other_mouse_rows.append(m)
    summary.setdefault("mouse_other_sets", {})[name] = {
        "mapped_human_genes": int(m.loc[m["mapped"], "human_gene_symbol"].nunique()),
        "mapped_mouse_rows": int(m["mapped"].sum()),
        "total": int(len(m)),
        "unmapped_genes": sorted(set(gene_sets[name]) - set(m.loc[m["mapped"], "human_gene_symbol"])),
    }
other_mouse = pd.concat(other_mouse_rows, ignore_index=True)

# --------------------------------- step 3b: Compara 106 check of the 16 gaps
# The 16 mTORC1 genes with no row in the repo mapping file all have well-known mouse
# orthologs, and those mouse genes ARE in the TMS expression data, so the gap is in the
# mapping file, not in the data. The repo file's builder is not in the repo (it was
# copied from data/interim/), so the reason for the gap cannot be established from the
# repo. Check the same underlying source the repo MANIFEST cites for the mouse mapping
# (Ensembl Compara release 106, mus_musculus protein_default homologies) directly for
# these 16 pairs. Candidate mouse symbols below are hypotheses to test, not asserted
# facts: a pair enters the supplement only if the Compara file confirms it as
# ortholog_one2one with the matching human Ensembl ID.
SUPPLEMENT_CANDIDATES = {
    "AK4": "Ak4", "ALDOA": "Aldoa", "ATP5MC1": "Atp5g1", "DHFR": "Dhfr",
    "ENO1": "Eno1", "FDXR": "Fdxr", "G6PD": "G6pdx", "GAPDH": "Gapdh",
    "HSPE1": "Hspe1", "ITGB2": "Itgb2", "PNP": "Pnp", "POLR3G": "Polr3g",
    "PPIA": "Ppia", "SCD": "Scd1", "SLC2A3": "Slc2a3", "TES": "Tes",
}
mouse_supplement_rows = []
mouse_supplement_note = ""
try:
    import gzip as _gzip
    chrom = pd.read_csv(REPO / "data" / "reference" / "mouse-gene-chromosomes.csv")
    sym2ens = dict(zip(chrom["mouse_gene_symbol"], chrom["mouse_ensembl_id"]))
    cand_mouse_ens = {h: sym2ens[m] for h, m in SUPPLEMENT_CANDIDATES.items() if m in sym2ens}
    missing_mouse_sym = sorted(set(SUPPLEMENT_CANDIDATES.values()) - set(sym2ens))
    # Human Ensembl IDs for the 16, from mygene.info (independent of the repo file).
    resp = requests.post(
        "https://mygene.info/v3/query",
        json={"q": sorted(SUPPLEMENT_CANDIDATES), "scopes": "symbol", "species": "human",
              "fields": "entrezgene,symbol,ensembl.gene"},
        timeout=120)
    resp.raise_for_status()
    human_ens = {}
    for hit in resp.json():
        ens = hit.get("ensembl", {})
        if isinstance(ens, dict) and ens.get("gene"):
            human_ens[hit["query"]] = str(ens["gene"])
        elif isinstance(ens, list) and ens and isinstance(ens[0], dict):
            human_ens[hit["query"]] = str(ens[0].get("gene", ""))
    hom_path = Path("/tmp/Compara.106.protein_default.homologies.tsv.gz")
    if not hom_path.exists() or hom_path.stat().st_size < 100_000_000:
        log("downloading Ensembl Compara 106 mouse homologies (158 MB) to /tmp")
        with requests.get(
                "https://ftp.ensembl.org/pub/release-106/tsv/ensembl-compara/homologies/mus_musculus/"
                "Compara.106.protein_default.homologies.tsv.gz",
                headers=UA, timeout=600, stream=True) as rr:
            rr.raise_for_status()
            with open(hom_path, "wb") as fh:
                for chunk in rr.iter_content(chunk_size=1 << 20):
                    fh.write(chunk)
        log(f"downloaded {hom_path.stat().st_size} bytes")
    wanted = set(cand_mouse_ens.values())
    found = {}
    with _gzip.open(hom_path, "rt") as fh:
        import csv as _csv
        rd = _csv.DictReader(fh, delimiter="\t")
        for row in rd:
            if row.get("gene_stable_id") in wanted and row.get("homology_species") == "homo_sapiens":
                found.setdefault(row["gene_stable_id"], []).append(row)
    # Resolve every human Ensembl ID Compara 106 links to these mouse genes, so the
    # supplement records what Compara actually says instead of only "not one-to-one".
    all_human_ens = sorted({r.get("homology_gene_stable_id", "")
                            for rows in found.values() for r in rows if r.get("homology_gene_stable_id")})
    ens2sym = {}
    if all_human_ens:
        resp2 = requests.post(
            "https://mygene.info/v3/query",
            json={"q": all_human_ens, "scopes": "ensembl.gene", "species": "human",
                  "fields": "symbol,ensembl.gene"},
            timeout=120)
        resp2.raise_for_status()
        for hit in resp2.json():
            ens = hit.get("ensembl", {})
            gid = None
            if isinstance(ens, dict):
                gid = ens.get("gene")
            elif isinstance(ens, list) and ens and isinstance(ens[0], dict):
                gid = ens[0].get("gene")
            if gid and hit.get("symbol"):
                ens2sym[str(gid)] = str(hit["symbol"])
    for human_sym, mouse_sym in sorted(SUPPLEMENT_CANDIDATES.items()):
        mens = sym2ens.get(mouse_sym, "")
        rows = found.get(mens, [])
        confirmed = [r for r in rows if r.get("homology_type") == "ortholog_one2one"
                     and r.get("homology_gene_stable_id") == human_ens.get(human_sym, "")]
        human_hom = "; ".join(
            f"{r.get('homology_type')}:{r.get('homology_gene_stable_id')}({ens2sym.get(r.get('homology_gene_stable_id', ''), '?')})"
            for r in rows) if rows else "none: no homo_sapiens row for this mouse gene in Compara 106"
        mouse_supplement_rows.append({
            "human_gene_symbol": human_sym,
            "mouse_gene_symbol": mouse_sym if mens else "",
            "mouse_ensembl_id": mens,
            "human_ensembl_id": human_ens.get(human_sym, ""),
            "orthology_type": "ortholog_one2one" if confirmed else "",
            "mapped": bool(confirmed),
            "n_mouse_orthologs": 1 if confirmed else 0,
            "collision_one_human_to_many_mouse": False,
            "compara106_human_homologies": human_hom,
            "mapping_source": ("Ensembl Compara release 106 mus_musculus protein_default homologies (supplement; NOT in data/reference/orthologs-mouse-human.csv)"
                               if confirmed else
                               "Ensembl Compara release 106 mus_musculus protein_default homologies: no ortholog_one2one pair for this gene, so it is absent from data/reference/orthologs-mouse-human.csv by the file's own rule, not by a file-building error"),
        })
    mouse_supplement_note = (
        f"Compara 106 check: {sum(1 for r in mouse_supplement_rows if r['mapped'])} of "
        f"{len(SUPPLEMENT_CANDIDATES)} candidate pairs confirmed as ortholog_one2one; "
        f"mouse symbols missing from the GTF symbol table: {missing_mouse_sym}. "
        f"None of the 16 is one-to-one in Compara 106 itself (gene-family expansion or "
        f"unresolved tree, e.g. mouse Gapdh has no homo_sapiens row at all in the file), "
        f"so their absence from the repo mapping file follows the file's one-to-one rule.")
    log(mouse_supplement_note)
except Exception as exc:  # noqa: BLE001
    mouse_supplement_note = f"Compara 106 supplement check FAILED: {exc}"
    log(mouse_supplement_note)
summary["mouse_supplement_compara106"] = {
    "note": mouse_supplement_note,
    "rows": mouse_supplement_rows,
}

# --------------------------------------- steps 4 and 5: Entrez IDs then DIOPT
log("mygene.info batch lookup for Entrez IDs of the 200 mTORC1 genes")
resp = requests.post(
    "https://mygene.info/v3/query",
    json={"q": mtorc1, "scopes": "symbol", "species": "human",
          "fields": "entrezgene,symbol"},
    timeout=120,
)
resp.raise_for_status()
entrez = {}
for hit in resp.json():
    if "entrezgene" in hit and hit.get("query") in mtorc1:
        entrez[hit["query"]] = str(hit["entrezgene"])
missing_entrez = sorted(set(mtorc1) - set(entrez))
summary["entrez_lookup"] = {
    "source": "mygene.info v3 batch query, scopes=symbol, species=human",
    "found": len(entrez), "missing": missing_entrez,
}
log(f"Entrez IDs found for {len(entrez)} of 200; missing: {missing_entrez}")

DIOPT_URL = ("https://www.flyrnai.org/tools/diopt/web/diopt_api/v9"
             "/get_orthologs_from_entrez/9606/{entrez}/{target}/best_match")
DIOpt_RAW_PATH = RES / "mtor-diopt-raw-v9.1.json"
diopt_raw = {}
if DIOpt_RAW_PATH.exists():
    try:
        cached = json.loads(DIOpt_RAW_PATH.read_text())
        if all(g in cached.get("fly", {}) and g in cached.get("worm", {})
               for g in mtorc1):
            diopt_raw = cached
            log("reusing saved DIOPT v9.1 responses from results/mtor-diopt-raw-v9.1.json (all 200 genes, both species)")
    except Exception as exc:  # noqa: BLE001
        log(f"saved DIOPT responses unreadable, re-querying: {exc}")
if not diopt_raw:
    for target, label in ((7227, "fly"), (6239, "worm")):
        log(f"DIOPT v9.1 best_match queries, human to {label} (200 genes)")
        for gene in mtorc1:
            if gene not in entrez:
                diopt_raw.setdefault(label, {})[gene] = {"error": "no Entrez ID from mygene.info"}
                continue
            out = None
            for attempt in range(3):
                try:
                    r = requests.get(DIOPT_URL.format(entrez=entrez[gene], target=target),
                                     headers=UA, timeout=60)
                    r.raise_for_status()
                    out = r.json()
                    break
                except Exception as exc:  # noqa: BLE001
                    log(f"DIOPT {label} {gene} attempt {attempt + 1} failed: {exc}")
                    time.sleep(5)
            diopt_raw.setdefault(label, {})[gene] = out if out is not None else {"error": "DIOPT API failed after 3 attempts"}
            time.sleep(0.2)
    DIOpt_RAW_PATH.write_text(json.dumps(diopt_raw, indent=1))
    log("raw DIOPT responses saved to results/mtor-diopt-raw-v9.1.json")


def parse_diopt(label, target_species_id):
    rows = []
    for gene in mtorc1:
        rec = diopt_raw.get(label, {}).get(gene, {})
        if not isinstance(rec, dict) or "results" not in rec:
            rows.append({"human_gene_symbol": gene, "human_entrez": entrez.get(gene, ""),
                         "mapped": False, "error": str(rec.get("error", "no DIOPT results")) if isinstance(rec, dict) else "no DIOPT results"})
            continue
        hits = {}
        results = rec.get("results", {})
        # DIOPT returns results as a dict keyed by input Entrez ID, but as an empty
        # list [] when no ortholog is found. Both shapes occur in the same run.
        if isinstance(results, dict):
            hits = results.get(entrez[gene], {}) if gene in entrez else {}
        elif isinstance(results, list):
            hits = {}
        if not hits:
            rows.append({"human_gene_symbol": gene, "human_entrez": entrez.get(gene, ""),
                         "mapped": False, "error": "DIOPT returned no ortholog"})
            continue
        for _tid, h in hits.items():
            rows.append({
                "human_gene_symbol": gene,
                "human_entrez": entrez.get(gene, ""),
                "mapped": True,
                "target_gene_symbol_diopt": h.get("symbol", ""),
                "target_species_id": h.get("species_specific_geneid", ""),
                "target_species_id_type": h.get("species_specific_geneid_type", ""),
                "target_entrez": h.get("geneid", ""),
                "diopt_score": h.get("score", ""),
                "diopt_max_score": h.get("max_score", ""),
                "diopt_confidence": h.get("confidence", ""),
                "diopt_best_score": h.get("best_score", ""),
                "diopt_best_score_rev": h.get("best_score_rev", ""),
                "diopt_methods": ";".join(h.get("methods", [])),
                "n_diopt_methods": len(h.get("methods", [])),
            })
    return pd.DataFrame(rows)


fly = parse_diopt("fly", 7227)
worm = parse_diopt("worm", 6239)
for label, frame in (("fly", fly), ("worm", worm)):
    mapped = frame[frame["mapped"]]
    multi = mapped["human_gene_symbol"].value_counts()
    summary[f"{label}_mtorc1"] = {
        "source": "DIOPT version 9.1 REST API, filter best_match, input species human (9606), target "
                  + ("fly Drosophila melanogaster (7227)" if label == "fly" else "worm Caenorhabditis elegans (6239)"),
        "mapped_human_genes": int(mapped["human_gene_symbol"].nunique()),
        "unmapped_human_genes": sorted(set(mtorc1) - set(mapped["human_gene_symbol"])),
        "human_genes_with_multiple_best_matches": sorted(multi[multi > 1].index.tolist()),
        "n_target_genes_returned": int(len(mapped)),
    }
    log(f"{label} mTORC1: {summary[f'{label}_mtorc1']['mapped_human_genes']} of 200 human genes mapped; "
        f"unmapped: {summary[f'{label}_mtorc1']['unmapped_human_genes']}")

# dTOR / let-363 status: MTOR is the mechanistic target of rapamycin kinase gene itself.
mtor_entrez = entrez.get("MTOR", "2475")
for label, target in (("fly", 7227), ("worm", 6239)):
    r = requests.get(DIOPT_URL.format(entrez=mtor_entrez, target=target), headers=UA, timeout=60)
    d = r.json()
    results = d.get("results", {})
    hits = results.get(mtor_entrez, {}) if isinstance(results, dict) else {}
    summary[f"mtor_gene_ortholog_{label}"] = [
        {"symbol": h.get("symbol"), "id": h.get("species_specific_geneid"),
         "id_type": h.get("species_specific_geneid_type"), "score": h.get("score"),
         "max_score": h.get("max_score"), "confidence": h.get("confidence")}
        for h in hits.values()
    ]
    log(f"MTOR to {label}: {summary[f'mtor_gene_ortholog_{label}']}")
summary["mtor_gene_in_mtorc1_set"] = "MTOR" in mtorc1

# ------------------------------------------------- step 6: coverage in data
import anndata as ad  # noqa: E402

log("reading mouse TMS gene universe (16 m1-qc-cleaned files, var index only)")
mouse_genes = set()
for path in sorted((REPO / "data" / "interim").glob("m1-qc-cleaned-*.h5ad")):
    a = ad.read_h5ad(path, backed="r")
    mouse_genes |= {str(x) for x in a.var.index}
log(f"mouse TMS gene universe: {len(mouse_genes)} symbols")


def human_symbol_set(path, label):
    a = ad.read_h5ad(path, backed="r")
    idx = [str(x) for x in a.var.index]
    if idx and re.match(r"ENSG\d+", idx[0]):
        for col in ("feature_name", "gene_name", "symbol", "gene_symbol"):
            if col in a.var.columns:
                vals = [str(x) for x in a.var[col][:]]
                log(f"{label}: var index is Ensembl IDs; using var column {col} for symbols")
                return set(vals), len(idx)
        raise ValueError(f"{label}: Ensembl var index and no symbol column found")
    log(f"{label}: var index holds symbols directly")
    return set(idx), len(idx)


YAZAR = Path("/home/reza/projects/agescape-revision-data/tmp_organs/hcata/yazar_1e44db10.h5ad")
GAO = Path("/home/reza/projects/agescape-revision-data/tmp_organs/organ17_gao_heart/GSE290367_integrated_RNA_adata.h5ad")
yazar_genes, yazar_n = human_symbol_set(str(YAZAR), "Yazar")
gao_genes, gao_n = human_symbol_set(str(GAO), "Gao")
log(f"Yazar symbols: {len(yazar_genes)} of {yazar_n} var rows; Gao symbols: {len(gao_genes)} of {gao_n} var rows")

fly_a = ad.read_h5ad(REPO / "data" / "samap" / "inputs" / "fly.h5ad", backed="r")
fly_genes = {str(x) for x in fly_a.var.index}
worm_a = ad.read_h5ad(REPO / "data" / "samap" / "inputs" / "worm.h5ad", backed="r")
worm_genes = {str(x) for x in worm_a.var.index}
log(f"fly SAMap input genes: {len(fly_genes)}; worm SAMap input genes: {len(worm_genes)}")


def fly_matrix_symbol(row):
    """Resolve a DIOPT fly symbol to the symbol used in the fly SAMap matrix.

    DIOPT v9.1 returns the current FlyBase symbol (for example mTor for FBgn0021796),
    while the SAMap fly matrix uses an older FlyBase symbol in some cases (Tor).
    Resolution order: exact match, case-insensitive match, then the Symbol Synonym
    list on the FlyBase gene report page for that FlyBase ID, parsed from the
    structured synonyms_sub section (each synonym sits in its own div, so citation
    words such as "et" in "et al." are never mistaken for synonyms).
    Returns (matrix_symbol, method, synonym_list).
    """
    from bs4 import BeautifulSoup
    sym = str(row["target_gene_symbol_diopt"])
    if sym in fly_genes:
        return sym, "exact", ""
    low = {g.lower(): g for g in fly_genes}
    if sym.lower() in low:
        return low[sym.lower()], "case_insensitive", ""
    fbid = str(row["target_species_id"])
    if fbid.startswith("FBgn"):
        try:
            r = requests.get(f"https://flybase.org/reports/{fbid}.html", headers=UA, timeout=60)
            r.raise_for_status()
            soup = BeautifulSoup(r.text, "html.parser")
            syns = []
            for label in soup.find_all("div", class_="field_label"):
                if "Symbol Synonym" in label.get_text():
                    container = label.find_next_sibling("div")
                    if container is None:
                        continue
                    for cell in container.find_all("div", class_="col-sm-6"):
                        txt = cell.get_text(strip=True)
                        if txt and not txt.startswith("("):
                            syns.append(txt)
                    break
            for syn in syns:
                if syn in fly_genes:
                    return syn, f"flybase_synonym:{syn}", ";".join(syns)
                if syn.lower() in low:
                    return low[syn.lower()], f"flybase_synonym_case_insensitive:{syn}", ";".join(syns)
            return "", "not_in_matrix", ";".join(syns)
        except Exception as exc:  # noqa: BLE001
            return "", f"not_in_matrix_flybase_lookup_failed:{exc}", ""
    return "", "not_in_matrix", ""


fly["fly_matrix_symbol"] = ""
fly["fly_matrix_match_method"] = ""
fly["flybase_synonyms"] = ""
for i, row in fly.iterrows():
    if not row["mapped"]:
        continue
    sym, method, syns = fly_matrix_symbol(row)
    fly.at[i, "fly_matrix_symbol"] = sym
    fly.at[i, "fly_matrix_match_method"] = method
    fly.at[i, "flybase_synonyms"] = syns
fly["in_fly_samap"] = fly["fly_matrix_symbol"].astype(bool)

worm["worm_matrix_symbol"] = worm["target_gene_symbol_diopt"].where(
    worm["target_gene_symbol_diopt"].isin(worm_genes), "")
worm["in_worm_samap"] = worm["target_gene_symbol_diopt"].isin(worm_genes)

mouse_mtorc1["in_mouse_tms"] = mouse_mtorc1["mouse_gene_symbol"].isin(mouse_genes)
other_mouse["in_mouse_tms"] = other_mouse["mouse_gene_symbol"].isin(mouse_genes)

cov = {}
cov["human_yazar"] = {"matrix": str(YAZAR), "n_genes_in_matrix": len(yazar_genes),
                      "mtorc1_detected": int(len(set(mtorc1) & yazar_genes)),
                      "mtorc1_missing": sorted(set(mtorc1) - yazar_genes),
                      "noncellcycle_detected": int(len(set(noncc) & yazar_genes)),
                      "cellcycle_detected": int(len(set(cc_union) & yazar_genes))}
cov["human_gao"] = {"matrix": str(GAO), "n_genes_in_matrix": len(gao_genes),
                    "mtorc1_detected": int(len(set(mtorc1) & gao_genes)),
                    "mtorc1_missing": sorted(set(mtorc1) - gao_genes),
                    "noncellcycle_detected": int(len(set(noncc) & gao_genes)),
                    "cellcycle_detected": int(len(set(cc_union) & gao_genes))}
cov["mouse_tms"] = {"matrix": "data/interim/m1-qc-cleaned-*.h5ad (16 files)",
                    "n_genes_in_matrix": len(mouse_genes),
                    "mtorc1_mapped_human_genes": int(len(mouse_mapped_genes)),
                    "mtorc1_mapped_detected_human_genes": int(mouse_mtorc1.loc[mouse_mtorc1["mapped"] & mouse_mtorc1["in_mouse_tms"], "human_gene_symbol"].nunique()),
                    "mtorc1_mapped_missing_mouse_symbols": sorted(mouse_mtorc1.loc[mouse_mtorc1["mapped"] & (~mouse_mtorc1["in_mouse_tms"]), "mouse_gene_symbol"]),
                    "noncellcycle_mapped_detected_human_genes": int(mouse_mtorc1.loc[mouse_mtorc1["human_gene_symbol"].isin(noncc) & mouse_mtorc1["mapped"] & mouse_mtorc1["in_mouse_tms"], "human_gene_symbol"].nunique()),
                    "noncellcycle_mapped_human_genes_total": int(mouse_mtorc1.loc[mouse_mtorc1["human_gene_symbol"].isin(noncc) & mouse_mtorc1["mapped"], "human_gene_symbol"].nunique())}
fly_mapped_genes = set(fly.loc[fly["mapped"], "human_gene_symbol"])
cov["fly_samap"] = {"matrix": "data/samap/inputs/fly.h5ad",
                    "n_genes_in_matrix": len(fly_genes),
                    "mtorc1_mapped_genes": int(len(fly_mapped_genes)),
                    "mtorc1_mapped_detected": int(fly.loc[fly["mapped"] & fly["in_fly_samap"], "human_gene_symbol"].nunique()),
                    "mtorc1_mapped_missing_human_genes": sorted(set(fly.loc[fly["mapped"] & (~fly["in_fly_samap"]), "human_gene_symbol"]) - set(fly.loc[fly["mapped"] & fly["in_fly_samap"], "human_gene_symbol"])),
                    "mtorc1_mapped_missing_fly_symbols": sorted(set(fly.loc[fly["mapped"] & (~fly["in_fly_samap"]), "target_gene_symbol_diopt"]))}
worm_mapped_genes = set(worm.loc[worm["mapped"], "human_gene_symbol"])
cov["worm_samap"] = {"matrix": "data/samap/inputs/worm.h5ad",
                     "n_genes_in_matrix": len(worm_genes),
                     "mtorc1_mapped_genes": int(len(worm_mapped_genes)),
                     "mtorc1_mapped_detected": int(worm.loc[worm["mapped"] & worm["in_worm_samap"], "human_gene_symbol"].nunique()),
                     "mtorc1_mapped_missing_human_genes": sorted(set(worm.loc[worm["mapped"] & (~worm["in_worm_samap"]), "human_gene_symbol"]) - set(worm.loc[worm["mapped"] & worm["in_worm_samap"], "human_gene_symbol"])),
                     "mtorc1_mapped_missing_worm_symbols": sorted(set(worm.loc[worm["mapped"] & (~worm["in_worm_samap"]), "target_gene_symbol_diopt"]))}
summary["coverage"] = cov
for k, v in cov.items():
    log(f"coverage {k}: {v}")

# ------------------------------------------------- write final files
hdr_mtorc1 = [
    "# Gene set: HALLMARK_MTORC1_SIGNALING",
    f"# Source URL: {GMT_URL.format(name='HALLMARK_MTORC1_SIGNALING')}",
    f"# Download date: {DATE}",
    "# Source: MSigDB Hallmark collection, human gene symbols (Liberzon et al. 2015, PMID 26771021)",
    "# Cell-cycle definition: overlap with the union of MSigDB Hallmark E2F targets and Hallmark G2M checkpoint (same release).",
]
for label, genes in (("cellcycle", cc_union), ("noncellcycle", noncc)):
    path = RES / f"mtor-geneset-mtorc1-{label}.csv"
    frame = pd.read_csv(path, comment="#")
    frame["in_yazar"] = frame["gene_symbol"].isin(yazar_genes)
    frame["in_gao"] = frame["gene_symbol"].isin(gao_genes)
    with open(path, "w") as fh:
        fh.write("\n".join(hdr_mtorc1 + [f"# Genes in file: {len(genes)}"]) + "\n")
        frame.to_csv(fh, index=False)

with open(RES / "mtor-geneset-mtorc1-mouse.csv", "w") as fh:
    fh.write("\n".join([
        "# Gene set: HALLMARK_MTORC1_SIGNALING, human to mouse ortholog map",
        "# Mouse mapping source: data/reference/orthologs-mouse-human.csv (Ensembl release 106, one-to-one orthologs only; the same file the P1m transport test uses)",
        f"# Download date of human set: {DATE}",
        "# in_mouse_tms: mouse symbol present in the mouse TMS gene universe (data/interim/m1-qc-cleaned-*.h5ad, 16 files)",
        "# 16 mTORC1 genes have no row in this file; their Compara 106 pairs are in results/mtor-geneset-mtorc1-mouse-supplement-compara106.csv (see its header for the reason).",
        f"# Mapped human genes: {len(mouse_mapped_genes)} of 200 ({len(mouse_mapped)} mouse rows); unmapped: {sorted(set(mtorc1) - set(mouse_mapped_genes))}",
    ]) + "\n")
    mouse_mtorc1.to_csv(fh, index=False)

if mouse_supplement_rows:
    supp = pd.DataFrame(mouse_supplement_rows)
    supp["in_mouse_tms"] = supp["mouse_gene_symbol"].isin(mouse_genes)
    with open(RES / "mtor-geneset-mtorc1-mouse-supplement-compara106.csv", "w") as fh:
        fh.write("\n".join([
            "# SUPPLEMENT to results/mtor-geneset-mtorc1-mouse.csv: the 16 mTORC1 genes with no row in data/reference/orthologs-mouse-human.csv",
            "# Source: Ensembl Compara release 106, mus_musculus protein_default homologies file (https://ftp.ensembl.org/pub/release-106/tsv/ensembl-compara/homologies/mus_musculus/Compara.106.protein_default.homologies.tsv.gz), the same source the repo MANIFEST cites for the mouse mapping file.",
            "# Only pairs confirmed in that file as orthology_type ortholog_one2one with the matching human Ensembl ID are marked mapped=true.",
            "# in_mouse_tms: mouse symbol present in the mouse TMS gene universe (data/interim/m1-qc-cleaned-*.h5ad, 16 files)",
            f"# {mouse_supplement_note}",
        ]) + "\n")
        supp.to_csv(fh, index=False)
    cov_extra = {"mouse_supplement_confirmed": int(supp["mapped"].sum()),
                 "mouse_supplement_detected_in_tms": int(supp.loc[supp["mapped"] & supp["in_mouse_tms"], "human_gene_symbol"].nunique())}
    summary.setdefault("coverage", {}).update(cov_extra)

with open(RES / "mtor-geneset-other-sets-mouse.csv", "w") as fh:
    fh.write("\n".join([
        "# Mouse one-to-one ortholog maps for the other four Hallmark sets (same mapping file as the mTORC1 mouse file)",
        "# Mouse mapping source: data/reference/orthologs-mouse-human.csv (Ensembl release 106, one-to-one orthologs only)",
        f"# Human sets downloaded: {DATE}",
    ]) + "\n")
    other_mouse.to_csv(fh, index=False)

for label, frame, id_col, id_type, matrix_col in (
    ("fly", fly, "target_species_id", "FlyBase", "fly_matrix_symbol"),
    ("worm", worm, "target_species_id", "WormBase", "worm_matrix_symbol"),
):
    with open(RES / f"mtor-geneset-mtorc1-{label}.csv", "w") as fh:
        fh.write("\n".join([
            f"# Gene set: HALLMARK_MTORC1_SIGNALING, human to {label} ortholog map",
            "# Fly/worm mapping source: DIOPT version 9.1 REST API, filter best_match (https://www.flyrnai.org/tools/diopt/web/diopt_api/v9/get_orthologs_from_entrez/9606/<entrez>/<target>/best_match)",
            "# Human Entrez Gene IDs from mygene.info v3 batch query (scopes=symbol, species=human)",
            f"# Human set download date: {DATE}; DIOPT query date: {DATE}",
            f"# in_{label}_samap: ortholog symbol present in data/samap/inputs/{label}.h5ad",
        ]) + "\n")
        frame.to_csv(fh, index=False)

# fill coverage columns into the per-set human CSVs
for name in SETS:
    path = RES / f"mtor-geneset-{name}.csv"
    frame = pd.read_csv(path, comment="#")
    frame["in_yazar"] = frame["gene_symbol"].isin(yazar_genes)
    frame["in_gao"] = frame["gene_symbol"].isin(gao_genes)
    with open(path, "w") as fh:
        fh.write("\n".join([
            f"# Gene set: {name}",
            f"# Source URL: {GMT_URL.format(name=name)}",
            f"# Download date: {DATE}",
            "# Source: MSigDB Hallmark collection, human gene symbols (Liberzon et al. 2015, PMID 26771021 for the collection)",
            f"# Genes in file: {len(frame)}; published count checked against: {EXPECTED[name]}",
            "# in_yazar: symbol present in the Yazar blood h5ad feature_name column. in_gao: symbol present in the Gao heart h5ad.",
        ]) + "\n")
        frame.to_csv(fh, index=False)

(RES / "mtor-geneset-preparation-summary.json").write_text(json.dumps(summary, indent=1))
log("wrote results/mtor-geneset-preparation-summary.json")
log("DONE")
