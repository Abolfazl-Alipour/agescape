# PLOS ONE manuscript

Source of truth: `final-plos-one.tex`.

Compiled review copy: `final-plos-one.pdf`, built with Tectonic 0.15.0.

The current title is "Disjointed aging-associated transcriptomic changes and local cell-type fraction shifts across mammals and invertebrates". The abstract is 406 words, and the PDF is 51 pages with five main figures, six SI figures, and 78 cited references. All in-text citations are clickable and jump to the bibliography (124 internal links).

The manuscript reports the pooled mature 577-test fraction family as primary (39 pass correction), with three mammalian primary rows (Mount Sinai School of Medicine brain samples: L6b glutamatergic neurons, oligodendrocytes, oligodendrocyte precursor cells), 20 fly rows, and one worm row (age-related stressed cells, ARSC). The mouse limb muscle macrophage row was removed as a processing-batch artifact. The pooled 577-test family is the only correction family reported; the full-range comparator family was removed on 2026-12-03. The transport and mTOR trajectory tests now live in the companion paper; paper 1 reports the uniformity story (fractions, concentration, hierarchy, drift, interneuron).

The manuscript retains the scoped conclusion that no uniform response was detected under its stringent operational construct, without settling upstream causes or excluding shared mechanisms with cell-type-specific consequences.

Current package, head 4641b8e: `agescape-4641b8e.pdf` (51 pages, md5 488abcc2de2b1cf618cfed2c4a5d9c47), `agescape-overleaf-4641b8e.zip` (23 files, md5 9ac437d124d70a8a3c219aac0f30baea), `agescape-4641b8e.docx` (md5 e3a14b87cd542ef218ed9122bf2c41fd). Tex md5 6c9d580705ad5c202eff70d8f97f2645. Checker PASS: abstract 406 words, five figures, 78 cited references, 6 SI figures. One sentence added to Results fractions: the OPC marker PDGFRA falls with age in MSSM (q 0.0012) and HBCC (q 0.014), so identity loss cannot be excluded as an explanation for the precursor fraction fall. Tests: not re-run (tex change only; 230 passed, 1 skipped at d5e903e).

Affiliation is Kavox Labs. Funding, competing interests, and ethics statements are author-confirmed in the source. No journal submission has been made.

To rebuild from this directory:

```bash
tectonic final-plos-one.tex
```

The older `report/manuscript-aging-mechanisms.md` is not part of this manuscript build.
