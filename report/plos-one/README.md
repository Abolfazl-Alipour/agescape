# PLOS ONE manuscript

Source of truth: `final-plos-one.tex`.

Compiled review copy: `final-plos-one.pdf`, built with Tectonic 0.15.0.

The current title is "Disjointed aging-associated transcriptomic changes and local cell-type fraction shifts across mammals and invertebrates". The abstract is 406 words, and the PDF is 51 pages with five main figures, six SI figures, and 78 cited references. All in-text citations are clickable and jump to the bibliography (124 internal links).

The manuscript reports the pooled mature 577-test fraction family as primary (39 pass correction), with three mammalian primary rows (Mount Sinai School of Medicine brain samples: L6b glutamatergic neurons, oligodendrocytes, oligodendrocyte precursor cells), 20 fly rows, and one worm row (age-related stressed cells, ARSC). The mouse limb muscle macrophage row was removed as a processing-batch artifact. The pooled 577-test family is the only correction family reported; the full-range comparator family was removed on 2026-12-03. The transport and mTOR trajectory tests now live in the companion paper; paper 1 reports the uniformity story (fractions, concentration, hierarchy, drift, interneuron).

The manuscript retains the scoped conclusion that no uniform response was detected under its stringent operational construct, without settling upstream causes or excluding shared mechanisms with cell-type-specific consequences.

Current package, head c52a371: `agescape-c52a371.pdf` (51 pages, 501,466 bytes, md5 f01b9cfbdb646fa556220ff13c4ea5e2), `agescape-overleaf-c52a371.zip` (23 files, 4,960,425 bytes, md5 d82654a358e856b8b108de9dbe2f119f), `agescape-c52a371.docx` (289,514 bytes, md5 63e72914dbcbe9373ae792ca868adda2). Tex md5 f122ad7f880d242abb361e23c0118bc2. Checker PASS: abstract 406 words, five figures, 78 cited references, 6 SI figures. Abstract renamed "young-silent" to "mature-silent" in both uses, three drift/center-shift pointer sentences added to Results drift, and Figure 1 and S2 art rebuilt. Tests: 230 passed, 1 skipped at c52a371 (exit 0).

Affiliation is Kavox Labs. Funding, competing interests, and ethics statements are author-confirmed in the source. No journal submission has been made.

To rebuild from this directory:

```bash
tectonic final-plos-one.tex
```

The older `report/manuscript-aging-mechanisms.md` is not part of this manuscript build.
