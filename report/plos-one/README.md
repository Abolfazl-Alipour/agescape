# PLOS ONE manuscript

Source of truth: `final-plos-one.tex`.

Compiled review copy: `final-plos-one.pdf`, built with Tectonic 0.15.0.

The current title is "Aging-associated local cell-type fraction shifts and per-cell expression concentrating on fewer genes in mouse and human single-cell transcriptomic data". The abstract is 374 words, and the PDF is 45 pages with five main figures, six SI figures, and 74 cited references.

The manuscript reports the pooled mature 577-test fraction family as primary (39 pass correction), with three mammalian primary rows (Mount Sinai School of Medicine brain samples: L6b glutamatergic neurons, oligodendrocytes, oligodendrocyte precursor cells), 20 fly rows, and one worm row (age-related stressed cells, ARSC). The mouse limb muscle macrophage row was removed as a processing-batch artifact. The full-range 605-test family is a disclosed comparator. The transport and mTOR trajectory tests now live in the companion paper; paper 1 reports the uniformity story (fractions, concentration, hierarchy, drift, interneuron).

The manuscript retains the scoped conclusion that no uniform response was detected under its stringent operational construct, without settling upstream causes or excluding shared mechanisms with cell-type-specific consequences.

Current package, head 2a042ab: `agescape-2a042ab.pdf` (45 pages, md5 78b26358bc401d5d5c3917a72bed737a), `agescape-overleaf-2a042ab.zip` (23 files, md5 ec16a8bf5c60da156608db03b6b3f69b), `agescape-2a042ab.docx` (md5 f59e4c9d1aba4dd6383292e44484ec5d). Tex md5 33be52dfaba069347b56b3748805ccf4. Checker PASS: abstract 374 words, five figures, 74 cited references, 6 SI figures. Tests: not re-run (text-only tex change; 230 passed, 1 skipped at d5e903e).

Affiliation is Kavox Labs. Funding, competing interests, and ethics statements are author-confirmed in the source. No journal submission has been made.

To rebuild from this directory:

```bash
tectonic final-plos-one.tex
```

The older `report/manuscript-aging-mechanisms.md` is not part of this manuscript build.
