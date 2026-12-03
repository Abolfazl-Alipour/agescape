# PLOS ONE manuscript

Source of truth: `final-plos-one.tex`.

Compiled review copy: `final-plos-one.pdf`, built with Tectonic 0.15.0.

The current title is "Disjointed aging-associated transcriptomic changes and local cell-type fraction shifts across mammals and invertebrates". The abstract is 374 words, and the PDF is 45 pages with five main figures, six SI figures, and 74 cited references.

The manuscript reports the pooled mature 577-test fraction family as primary (39 pass correction), with three mammalian primary rows (Mount Sinai School of Medicine brain samples: L6b glutamatergic neurons, oligodendrocytes, oligodendrocyte precursor cells), 20 fly rows, and one worm row (age-related stressed cells, ARSC). The mouse limb muscle macrophage row was removed as a processing-batch artifact. The full-range 605-test family is a disclosed comparator. The transport and mTOR trajectory tests now live in the companion paper; paper 1 reports the uniformity story (fractions, concentration, hierarchy, drift, interneuron).

The manuscript retains the scoped conclusion that no uniform response was detected under its stringent operational construct, without settling upstream causes or excluding shared mechanisms with cell-type-specific consequences.

Current package, head e5533be: `agescape-e5533be.pdf` (44 pages, md5 24e7253644fb5d6971bc58809592aa4e), `agescape-overleaf-e5533be.zip` (23 files, md5 f67fc211e614b11a67ebe5d8dd4149e8), `agescape-e5533be.docx` (md5 fecc5fef5b61ba248565811dead443d6). Tex md5 17b09db32e2c56f4d5a9dc498d27be6e. Checker PASS: abstract 374 words, five figures, 78 cited references, 6 SI figures. Tests: not re-run (text-only tex changes; 230 passed, 1 skipped at d5e903e).

Affiliation is Kavox Labs. Funding, competing interests, and ethics statements are author-confirmed in the source. No journal submission has been made.

To rebuild from this directory:

```bash
tectonic final-plos-one.tex
```

The older `report/manuscript-aging-mechanisms.md` is not part of this manuscript build.
