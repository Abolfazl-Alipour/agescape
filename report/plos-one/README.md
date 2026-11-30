# PLOS ONE manuscript

Source of truth: `final-plos-one.tex`.

Compiled review copy: `final-plos-one.pdf`, built with Tectonic 0.15.0.

The current title is "Aging-associated local cell-type fraction shifts and per-cell expression concentrating on fewer genes in mouse and human single-cell transcriptomic data". The abstract is 374 words, and the PDF is 46 pages with five main figures, six SI figures, and 77 cited references.

The manuscript reports the pooled mature 577-test fraction family as primary (39 pass correction), with three mammalian primary rows (Mount Sinai School of Medicine brain samples: L6b glutamatergic neurons, oligodendrocytes, oligodendrocyte precursor cells), 20 fly rows, and one worm row (age-related stressed cells, ARSC). The mouse limb muscle macrophage row was removed as a processing-batch artifact. The full-range 605-test family is a disclosed comparator. The transport and mTOR trajectory tests now live in the companion paper; paper 1 reports the uniformity story (fractions, concentration, hierarchy, drift, interneuron).

The manuscript retains the scoped conclusion that no uniform response was detected under its stringent operational construct, without settling upstream causes or excluding shared mechanisms with cell-type-specific consequences.

Current package, head d5e903e: `agescape-d5e903e.pdf` (46 pages, md5 52acc9d8b654f786d232081754cd6d3e), `agescape-overleaf-d5e903e.zip` (23 files, md5 a491d194d56854a8dfac77d603351f9f), `agescape-d5e903e.docx` (md5 e86c0bf1830e98b829ab584381111071). Tex md5 f390ae82b7b95117b51fbb2ccda93eef. Checker PASS: abstract 374 words, five figures, 77 cited references, 6 SI figures. Tests 230 passed, 1 skipped.

Affiliation is Kavox Labs. Funding, competing interests, and ethics statements are author-confirmed in the source. No journal submission has been made.

To rebuild from this directory:

```bash
tectonic final-plos-one.tex
```

The older `report/manuscript-aging-mechanisms.md` is not part of this manuscript build.
