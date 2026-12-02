# PLOS ONE manuscript

Source of truth: `final-plos-one.tex`.

Compiled review copy: `final-plos-one.pdf`, built with Tectonic 0.15.0.

The current title is "Disjointed aging-associated transcriptomic changes and local cell-type fraction shifts across mammals and invertebrates". The abstract is 374 words, and the PDF is 45 pages with five main figures, six SI figures, and 74 cited references.

The manuscript reports the pooled mature 577-test fraction family as primary (39 pass correction), with three mammalian primary rows (Mount Sinai School of Medicine brain samples: L6b glutamatergic neurons, oligodendrocytes, oligodendrocyte precursor cells), 20 fly rows, and one worm row (age-related stressed cells, ARSC). The mouse limb muscle macrophage row was removed as a processing-batch artifact. The full-range 605-test family is a disclosed comparator. The transport and mTOR trajectory tests now live in the companion paper; paper 1 reports the uniformity story (fractions, concentration, hierarchy, drift, interneuron).

The manuscript retains the scoped conclusion that no uniform response was detected under its stringent operational construct, without settling upstream causes or excluding shared mechanisms with cell-type-specific consequences.

Current package, head 9f6fe2c: `agescape-9f6fe2c.pdf` (45 pages, md5 f4704e68da4077a1370e6ccfe764a3b7), `agescape-overleaf-9f6fe2c.zip` (23 files, md5 24df586e291621f93ef07ac898fc1c4d), `agescape-9f6fe2c.docx` (md5 d31ad520e860275eb2010d7d2697b38b). Tex md5 409f69f6da8cd6b93cd52f4b0443257a. Checker PASS: abstract 374 words, five figures, 78 cited references, 6 SI figures. Tests: not re-run (text-only tex changes plus a Fig 2 label rebuild whose script assertions passed; 230 passed, 1 skipped at d5e903e).

Affiliation is Kavox Labs. Funding, competing interests, and ethics statements are author-confirmed in the source. No journal submission has been made.

To rebuild from this directory:

```bash
tectonic final-plos-one.tex
```

The older `report/manuscript-aging-mechanisms.md` is not part of this manuscript build.
