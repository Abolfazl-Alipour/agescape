# PLOS ONE manuscript

Source of truth: `final-plos-one.tex`.

Compiled review copy: `final-plos-one.pdf`, built with Tectonic 0.15.0.

The current title is "Aging-associated local cell-type fraction shifts and per-cell expression concentrating on fewer genes in mouse and human single-cell transcriptomic data". The abstract is 439 words, and the PDF is 52 pages with five main figures, six SI figures, and 77 cited references.

The manuscript reports the pooled mature 577-test fraction family as primary (39 pass correction), with three mammalian headline rows (Mount Sinai School of Medicine brain samples: L6b glutamatergic neurons, oligodendrocytes, oligodendrocyte precursor cells), 20 fly rows, and one worm row (age-related stressed cells, ARSC). The mouse limb muscle macrophage row was removed as a processing-batch artifact. The full-range 605-test family is a disclosed comparator. The 2,000-draw matched-null analysis is primary for transport; the transport result is a failure to transport, not a noise failure.

The manuscript retains the scoped conclusion that no uniform response was detected under its stringent operational construct, without settling upstream causes or excluding shared mechanisms with cell-type-specific consequences.

Current package, head cc450d4: `agescape-cc450d4.pdf` (52 pages, md5 401445f42ef81051d70e3dfb2ca990dd), `agescape-overleaf-cc450d4.zip` (25 files, md5 6c3490b84ee58f757bacedceae9936db), `agescape-cc450d4.docx` (md5 73bbda37a8c6e2d77f0f6921fffce3a3). Tex md5 3d7e6ffb422ee802ef78361cb42a07c5. Checker PASS: abstract 439 words, five figures, 77 cited references, 6 SI figures. Tests 230 passed, 1 skipped.

Affiliation is Kavox Labs. Funding, competing interests, and ethics statements are author-confirmed in the source. No journal submission has been made.

To rebuild from this directory:

```bash
tectonic final-plos-one.tex
```

The older `report/manuscript-aging-mechanisms.md` is not part of this manuscript build.
