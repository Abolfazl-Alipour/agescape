# PLOS ONE manuscript

Source of truth: `final-plos-one.tex`.

Compiled review copy: `final-plos-one.pdf`, built with Tectonic 0.15.0.

The current title is "Disjointed aging-associated transcriptomic changes and local cell-type fraction shifts across mammals and invertebrates". The abstract is 374 words, and the PDF is 45 pages with five main figures, six SI figures, and 78 cited references.

The manuscript reports the pooled mature 577-test fraction family as primary (39 pass correction), with three mammalian primary rows (Mount Sinai School of Medicine brain samples: L6b glutamatergic neurons, oligodendrocytes, oligodendrocyte precursor cells), 20 fly rows, and one worm row (age-related stressed cells, ARSC). The mouse limb muscle macrophage row was removed as a processing-batch artifact. The pooled 577-test family is the only correction family reported; the full-range comparator family was removed on 2026-12-03. The transport and mTOR trajectory tests now live in the companion paper; paper 1 reports the uniformity story (fractions, concentration, hierarchy, drift, interneuron).

The manuscript retains the scoped conclusion that no uniform response was detected under its stringent operational construct, without settling upstream causes or excluding shared mechanisms with cell-type-specific consequences.

Current package, head a484e00: `agescape-a484e00.pdf` (45 pages, md5 31bdc04d075cffaf599bf3287f97d7e7), `agescape-overleaf-a484e00.zip` (23 files, md5 425f8f43e5f720716b56c8bab441fba5), `agescape-a484e00.docx` (md5 d58420762641847b17e8c1031299d018). Tex md5 19971d5de47e42e258178b278dab6c45. Checker PASS: abstract 374 words, five figures, 78 cited references, 6 SI figures. Tests: not re-run (figure-label-only change; 230 passed, 1 skipped at d5e903e).

Affiliation is Kavox Labs. Funding, competing interests, and ethics statements are author-confirmed in the source. No journal submission has been made.

To rebuild from this directory:

```bash
tectonic final-plos-one.tex
```

The older `report/manuscript-aging-mechanisms.md` is not part of this manuscript build.
