# Run log: mature-to-old concordance invocations (mouse, human, fly, worm, hierarchy)

Date written: 2026-12-09. Repo: `~/workspace/agescape-repo`, branch `master`, head `d9c22fb`.
Scope: this log records the exact commands that produced the committed mature
concordance files and the hierarchy files built from them. It changes no number
in the paper and touches no tex, PDF, docx, or zip file.

## 1. Commands, in order

Run from the repo root, in the `agescape` conda environment. Each command below
is one line; the fly and worm commands are quoted verbatim in
`reports/followup-mature-other-species-pergene.md` line 101.

### Mouse (one command)

```
python scripts/run_rev2_concordance.py --mature-only
```

Defaults that matter, from `scripts/run_rev2_concordance.py` lines 1437 to
1456: permutations 1000, split-half reps 100, bootstrap reps 2000,
interaction bootstrap reps 1000, seed 20261108. `--mature-only` restricts mouse
cells to donors aged 18 months and older before aggregation (line 1455).
Scrublet doublet removal is ON with the M1 settings (expected rate 0.06); the
report records zero scrublet failures
(`reports/followup-mature-concordance.md` lines 37 to 50). The mouse
permutation checkpoint is `scratch/rev2_concordance_checkpoint_mature.npz`
(`scripts/run_rev2_concordance.py` line 544). Run time recorded in the report:
12 minutes 8 seconds wall, peak RSS 4.1 GB, exit status 0.

Whether `--mouse-only` was also passed is unknown; see section 6, item 1.

### Human (one command)

```
python scripts/run_rev2_joint_concordance.py --species Human --mature-only --permutations 1000 --refresh-cache
```

`--mature-only` uses mature cells before aggregation: human 30 years and older
(`scripts/run_rev2_joint_concordance.py` line 288). The seed is not passed on
the command line; the script derives it (see section 4). The existing 20-plus
cache was backed up first to `concordance-cache/human-20plus-backup-20261121/`
and the cache was rebuilt with `--refresh-cache`
(`reports/followup-mature-concordance.md` lines 52 to 60). Run time recorded in
the report: 56 minutes 44 seconds wall, peak RSS 10.8 GB, exit status 0, no
errors. This command line is a reconstruction: the report attests each flag
separately but does not quote the full typed line.

### Fruit fly (one command, verbatim)

```
python scripts/run_rev2_joint_concordance.py --species 'Fruit fly' --mature-only --permutations 1000
```

Fly uses 30 days and older. The existing cache was verified to hold only 30,
50, and 70 day pools and was reused, so no `--refresh-cache` was passed
(`reports/followup-mature-other-species-pergene.md` line 66).

### Worm (one command, verbatim apart from the species value)

```
python scripts/run_rev2_joint_concordance.py --species 'C. elegans' --mature-only --permutations 1000 --refresh-cache
```

Worm uses 6 days and older. A separate cache,
`concordance-cache/worm/mature-6plus`, was rebuilt from the resolved raw H5AD
so the full-range cache was neither reused nor overwritten
(`reports/followup-mature-other-species-pergene.md` line 67).

### Hierarchy (nine commands, in order)

`scripts/run_mature_concordance_hierarchy.py` takes a mode as its first
argument. Level 0 takes no permutations. Level 2 takes `--permutations 1000`.
`assemble` takes no species and validates the scratch files before writing
(`scripts/run_mature_concordance_hierarchy.py` lines 1082 to 1101).

```
python scripts/run_mature_concordance_hierarchy.py level0 --species Mouse
python scripts/run_mature_concordance_hierarchy.py level0 --species Human
python scripts/run_mature_concordance_hierarchy.py level0 --species "Fruit fly"
python scripts/run_mature_concordance_hierarchy.py level0 --species "C. elegans"
python scripts/run_mature_concordance_hierarchy.py level0 --species Zebrafish
python scripts/run_mature_concordance_hierarchy.py level0 --species "Naked mole-rat"
python scripts/run_mature_concordance_hierarchy.py level2 --species Human --permutations 1000
python scripts/run_mature_concordance_hierarchy.py level2 --species "Fruit fly" --permutations 1000
python scripts/run_mature_concordance_hierarchy.py assemble
```

Level 2 is defined only for Human and Fruit fly; the script rejects any other
species for that mode (`scripts/run_mature_concordance_hierarchy.py` lines
1099 to 1100). Scratch output goes to `scratch/hierarchy/` by default
(line 40); that directory is not committed. Level 0 writes
`scratch/hierarchy/level0-<slug>.csv` plus excluded-unit and fidelity files
(lines 509 to 515). Level 2 writes `scratch/hierarchy/level2-<slug>-details.csv`
and the pair files under `results/` (lines 978 to 984). `assemble` writes the
final level 0 and level 2 files (lines 1021 to 1080).

## 2. How the output file names are decided

Mouse script (`scripts/run_rev2_concordance.py` lines 1469 to 1476): with
`--mature-only` the stem is `followup-mature-concordance-mouse`; without it the
stem is `reviewer-rev2-concordance`. It writes `<stem>.csv` and
`<stem>-strata.csv` to `results/`. The optional `--output-suffix` is empty by
default (line 1457), and no suffix was used: the committed names carry none.

Joint script (`scripts/run_rev2_joint_concordance.py` lines 334 to 337): with
`--mature-only` the stem is `followup-mature-concordance`; without it the stem
is `reviewer-rev2-joint-concordance`. It writes
`<stem>-<slug>.csv` and `<stem>-<slug>-strata.csv`, where the slug comes from
the `SLUGS` map at line 29: Human to `human`, Fruit fly to `fly`, C. elegans
to `worm`, Zebrafish to `zebrafish`. Applied to the four commands above, the
stems produce exactly the committed names
`followup-mature-concordance-human.csv`, `followup-mature-concordance-fly.csv`,
and `followup-mature-concordance-worm.csv`, plus their `-strata.csv` files.

## 3. Inputs and where they come from

The concordance scripts read the repo data tree, not hand-supplied files.
Mouse reads the Tabula Muris Senis droplet data; the raw file is checked
against SHA-256 `86e45e88f9c475253792f1bbcdf5851a5be0ef35da72fced607ed607ed261aebc099d`
(`scripts/run_rev2_concordance.py` lines 76 to 77). Human, fly, and worm read
through the joint script cache layer (`scripts/run_rev2_joint_concordance.py`
lines 27 and 119 to 150): human strata are cached under `concordance-cache/human/`,
worm under `concordance-cache/worm/mature-6plus` for the mature run. The
hierarchy script reads the committed concordance files back for its fidelity
checks: the mouse file (lines 444 to 451), the human, fly, and worm strata
files (lines 478 to 480), the worm summary (line 995), and the mouse
cross-tissue row for the level 2 assembly (lines 1045 to 1053). The level 2
zebrafish and naked mole rat rows come from the full-range files
`results/reviewer-rev2-joint-concordance-zebrafish.csv` and
`results/reviewer-rev2-concordance.csv`, not from mature runs
(lines 993 to 1020).

## 4. Seeds and defaults that matter

Mouse script: `--seed` defaults to 20261108
(`scripts/run_rev2_concordance.py` line 1441). The committed mouse file has no
`random_seed` column, but the report states seed 20261108 with 1000
permutations (`reports/followup-mature-concordance.md` lines 37 to 44).

Joint script: `--seed` defaults to None (line 285), and `--permutations`
defaults to 1000 (line 284). A None seed does NOT mean the run is
unseeded. `main` derives the seed at line 293:

```
seed = args.seed if args.seed is not None else 20261108 + sum(map(ord, args.species))
```

So the effective seed is fixed by the species name alone, and the runs are
seed-reproducible from the command line as written. The derived seeds match
the committed `random_seed` column exactly:

1. Human: 20261108 + sum of character codes of `Human` = 20261613. Committed
   `results/followup-mature-concordance-human.csv` records 20261613.
2. Fruit fly: 20261993. Committed
   `results/followup-mature-concordance-fly.csv` records 20261993.
3. C. elegans: 20261988. Committed
   `results/followup-mature-concordance-worm.csv` records 20261988.

Per stratum, the script uses seed plus the stratum index
(`scripts/run_rev2_joint_concordance.py` line 303). Passing `--seed` explicitly would replace the
derived seed; no `--seed` was passed in any of the four commands above.

Hierarchy script: Level 0 uses no permutations. Level 2 seeds are fixed
inside the script, not on the command line
(`scripts/run_mature_concordance_hierarchy.py` lines 777 to 783): Human
independent-by-cohort uses 20261613 + 7; fly paired-shared uses 20261993 + 2
and independent-by-tissue uses 20261993 + 3.

## 5. Outputs, with row counts and values verified against the committed files

Verified 2026-12-09 by reading the committed CSVs at head `d9c22fb`:

1. `results/followup-mature-concordance-mouse.csv`: 6 rows (3 gene sets by 2
   scopes). `results/followup-mature-concordance-mouse-strata.csv`: 7 rows.
   Within-tissue primary row verified: observed mean Pearson 0.2105 against
   joint null mean 0.1465, p 0.0220 (exact values 0.210467, 0.146460,
   0.021978), 260 pairs, 59 units, 14 donors, 1000 permutations.
2. `results/followup-mature-concordance-human.csv`: 1 row.
   `results/followup-mature-concordance-human-strata.csv`: 7 rows. Primary
   row verified: observed 0.1793 against null 0.2126, p 0.8152 (exact values
   0.179254, 0.212646, 0.815185), 1326 pairs, 127 units, 416 donors, 7 strata,
   1000 permutations, seed 20261613.
3. `results/followup-mature-concordance-fly.csv`: 1 row.
   `results/followup-mature-concordance-fly-strata.csv`: 2 rows (head and
   body). Primary row verified: observed 0.2191 against null 0.0381, p 0.0010
   (exact values 0.219107, 0.038114, 0.000999), 2491 pairs, 99 units, 72 pools,
   1000 permutations, seed 20261993.
4. `results/followup-mature-concordance-worm.csv`: 1 row.
   `results/followup-mature-concordance-worm-strata.csv`: 1 row. Primary row
   verified: observed 0.3621 against null 0.1601, p 0.0120 (exact values
   0.362095, 0.160089, 0.011988), 45 pairs, 10 units, 9 pools, 1000
   permutations, seed 20261988.
5. `results/followup-mature-concordance-six-species.csv`: 6 rows, one per
   species. See section 6, item 3: its producer is not identified.
6. Hierarchy files, all verified by row count:
   `results/followup-mature-hierarchy-level0.csv`: 311 rows (Mouse 59, Human
   127, Fruit fly 99, C. elegans 10, Zebrafish 14, Naked mole-rat 2), matching
   the expected unit counts in `scripts/run_mature_concordance_hierarchy.py`
   lines 58 to 62.
   `results/followup-mature-hierarchy-level2.csv`: 6 rows (Mouse, Human,
   Fruit fly, C. elegans, Zebrafish, Naked mole-rat).
   `results/followup-mature-hierarchy-level2-details.csv`: 21 rows (Human 15,
   Fruit fly 6).
   `results/followup-mature-hierarchy-level2-human-pairs.csv`: 6675 rows.
   `results/followup-mature-hierarchy-level2-human-cohort-pairs.csv`: 21 rows.
   `results/followup-mature-hierarchy-level2-fly-pairs.csv`: 2016 rows.
   `results/followup-mature-hierarchy-level0-fidelity.csv`: 52 rows.
   `results/followup-mature-hierarchy-level0-gene-set-sensitivity.csv`: 481
   rows.

## 6. What stays unknown or unreproducible, stated plainly

1. Whether `--mouse-only` was passed on the mouse command. The mouse script
   without `--mouse-only` also runs the interaction analysis and the sign test
   and rewrites `results/reviewer-rev2-mouse-human-interaction.csv` and
   `results/reviewer-rev2-sign-test-replacement.csv`
   (`scripts/run_rev2_concordance.py` lines 1477 to 1489). Those two files
   were last changed in commit `01e86b0`, before the mature run in commit
   `53a2a2f`, which is consistent with `--mouse-only` having been passed.
   But it does not prove it: both analyses are seeded with the same default
   seed 20261108 (`analyse_interaction` and `analyse_sign_test`, lines 970
   and 1123), so a rerun would rewrite byte-identical files and leave no git
   trace either. Both command forms write the same mouse files, so the
   committed mouse outputs are unaffected either way. The full form is
   `python scripts/run_rev2_concordance.py --mature-only`; the mouse-only
   form adds `--mouse-only`. No log records which one was typed.
2. The human command line is not quoted verbatim anywhere in the repo. Each
   flag is attested separately: `--mature-only` and the 30-plus filter in
   `reports/followup-mature-concordance.md` lines 52 to 55, `--refresh-cache`
   in lines 56 to 57, 1000 permutations and seed 20261613 in lines 57 to 58,
   and the seed derivation in the script. The reconstruction is therefore
   exact in flags, but the typed line itself is not on record.
3. `results/followup-mature-concordance-six-species.csv` has no identified
   producer. No script in the repo writes that file name, and the mouse and
   joint scripts do not emit it. Its values check out against the sources it
   cites: mouse within-tissue primary p 0.021978 and human p 0.815185 match
   the committed mouse and human files, and BH over those 2 mature tests
   gives q 0.043956 for mouse and q 0.815185 for human, matching the file.
   The fly, worm, zebrafish, and naked mole rat rows cite the original
   full-range file `results/reviewer-rev2-concordance.csv` and are marked not
   applicable as mature-to-old in the file itself. How the file was assembled
   is unknown.
4. No mature zebrafish joint run exists. The joint script accepts Zebrafish,
   but only 4 mature fish were available, below the 6-unit floor, so no
   `followup-mature-concordance-zebrafish.csv` was produced (commit `0df5da2`
   message). The zebrafish row in the level 2 and
   six-species files is the full-range exploratory value, not a mature value.
5. The hierarchy scratch directory `scratch/hierarchy/` is not committed.
   A reproducer must rerun all nine hierarchy commands to rebuild it; the
   committed `results/` files alone do not let `assemble` run.

## 7. Software versions

Python steps run in the `agescape` conda environment, pinned by
`environment.lock` (`REPRODUCE.md` lines 44 to 46; the fly and worm report
states the `agescape` conda environment at line 101). No R step is involved
in the concordance or hierarchy commands.
