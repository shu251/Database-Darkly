# Phylogenetic placement protocol — Database Darkly v2

How the eukaryote-wide reference tree and ASV placement are being built, in the
order the work was done. Parameters and counts are the ones actually used.
Companion files: `README.md` (how to run the pipeline), `config.sh` (all paths and
thresholds), `force-references.tsv` (references added by hand).

**Status on 2026-11-08:** the constrained rerun tree (job 20421447, 4,246 references,
179 forced) finished on 2026-11-08 and was reviewed against the first tree (step 6).
It satisfies the backbone constraint and recovers most free groups. After review,
Rhodophyta was added to the constraint and one misplaced forced reference was dropped,
so steps 02–04 must be rerun again (step 6, decisions). ASV placement (step 7) has not
been run.

**Status on 2026-11-18:** the third tree (5 constrained searches + 1 unconstrained,
4,245 references) is finished and reviewed (step 6). Search 1 was chosen, and
*Bulbochaete* (`EF616484.1.1801_U`) was pruned from it with `04c-prune-references.R`,
leaving 4,244 references. Step 05 is ready to run on the pruned tree.

**Status on 2026-11-21:** we built a reference tree of about 4,245 PR2 18S sequences,
including 178 forced references, for placing hard-to-classify deep-sea ASVs. To make
the tree reliable, we kept a supergroup backbone constraint (with Rhodophyta added),
ran five constrained searches plus one unconstrained, chose search 1 as the best tree,
and pruned the wandering *Bulbochaete* reference. An AU test showed that searches 1–4
fit the data about equally well, so the ASVs are now being placed on all four trees
(05a job 20640338, 05b array job 20640339) to check that each ASV's assignment holds
across them.

Job logs are written to `logs/`.

## 1. Approach

The 27,559 deep-sea ASVs (median 381 bp, V4-like) are too short to resolve deep
relationships in a tree of their own. A reference tree is therefore built from
near-full-length PR2 18S sequences, and the ASVs are placed on it with its topology
fixed. The reference set spans all eukaryotes and deliberately retains deeply
branching lineages.

| input | source |
|---|---|
| ASVs | `ref-seqs-deepsea-DB_052025.fasta` (27,559 sequences) |
| Reference sequences and taxonomy | PR2 5.1.1, whole database, 240,201 sequences |
| Non-eukaryote screen | SILVA 138 99% |

All jobs run on the TAMU HPRC Grace cluster. Outputs are in
`/scratch/group/hu-lab/deepsea-18S-merged-outputs/phylo-placement/`.

## 2. Software and database export

Tools are in a conda environment created from `environment.yml` (`00-setup-env.sh`,
module `Anaconda3/2026.07-1`), with versions recorded in
`phylo-placement/conda-env-versions.yml`.

| tool | version | used for |
|---|---|---|
| QIIME 2 | 2024.10-Amplicon (module) | exporting `.qza` files |
| SeqKit | 2.14.0 | sequence handling |
| VSEARCH | 2.32.0 | clustering, SILVA screen |
| MAFFT | 7.526 | reference alignment, adding ASVs |
| trimAl | 1.5.1 | column trimming |
| IQ-TREE | 2.4.0 | reference tree |
| RAxML-NG | 2.0.4 | model fit on the fixed tree |
| EPA-ng | 0.3.8 | placement |
| gappa | 0.9.0 | placement summaries and taxonomy |

`01-export-databases.slurm` exported the PR2 sequences and the SILVA sequences and
taxonomy to FASTA and TSV. The exported PR2 file holds all 240,201 sequences. PR2
taxonomy comes from the existing `pr2-tax_5.1.1.tsv`.

## 3. End-to-end test

`smoke-test.slurm` ran the real step scripts on a random sample (0.2% of PR2, 1% of
ASVs, seed 11) before the full run (job 20360633). All steps completed: 147
references, 271 ASVs placed, and 5 ASVs flagged as non-eukaryote. The tree took about
17 minutes on 24 threads, and the best-fit model was GTR+F+R7. UFBoot did not converge
on this small tree.

The test also showed that `gappa examine assign` exits 0 with no warning when the
root outgroup is split, so outgroup monophyly must be checked by hand (step 7).

This test used MAFFT `--auto`. The FFT-NS-i setting from step 5 was not part of it.

## 4. Reference selection

`02-select-references.slurm` with `select-references.awk`:

| stage | rule | sequences left |
|---|---|---|
| PR2 5.1.1 | all | 240,201 |
| Nuclear eukaryotes | taxonomy begins `Eukaryota;`, which excludes organellar entries | 223,210 |
| Length and quality | 1,200–3,000 bp, at most 1% non-ACGT | 133,691 |
| Clustering | `vsearch --cluster_fast`, 97% identity, plus strand | 24,000 |
| Taxonomic caps | see below, longest sequences kept first | 4,067 |
| Forced references | see below | **4,115** |

| group | kept |
|---|---|
| named protist genus | 1 per genus |
| unnamed genus (`*_X`), to retain environmental clades | up to 5 per genus |
| Metazoa, Fungi, Streptophyta | 1 per family |

### Retaining deeply branching lineages

`check-lost-lineages.sh` compared the 4,067 selected references with PR2 and listed
every lineage left with no reference (`lost-lineages.tsv`): 170 lineages. Foraminifera
was the largest group, with 36 lineages and 3,324 sequences that were too long or
partial. Malawimonadidae was missing entirely because its only PR2 sequence is 3,998
bp.

48 sequences were chosen by hand from this report and added regardless of the filters,
each listed with its reason in `force-references.tsv`:

| reason | n | what it restores |
|---|---|---|
| `over_max_length` | 16 | lineages with no sequence short enough to pass, including deep-sea Foraminifera and Malawimonadidae |
| `absorbed_or_capped` | 18 | class and order lineages lost to clustering or a cap |
| `short_deep_lineage` | 14 | deep lineages known only from partial sequences; these carry less signal |

The rerun (job 20361336) added all 48. The final set has 804–4,863 bp sequences (median
1,776 bp) and represents 34 divisions, from Alveolata (1,272 references) to single
references for Hemimastigophora, Malawimonadidae, Rhodelphidia and Cryptista_X.

The other 122 lost lineages, for example nine Dino-Group-II clades, OLIGO3 and short
Foraminifera, were at first left out. After the first tree (step 6), all of them were
added on 2026-11-04, so every lineage in `lost-lineages.tsv` now has a forced
reference. One sequence was taken from each lineage's row in `lost-lineages.tsv`:

| case | n | sequence used | reason |
|---|---|---|---|
| sequences passed the filters but were clustered away or capped | 51 family | longest passing sequence | `absorbed_or_capped` |
| no sequence passed, all under 1,200 bp | 12 order, 59 family | longest sequence (526–1,199 bp) | `short_deep_lineage` |

Six of these are under 800 bp: Euglenophyceae_X (637 bp), Gregarinomorphea_X_GRE2
(562), OLIGO10 (730), PHYLL_3 (553), Suessiales_X (526) and Nassellaria_4 (591).
After trimming they will carry little signal, and their positions need checking in
the rerun tree. The 51 `absorbed_or_capped` additions are each at least 97% identical
to a reference already in the set, so they restore the lineage label more than new
sequence diversity.

The 2026-11-05 rerun of step 02 with these 170 forced references still left 9 families
without a reference. These were not new losses. `check-lost-lineages.sh` reports only
the highest rank lost, so before three orders (Textulariida, Syracosphaerales and
Zygodiscales) were restored by single forced references, their other families were
hidden. They were forced by the same rule (3 of the Textulariida sequences are
3,119–3,475 bp, so `over_max_length`), giving 179 forced references. Family is the
lowest rank checked, so this cannot recur. The next rerun of step 02 should report
4,246 references (4,115 + 131), and `check-lost-lineages.sh` should report none.

## 5. Alignment and trimming

`03-align-trim.slurm` aligns the references with MAFFT, then removes columns with
sequence in fewer than 10% of references (`trimal -gt 0.1`). `check-alignment.slurm`
then reports gaps and the fraction of each reference and of a sample of about 300 ASVs
that survives trimming.

**First alignment, FFT-NS-2 (job 20361354).** `mafft --auto` chose this fast strategy
because of the number of sequences. The alignment is kept in
`03-alignment/fft-ns-2/`.

| measure | result |
|---|---|
| Columns, before and after trimming | 62,570 (97.1% gaps) to 2,277 (27.9% gaps) |
| Reference bases kept, median | 98.1% (5th percentile 66%, minimum 26.1%) |
| References with under 50% kept | 55 |
| References with under 1,000 bases kept | 68: 37 Foraminifera, 11 forced short sequences, 20 others |
| ASV bases kept, median | 373 bases, 98.7% |
| ASV bases kept, minimum | 251 bases, 76.9% |

Most of the 30 references that lost the largest fraction are Foraminifera. They include
both very long sequences (for example 4,863 bp, 35.9% kept) and sequences of about
1,300 bp that lost more than half their bases, so length alone does not explain the
loss. Because few references fell below 1,000 bases, step 4 was not changed.

V4 survives trimming well, and every sampled ASV exceeds the 150-base minimum used in
step 7, so `TRIM_GT=0.1` was kept. This shows that ASV bases land in retained columns,
not that they are aligned correctly within V4's hypervariable regions.

**Second alignment, FFT-NS-i (job 20361432, checked in job 20367299).** The references
were realigned with `mafft --retree 2 --maxiterate 2` to refine the fast alignment. The
same 300 sampled ASVs were checked.

| measure | FFT-NS-2 | FFT-NS-i |
|---|---|---|
| Columns before trimming | 62,570 | 62,974 |
| Columns after trimming | 2,277 | 2,269 |
| Gaps after trimming | 27.9% | 27.9% |
| Reference bases kept, median | 98.1% | 98.1% |
| Reference bases kept, 5th percentile | 66.0% | 65.2% |
| Reference bases kept, minimum | 26.1% | 25.0% |
| References with under 50% kept | 55 | 72 |
| References with under 1,000 bases kept | 68 | 70 |
| ASV bases kept, median | 98.7% | 98.7% |
| ASV bases kept, 5th percentile | 90.4% | 91.2% |
| ASV bases kept, minimum | 76.9% | 68.9% |
| Sampled ASVs under 150 bases kept | 0 | 0 |

The FFT-NS-i alignment was chosen for the tree. It met the criteria set beforehand:
trimmed gaps and column count were the same or lower, and reference and ASV coverage
were similar.

The one clear difference is in Foraminifera. The 14 forced Foraminifera lost 7.8–11.6%
more bases under FFT-NS-i (mean 9.6%), while the other 34 forced references changed by
less than 1%. These logs cannot show which alignment places those bases correctly.

**Rerun with 179 forced references (step 02 job 20407183, step 03 job 20407384).**
Step 02 added all 179 forced references, giving 4,246 references (526–4,863 bp,
median 1,775), and `check-lost-lineages.sh` then reported no lost lineages. The FFT-NS-i
alignment had 65,417 columns, trimmed to 2,243 (27.4% gaps).

| forced references | n | bases kept after trimming |
|---|---|---|
| all | 179 | 443–1,798 (median 1,104; median 97.9% of the sequence) |
| over 3,000 bp (`over_max_length`, mostly Foraminifera) | 19 | 1,579–1,784 (37–58% lost, mostly Foraminifera insertions) |
| short Foraminifera keeping under 60% | 18 | 566–640 (50–60% kept) |
| lowest | 1 | Euglenophyceae_X `KC440730.1.637_U`, 443 of 637 bp |

`check-alignment.slurm` on this alignment (job 20421398):

| measure | 4,115 references (job 20367299) | 4,246 references (job 20421398) |
|---|---|---|
| Reference bases kept, median | 98.1% | 98.0% |
| Reference bases kept, 5th percentile | 65.2% | 64.4% |
| Reference bases kept, minimum | 25.0% | 36.4% |
| References with under 50% kept | 72 | 42 |
| References with under 1,000 bases kept | 70 | 113 (62 Foraminifera) |
| ASV bases kept, median | 98.7% | 99.0% |
| ASV bases kept, 5th / minimum | 91.2% / 68.9% | 89.1% / 71.4% |
| Sampled ASVs under 150 bases kept | 0 | 0 |

The rise in references under 1,000 bases comes from the 90 forced references that
were under 1,200 bp to begin with.

`check-alignment.slurm` (job 20421398) on the rerun alignment:

| measure | first FFT-NS-i (4,115) | rerun (4,246) |
|---|---|---|
| Columns after trimming, gaps | 2,269, 27.9% | 2,243, 27.4% |
| Reference bases kept, median | 98.1% | 98.0% |
| Reference bases kept, 5th percentile | 65.2% | 64.4% |
| Reference bases kept, minimum | 25.0% | 36.4% |
| References with under 50% kept | 72 | 42 |
| References with under 1,000 bases kept | 70 | 113 (62 Foraminifera) |
| ASV bases kept, median | 98.7% | 99.0% |
| ASV bases kept, 5th percentile | 91.2% | 89.1% |
| ASV bases kept, minimum | 68.9% | 71.4% |
| Sampled ASVs under 150 bases kept | 0 | 0 |

The increase in references under 1,000 bases comes from the short forced references.
ASV coverage is unchanged, so the tree (step 04) went ahead on this alignment.

**Third alignment, for the multi-seed trees (step 02 job 20437164, step 03 job 20452011,
checked in job 20452012).** Same as the rerun except `HM103458.1.1000_U` was dropped
(178 forced references, 4,245 in total). FFT-NS-i took 15.5 h and peaked at 77 GB of memory.

| measure | rerun (4,246, job 20421398) | third (4,245, job 20452012) |
|---|---|---|
| Columns before trimming | 65,417 | 64,510 |
| Columns after trimming, gaps | 2,243, 27.4% | 2,206, 26.5% |
| Reference bases kept, median | 98.0% | 98.1% |
| Reference bases kept, 5th percentile | 64.4% | 64.2% |
| Reference bases kept, minimum | 36.4% | 24.1% |
| References with under 50% kept | 42 | 46 |
| References with under 1,000 bases kept | 113 (62 Foraminifera) | 123 (62 Foraminifera) |
| ASV bases kept, median | 99.0% | 98.7% |
| ASV bases kept, 5th percentile | 89.1% | 88.2% |
| ASV bases kept, minimum | 71.4% | 71.7% |
| Sampled ASVs under 150 bases kept | 0 | 0 |

Forced references changed little: all 178 are present, with a mean change of −4.6 bases
from the rerun. The largest losses were in long Foraminifera (`FR821694.1.3331_U` −62,
`HE965431.1.4863_U` −58, `DQ440527.1.3473_U` −50), all of which keep over 1,500 bases.
`KC440730.1.637_U` is still the only one under 500 (438 bases).

The new minimum is *Oocystis lacustris* `KJ522681.1.2893_U` (Chlorophyta, not forced),
which dropped from 1,080 bases kept (37%) to 697 (24%), even though only one sequence
was removed from the input. The cause is not known; the sequence is 2,893 bp, probably
intron-containing. It should be checked for a long branch in the new trees. ASV coverage is unchanged, so step 04 went
ahead on this alignment (array job 20466180, then 04b job 20466186 after it succeeds).

## 6. Reference tree

For the first two trees, `04-reference-tree.slurm` ran IQ-TREE on `03-alignment/reference-trimmed.fasta` (replaced after the second tree; see decisions below):

```
iqtree2 -m MFP -mset GTR -mfreq F -mrate G,R -B 1000 -alrt 1000 -T 24 --mem 320G --seed 20261101
```

The job limit is 7 days. If it times out, resubmitting resumes from the checkpoint.

The tree is reviewed before placement for long branches (especially Foraminifera
and Euglenozoa), bootstrap convergence, recovery of major groups, and monophyly of
Amorphea (Obazoa + Amoebozoa).

**First tree (job 20367329, 4,115 references; superseded by the rerun).** It finished
in 28 hours. Output files are copied locally to `fromhprc/`.

| measure | result |
|---|---|
| Alignment | 2,269 columns, 2,268 parsimony-informative, 0 constant |
| Best-fit model (BIC) | GTR+F+R10 (AICc chose GTR+F+G4) |
| Log-likelihood | −1,581,984.45 |
| Total tree length | 602.9 (28.0% internal) |
| UFBoot convergence | not reached after 1,001 iterations; split correlation 0.937, 0.922, 0.911 (needs 0.99) |
| Nodes with SH-aLRT ≥ 80 / UFBoot ≥ 95 / both | 71.2% / 66.2% / 55.5% |
| References failing the composition test | 971 (p < 0.05) |
| References over 50% gaps | 128 |
| Identical references | `KM020045.1.2160_R` and `KM020045.1.2160_G` |

UFBoot non-convergence does not affect placement, because step 7 uses only the ML tree
and refits GTR+G4+F on it. It does affect any support values reported for the tree.

Terminal branches have a median length of 0.053 substitutions per site. 233 are longer
than 0.339 (Q3 + 3 IQR). The longest include fast-evolving lineages: the myxomycete
*Reticularia lycoperdon* (`JX481311.1.1276_G`, 4.97), *Bulbochaete* (3.07), *Creneis*
(2.78), *Netzelia* (2.19) and the metchnikovellid *Amphiacantha* (1.79). Of the 48
forced references, only the Kickxellomycotina reference (`KF848917.1.3736_U`, 1.20) is
among them. The forced short references have median terminal branches of 0.14.

Major groups were checked against `02-references/reference-taxonomy.tsv` (from the
first step 02 run). For each group, the clade that best matched it was found
(fewest group members outside plus fewest intruders inside).

**Amorphea is not monophyletic.** It splits into 66 clades containing only Amorphea
(31 of them single references). The largest, 232 references of Fungi,
Choanoflagellata and Ichthyosporea, has 100/100 support. Metazoa are scattered in
several clades, and Amoebozoa is split, with 146 of its 196 references outside its best
clade. Rooting `gappa examine assign` on Amorphea, as step 05 does now, would
therefore root on an arbitrary point.

Other groups that 18S alone is known to resolve poorly were also split:

| group | n | members outside the best clade | main cause |
|---|---|---|---|
| Rhizaria | 570 | 125 | Foraminifera and Polycystinea (Retaria) |
| Alveolata | 1,272 | 42 | Gregarinomorphea (31) |
| Discoba | 186 | 54 | Heterolobosea (40) |
| Metamonada | 122 | 43 | Fornicata, Preaxostyla |
| Stramenopiles | 669 | 4 | — |
| Chlorophyta | 297 | 2 | — |

Cryptophyta, Picozoa, Telonemia, Kathablepharidacea and Glaucophyta were monophyletic.

44 of the 48 forced references sit next to members of their own division. The other
four are Malawimonadidae (next to Breviatea, Rigifilida and Hemimastigophora, all
orphan lineages), Kickxellomycotina `KF848917.1.3736_U` (a long branch among Discoba
and Amoebozoa, misplaced), a short Ancyromonadida reference (next to Discosea) and a
short Breviatea reference (next to Opisthokonta, still within Obazoa).

**Decision (2026-11-04): constrain the backbone in the rerun.** 18S alone cannot
resolve the deepest splits, and long branches pull fast-evolving groups together. The
rerun therefore gives IQ-TREE a constraint tree (`-g constraint.tree`), written in step
04 from `reference-taxonomy.tsv` by `make-constraint.awk`. It enforces only groups with
strong phylogenomic support:

- Amorphea (Obazoa + Amoebozoa), and within it Opisthokonta (with Metazoa and Fungi
  each enforced) and Amoebozoa
- Rhizaria, Alveolata, Stramenopiles and Discoba

All relationships inside these groups, and the position of every other reference
(Archaeplastida, Haptista, Cryptista, Metamonada, the orphan lineages and others), are
left to the data. On the first run's taxonomy, the constraint covers 3,291 of the 4,115
references and leaves 824 free. Constraining makes rooting on Amorphea in step 05 valid.
The deep backbone comes from the constraint, not from 18S, and the methods must say so.

Before the rerun, the first tree's outputs must be moved out of `04-tree/` (for example
to `04-tree/run1-unconstrained/`), because IQ-TREE will not start over a finished run.
Step 04 now stops with a message if it finds one. The first tree is in
`04-tree/run1-unconstrained/`.

**Second tree, constrained (job 20421447, 4,246 references; current).** It started
2026-11-06 and finished 2026-11-08 in 41 hours. The constraint
(`04-tree/constraint.tree`) covered 3,413 references and left 833 free.

Both trees were reviewed with the same script, which first reproduced every first-tree
number above (support, branch lengths, group splits, forced-reference neighbours).
Groups were checked against the current `reference-taxonomy.tsv`.

| measure | first tree (unconstrained) | second tree (constrained) |
|---|---|---|
| References / columns | 4,115 / 2,269 | 4,246 / 2,243 |
| Best-fit model (BIC) | GTR+F+R10 | GTR+F+R10 |
| Log-likelihood | −1,581,984.45 | −1,621,964.75 |
| Total tree length | 602.9 (28.0% internal) | 610.4 (28.0% internal) |
| UFBoot convergence | not reached; last correlations 0.937, 0.922, 0.911 | not reached; last correlations 0.908, 0.914, 0.931 |
| Nodes with SH-aLRT ≥ 80 / UFBoot ≥ 95 / both | 71.2% / 66.2% / 55.5% | 72.4% / 69.7% / 58.8% |
| References failing the composition test | 971 | 1,027 |
| References over 50% gaps | 128 | 184 |
| Terminal branches, median | 0.053 | 0.052 |
| Terminal branches over Q3 + 3 IQR | 233 (> 0.339) | 252 (> 0.329) |

The two log-likelihoods are not comparable, because the alignments differ (131 more
references, 26 fewer columns). The difference therefore does not show what the
constraint costs (open items).

*The constraint held.* All 9 enforced groups are clades in the ML tree. Their 100/100
support is set by the constraint, not measured: IQ-TREE warned 9 times that a branch
whose both NNIs violate the constraint shows 100% SH-aLRT. These are the only 9 such
branches, so the support rates above barely change without them. Several enforced stems
have length near zero (Amorphea, Alveolata, Rhizaria and Metazoa 0.000, Fungi 0.001,
Amoebozoa 0.006), so the data give these groups almost no length of their own. Rooting
`gappa examine assign` on Amorphea is now valid, because Amorphea is a clade by
construction.

*Groups inside the constraint* (members outside the best clade / intruders inside it):

| group | n (second tree) | first tree | second tree |
|---|---|---|---|
| Foraminifera | 102 | 0 / 0 | 0 / 0 |
| Heterolobosea | 42 | 15 / 0 | 0 / 0 |
| Euglenozoa | 133 | 0 / 3 | 0 / 0 |
| Gregarinomorphea | 98 | 55 / 3 | 21 / 17 |
| Apicomplexa | 215 | 66 / 1 | 18 / 5 |
| Radiolaria | 188 | 38 / 4 | 43 / 0 |
| Evosea | 110 | 60 / 0 | 58 / 0 |
| Discosea | 46 | 33 / 1 | 18 / 9 (Evosea) |
| Bigyra | 184 | 88 / 2 | 92 / 2 |

*Free groups.* Metamonada improved (43 outside in the first tree, now 0 outside),
except that 7 of the 8 Cyanidiales red algae and *Paravannella* (`KF895375.1.2066_U`,
`Eukaryota_XX`) now sit inside it. Cyanidiales are fast-evolving extremophiles, and
`FN546176.1.1551_U` (1.42) sits next to Fornicata, so this is most likely long-branch
attraction. Discoba and Metamonada do not form Excavata, which phylogenomics does not
support either.

| group | n | first tree | second tree |
|---|---|---|---|
| Metamonada | 122 | 43 / 1 | 0 / 8 (7 Cyanidiales, *Paravannella*) |
| Archaeplastida | 567 | 255 / 3 | 9 / 141 (see below) |
| Chlorophyta | 299 | 2 / 3 | 2 / 2 |
| Rhodophyta | 235 | 8 / 0 | 7 / 0 (the Cyanidiales) |
| Haptista | 73 | 24 / 0 | 1 / 0 |
| Haptophyta | 50 | 1 / 0 | 0 / 0 |
| Cryptista | 37 | 1 / 0 | 1 / 0 |
| Cryptophyta, Kathablepharidacea, Picozoa, Telonemia, Glaucophyta | | monophyletic | monophyletic |

The best Archaeplastida clade also holds Haptista, Cryptista, Telonemia, Provora and the
CRuMs, so the free groups gather in one "Archaeplastida + Haptista + Cryptista"
assemblage rather than inside Amorphea or TSAR. Within it, Rhodelphidia is sister to the
red algae, as expected, and Provora is sister to Telonemia. Two Chlorophyta are
misplaced: *Bulbochaete* (`EF616484.1.1801_U`, branch 1.65) on its own branch next to
TSAR, and a Nephroselmidaceae (`GU825178.1.1416_U`) next to Rhizaria.

*Forced references.* 177 of 179 sit next to members of their own division (44 of 48 in
the first tree). The six under 800 bp all sit within their own division, on terminal
branches of 0.00–0.15. The 90 forced references under 1,200 bp have median terminal
branches of 0.058, close to the tree median. The two exceptions:

- Malawimonadidae (`PP680531.1.3998_U`) is now sister to Metamonada (with the
  Cyanidiales), supported 90.8 / 44. Some phylogenomic analyses place malawimonads
  near Metamonada, so this is plausible but weakly supported.
- The short Ancyromonadida reference (`HM103458.1.1000_U`, 1,000 bp) sits alone at
  the base of Stramenopiles + Rhizaria with 0 / 48 support. The other 7 Ancyromonadida
  group with Mantamonadidea. It is misplaced and is a candidate for removal.

10 forced references are among the long branches (1 in the first tree), most of them
short sequences at 0.33–0.90. The longest are a forced short Foraminifera,
*Turborotalita* (`AY453127.1.1196_U`, 1.74), and the Kickxellomycotina reference
(`KF848917.1.3736_U`, 1.30), which the Fungi constraint now keeps in place.

*Foraminifera.* They are monophyletic, with median terminal branches the same as the
rest of the tree (0.051 against 0.052; 0.050 for the 43 forced). The extra bases they
lost to trimming did not lengthen terminal branches. Their stem branch is long, however
(1.00 substitutions per site, 100 / 100), which can attract ASVs that are poorly
aligned or long-branched.

*Long branches.* The longest are still fast-evolving lineages: *Reticularia*
(`JX481311.1.1276_G`, 4.60), *Creneis* (3.25), a Trebouxiophyceae (`EF526893.1.1778_U`,
1.93), *Neozygites* (1.83) and *Turborotalita* (1.74).

**Decisions (2026-11-08) after the second tree.**

- *Rhodophyta added to the constraint.* The Cyanidiales inside Metamonada were judged
  long-branch attraction, and red algal monophyly, Cyanidiophyceae included, has strong
  phylogenomic support. `make-constraint.awk` now enforces Rhodophyta (235 references)
  as one more group among the free references. Nothing else about Archaeplastida is
  enforced.
- *`HM103458.1.1000_U` removed from `force-references.tsv`* (178 forced). It was the only
  reference for Ancyromonadida_XXXX (Planomonadidae_XXXXX), and every PR2 sequence of
  that lineage is shorter, so no replacement exists. `check-lost-lineages.sh` will now
  report this one lineage, by design. Ancyromonadida stays represented by its other 7
  references, and ASVs from the lost lineage will place near them.

With both changes, the constraint covers 3,648 of 4,245 references and leaves 597 free.
Steps 02 → 03 → `check-alignment.slurm` → 04 must be rerun, and the second tree's
outputs moved to `04-tree/run2-constrained/` first.

- *Step 04 becomes several independent searches.* A single search did not reach the
  best tree. In both earlier trees the bootstrap consensus scored a higher
  log-likelihood than the ML tree (by 152 and 183 units), and the best tree was found
  late (iteration 999 of 1,001 in the first tree, 752 in the second). For placing
  difficult deep-sea ASVs, the topology matters more than bootstrap values, which
  EPA-ng does not use. `04-reference-tree.slurm` is now a Slurm array:

  | task | search |
  |---|---|
  | 1–5 | constrained, seeds 20261102–20261106 |
  | 6 | unconstrained, seed 20261107, for the AU test |

  ```
  iqtree2 [-g constraint.tree] -m GTR+F+R10 -nstop 500 -T 24 --seed <TREE_SEED + task>
  ```

  The model is fixed (BIC chose GTR+F+R10 in both earlier trees), so every search is
  scored under the same model. There are no UFBoot or SH-aLRT runs during the searches.
  Since IQ-TREE's default stop rule (100 iterations without improvement) would have
  ended both earlier searches too soon, `-nstop 500` is used instead. Each task asks for
  40 GB, since IQ-TREE needed about 3 GB.

  `04b-compare-trees.slurm` then:
  1. picks the constrained search with the highest log-likelihood and copies it to
     `04-tree/reference.treefile`, the tree step 05 places on;
  2. reports RF distances among the 5 constrained searches, to show how stable the
     topology is;
  3. runs an AU test of all 6 trees (`-z`, `-zb 10000 -au`), which measures what the
     constraint costs;
  4. computes SH-aLRT on the chosen tree without the constraint (`-te`, `-alrt 1000`),
     written to `reference-support.treefile`. These are the supports to report.

**Third tree (array job 20466180, 04b job 20551440, 4,245 references; current).**
The five constrained searches and the unconstrained one finished 2026-11-12 to
2026-11-16, and 04b finished 2026-11-16. They were reviewed on 2026-11-18 with
`compare-tree-versions.R` (tree 2, s1–s5, unconstrained; output in
`04-tree/compare/versions/`), plus a per-tip check of the problem references.

| search | log-likelihood | p-AU (against all 6) |
|---|---|---|
| 1 (chosen) | −1,596,523.43 | 4.7e-186 |
| 2 | −1,596,773.94 | 2.8e-07 |
| 3 | −1,596,813.24 | 6.3e-78 |
| 4 | −1,596,598.95 | 3.2e-45 |
| 5 | −1,597,006.12 | 2.4e-05 |
| 6 (unconstrained) | −1,594,503.41 | 1 |

*AU test.* The data reject every constrained tree compared with the unconstrained one,
which fits about 2,000 log-likelihood units better. The unconstrained tree, however,
recovers none of Opisthokonta, Alveolata, Stramenopiles, Rhizaria, Discoba or
Amoebozoa as a clade. 18S alone therefore favours a backbone that phylogenomics
rejects, and the constraint is kept. The methods must say that the enforced backbone
is significantly worse than the unconstrained tree on 18S alone. This AU test
included the unconstrained tree, so it does not show whether search 1 is
significantly better than searches 2–5.

*Stability.* Normalized RF among the constrained searches is 0.23–0.27 (raw
1,962–2,336 of 8,484). Against tree 2 it is 0.32–0.33 (pruned to shared references),
and against the unconstrained search 0.29. The searches still end on different
topologies, and searches 1 and 4 are only 76 units apart.

*Chosen tree (search 1).*

| check | result |
|---|---|
| Cyanidiales | all 8 inside Rhodophyta, as a basal grade (fixed by the Rhodophyta constraint) |
| Foraminifera | monophyletic; stem 0.27, down from 1.00 in tree 2; SH-aLRT 100 |
| Forced references | 177 of 178 next to their own division |
| Malawimonadidae (`PP680531.1.3998_U`) | sister to Mantamonadidea (2 references); sister to Metamonada in search 3 and next to Cryptophyta + Telonemia in search 5, so unstable |
| *Bulbochaete* (`EF616484.1.1801_U`, branch 1.65) | sister to Parabasalia, inside Metamonada; pruned (below) |
| Nephroselmidaceae (`GU825178.1.1416_U`), *Paravannella* (`KF895375.1.2066_U`) | next to Metamonada in searches 1, 3 and 5 |
| Metamonada | Preaxostyla and the `OR9958xx` Metamonada form a basal grade in every search (16 outside the best clean clade in searches 3 and 5); in search 1 *Bulbochaete* inside the group raises this to 44 outside, 2,135 intruders |
| Haptophyta, Cryptophyta, Telonemia, Picozoa | monophyletic, SH-aLRT 99.5–100; one centrohelid (`AF534711.1.1774_U`) is sister to Haptophyta, within Haptista |
| Chlorophyta | not monophyletic (stem SH-aLRT 0), because of *Bulbochaete* and Nephroselmidaceae |
| Unconstrained SH-aLRT | 71.1% of nodes ≥ 80, median 92.4 (tree 2: 72.4%) |
| Tree length / terminal median | 581.4 (28.2% internal) / 0.050 |
| Longest branches | unchanged: *Reticularia* (4.37), *Creneis* (3.25), *Netzelia* (2.09), *Squamamoeba* (1.65), *Kipferlia* (1.65) |

**Decision (2026-11-18): prune *Bulbochaete* instead of rerunning 02–04.**
`EF616484.1.1801_U` is not a forced reference. It sits somewhere different in every
tree (next to TSAR in tree 2, inside Metamonada in search 1, sister to Rhizaria in
search 5), and inside Metamonada it could pull ASVs from either group onto the wrong
branch. Removing it at step 02 would cost another 5-day array. It is removed from the
finished trees instead:

```
module load GCC/13.3.0 OpenMPI/5.0.3 R-bundle-CRAN/2024.11
Rscript 04c-prune-references.R
```

`04c-prune-references.R` reads the references to remove from `prune-references.tsv`
(ID, lineage, reason) and drops them with `ape::drop.tip`, which merges the two
branches left around each removed tip. It writes, next to each original (the
originals are not changed):

| output | used for |
|---|---|
| `04-tree/reference-pruned.treefile` | chosen tree (search 1), pruned; for viewing and reporting |
| `04-tree/reference-support-pruned.treefile` | unconstrained SH-aLRT, for reporting |
| `04-tree/search-N/reference-pruned.treefile` | each search; 05b places on searches 1–4 |
| `03-alignment/reference-trimmed-pruned.fasta` | reference alignment 05a adds ASVs to (`PLACE_REF_ALN` in `config.sh`) |

The script stops if a listed reference is missing from a tree or the alignment, and
checks that the pruned tree and alignment hold the same references (4,244 on
2026-11-18). The alignment must be pruned too: `epa-ng --split` would otherwise treat
*Bulbochaete* as a query. Step 05 refits branch lengths and the model on the pruned
tree (`raxml-ng --evaluate`). The remaining topology was inferred with *Bulbochaete*
present, so it is the search 1 ML tree minus one tip, not a new ML tree. ASVs of
Oedogoniales will place near the other Chlorophyceae. Rerun the script after any rerun of
04/04b; 05b stops if a search's `reference-pruned.treefile` is older than its
`reference.treefile`.

## 7. ASV placement

Since 2026-11-18 placement runs in two parts, because the ASVs are placed on four
trees (searches 1–4, the ones the AU test in 04d did not reject; step 6, open items).
The part that does not depend on the tree runs once.

`05a-prepare-asvs.slurm` (once):

1. Screen ASVs against SILVA with VSEARCH at 90% identity. An ASV is flagged as
   non-eukaryote only if none of its top hits is eukaryotic.
2. Orient ASVs to the references (`vsearch --orient`, a safeguard; all were already
   forward), then add them to the pruned trimmed alignment (`PLACE_REF_ALN`, from
   `04c-prune-references.R`) without changing its columns
   (`mafft --6merpair --keeplength --addfragments`).
3. Split references from queries (`epa-ng --split`) and drop ASVs with fewer than 150
   aligned bases.
4. Write `placement-taxonomy.tsv`, the taxonomy of exactly the references placed on
   (`reference-taxonomy.tsv` still lists the pruned references), and the Amorphea
   outgroup from it.

`05b-place-asvs.slurm` (Slurm array; task N places on
`04-tree/search-N/reference-pruned.treefile`, output in `05-placement/search-N/`):

5. Fit GTR+G4+F on the fixed tree with `raxml-ng --evaluate`.
6. Place ASVs with EPA-ng, using that model and `--rate-scalers off` (not `on`; see
   "EPA-ng per-rate scalers" below).
7. Summarize with `gappa examine graft`, `edpl` and `assign`, rooting on Amorphea.

```
sbatch 05a-prepare-asvs.slurm
sbatch --dependency=afterok:<05a job id> 05b-place-asvs.slurm   # array 1-4
```

Search 1 is the chosen tree and the one results are reported on. Searches 2–4 test
robustness: an ASV whose assignment is the same on all four is robust to the
uncertainty in the tree, and one whose assignment changes is flagged. If 04d is rerun
and a different set of searches survives, change `--array` in 05b.

`05c-flag-placements.R` (after 05b; R on a login node, about 30 s):

8. Flag each ASV on each tree: `artifact` if the ASV holds Illumina adapter
   sequence (Nextera or TruSeq), else `long_pendant` if its best placement has a
   pendant length > 1 substitution/site, else `ok`. Writes
   `search-N/placement-flags.tsv` and `placement-flags-all.tsv` (all trees side by
   side, `ok_all` = ok on every tree).

`05d-compare-assignments.R` (after 05c; R on a login node, about 30 s):

9. Compare each ok_all ASV's label across searches 1–4. The **robust label** is the
   set of ranks all four trees agree on, and it is the label to report. Also writes
   robustness by group and by pendant length, supergroup moves, edge pile-ups and
   the watched edges, in `05-placement/compare/` (full list in the script header).

```
module load GCC/13.3.0 OpenMPI/5.0.3 R-bundle-CRAN/2024.11
Rscript 05c-flag-placements.R
Rscript 05d-compare-assignments.R
```

### Placement runs

| run | jobs | references | EPA-ng scalers | kept in |
|---|---|---|---|---|
| 1 | 05a 20640338, 05b 20640339 | 4,244 (*Bulbochaete* pruned) | on (wrong) | deleted 2026-11-28 |
| 2 | 05a 20658768, 05b 20658769 | 4,242 (+ 2 Amoebozoa pruned) | on (wrong) | deleted 2026-11-28 |
| 3 | 05a 20659238, 05b 20659239 | 4,242 | off | `05-placement-run3-pruned/` |
| 4 | 05a 20704769, 05b 20704771 | 4,244 (2 Amoebozoa restored) | off | `05-placement/` (final) |

Runs 1 and 2 placed ASVs wrongly. Placement results below come from run 3 unless marked
run 4. Run 4 is the final placement (accepted 2026-11-28). The ASV-level findings (adapters, SILVA) do not depend on
placement and hold for all runs.

### ASV input (all runs)

All 05a jobs completed in about 4.5 min. Of 27,559 ASVs, 671 were removed as
non-eukaryote, leaving 26,888. None had fewer than 150 aligned bases (minimum 217,
median 373), so all 26,888 were placed.

- **Adapter read-through.** 1,097 ASVs contain Nextera or TruSeq adapter sequence,
  often with long poly-G/poly-C runs (for example, a 472-base "ASV" that is mostly
  adapter and homopolymer around a short 18S piece). Some report "100% identity" to
  SILVA or to a reference, but over 1–2 aligned columns, so those hits mean nothing.
  The adapters should have been trimmed upstream, in the ASV pipeline. Homopolymer
  runs as a separate rule add nothing (2 ASVs without adapter, both place well).
- **SILVA plant hits are not plants.** 5,718 ASVs best-hit two SILVA plant assembly
  records, `GETW01000685.17.1581` (*Euphorbia*, TSA) and
  `MKYQ01000782.1462540.1464118` (*Citrus*, WGS), at 90–96%. Against the PR2
  references these ASVs match choanoflagellates, fungi, Discosea, ciliates and
  others. Those two SILVA records are likely contaminated, so the SILVA best-hit
  taxonomy in `silva-best-hit.tsv` is not reliable for them. The screen only drops
  non-eukaryotes, so this did not change which ASVs were placed.
- Orientation (run 3): `vsearch --orient` found 26,223 ASVs forward, 0 reverse and
  665 undetermined. Orientation was never a problem.

### EPA-ng per-rate scalers (found 2026-11-23)

Pruning two references (run 2) changed far more than it should have: among ASVs
whose alignment row was identical in runs 1 and 2, only 60% kept the same search-1
label. Tests on a compute node (search 1 tree, run-2 inputs, EPA-ng 0.3.8) showed:

- With `--rate-scalers on`, the same ASV went to different edges depending on which
  other queries were placed with it (alone, in a batch of 206, or in the full 26,888).
  EPA-ng was deterministic for a given batch.
- With `--rate-scalers on --no-heur`, 205 of 206 queries went to the same short
  internal edge with LWR 1.0. That is not a possible likelihood result.
- Ground truth: 135 ASVs ≥ 99.5% identical to a single reference over ≥ 300 bases.
  Share placed on that reference's own terminal edge:

  | run | correct edge |
  |---|---|
  | run 1, search 1 (scalers on) | 58/135 (43%) |
  | run 2, search 1 (scalers on) | 60/135 (44%) |
  | test batch, scalers off | 113/135 (84%) |
  | test batch, scalers off, `--no-heur` | 113/135 (84%) |
  | run 3, searches 1 / 2 / 3 / 4 | 113 / 106 / 111 / 105 |

With scalers off, the heuristic and exhaustive searches agree, and the full run
gives the same answers as the small test batch, so placement no longer depends on
the batch. EPA-ng still uses per-site scaling, so underflow is still handled.
raxml-ng enables per-rate scalers by itself for the model fit; that is a separate
implementation and its log-likelihoods are unaffected. The test files are in
`/scratch/user/skhu/epa-batch-test/`.

Consequence: the long-pendant counts, Amoebozoa pile-up, sink references and
across-tree numbers recorded from run 1 on 2026-11-23 were artifacts of this bug, and
have been replaced below. The two Amoebozoa references pruned in run 2
(`EU446346.1.1543_U`, `JN638031.1.2085_U`) were chosen from run-1 placements, so the
evidence for pruning them is void (open items).

### Results, run 3

05c:

| search | artifact | long_pendant | ok |
|---|---|---|---|
| 1 | 1,097 | 713 | 25,078 |
| 2 | 1,097 | 739 | 25,052 |
| 3 | 1,097 | 662 | 25,129 |
| 4 | 1,097 | 702 | 25,089 |

24,973 ASVs are ok on all four trees. Search-1 supergroups (all ASVs, flagged
included): TSAR 19,176, Obazoa 3,020, Amoebozoa 1,862 (372 long_pendant), Haptista
1,048, Archaeplastida 604, Excavata 533, Eukaryota only 365, Cryptista 155.

05d: 83.0% of ok_all ASVs keep every rank of their search-1 label on all four trees.
Agreement on all four trees by depth: 95.9% (supergroup), 95.0%, 88.2%, 81.8%, 78.1%
(depth 6). By pendant length (search 1):

| pendant | ASVs | same supergroup | same at depth 4 | same at depth 6 |
|---|---|---|---|---|
| ≤ 0.05 | 10,089 | 100% | 96.2% | 88.5% |
| 0.05–0.1 | 3,118 | 99.8% | 94.2% | 86.4% |
| 0.1–0.25 | 6,051 | 98.0% | 89.7% | 78.9% |
| 0.25–0.5 | 4,231 | 89.4% | 75.5% | 59.2% |
| 0.5–0.75 | 1,112 | 70.6% | 51.5% | 41.5% |
| 0.75–1 | 372 | 68.3% | 48.9% | 41.1% |

By group at supergroup level: TSAR 98.8–99.0%, Haptophyta 99.8%, Opisthokonta
92.2%, Apusomonada 94.3%, Tubulinea 91.3%, Chlorophyta 90.2%. Less robust:
Discosea 71.6%, Metamonada 77.7%, Rhodophyta 49.7%, "Eukaryota only" 34.8%.

Edge pile-ups are now the same references on all four trees: MAST-3I (280 ASVs),
Dino-Group-III, *Chrysochromulina parva*, *Anaeramoeba flamelloides* (about 200–250
each). These are short tips of lineages common in deep-sea samples, not long-branch
sinks.

Watched edges: Foraminifera stem 0–3 ASVs (monophyletic on all four trees);
Nephroselmidaceae 4–6; Malawimonadidae 8–13; *Paravannella* 14–32. No pile-up.

### Results, run 4 (EU446346 and JN638031 restored, 4,244 references)

05c, 05d and `score.py` run 2026-11-28. Run 3 values in brackets.

| search | long_pendant | ok | ground truth (correct edge of 135) |
|---|---|---|---|
| 1 | 815 [713] | 24,976 [25,078] | 113 [113] |
| 2 | 814 [739] | 24,977 [25,052] | 106 [106] |
| 3 | 766 [662] | 25,025 [25,129] | 111 [111] |
| 4 | 780 [702] | 25,011 [25,089] | 105 [105] |

ok on all four trees: 24,906 [24,973]. 05d: 83.6% [83.0%] of ok_all ASVs fully robust;
agreement by depth 95.8%, 94.8%, 88.0%, 81.8%, 78.0% [95.9, 95.0, 88.2, 81.8, 78.1].
Ground truth is identical to run 3.

ASVs whose best placement is on a restored reference's terminal edge (all ASVs):

| search | EU446346 | JN638031 |
|---|---|---|
| 1 | 20 (median pendant 0.48) | 23 (1.03) |
| 2 | 4 (0.73) | 30 (0.81) |
| 3 | 24 (1.09) | 54 (0.83) |
| 4 | 12 (0.47) | 37 (0.90) |

The two references draw 4–54 ASVs each, mostly at long pendants, and the counts change
between searches as the references move. Restoring them adds about 100 long_pendant
ASVs per search and leaves the robust-label results almost unchanged.

## Corrections made along the way

Only the last one (EPA-ng scalers) affected outputs.

| problem | fix |
|---|---|
| Trailing `;` in the PR2 taxonomy would have rejected every sequence for having 10 ranks | Stripped in step 4; caught before running |
| IQ-TREE version was not pinned | Pinned to `iqtree=2` |
| `.bestModel` file is not the input EPA-ng expects | Passed as a model string |
| `rmdir` stopped the export job on QIIME's non-empty `tmp` folder after files had moved | Replaced with `rm -rf`; rerun not needed, count confirmed at 240,201 |
| `check-alignment.slurm` crashed from `head` under `pipefail` | Replaced with an `awk` limit |
| `seqkit grep` rewrapped sequences at 60 columns, giving a false ASV coverage result (n = 11,400) | Added `-w 0` and recomputed the result |
| EPA-ng `--rate-scalers on` placed ASVs wrongly (43% correct on a ground-truth set; results depended on the query batch) | `--rate-scalers off` (84% correct); placement rerun as run 3 (step 7). This one **did** affect outputs: runs 1–2 are invalid |

## Open items

- Done 2026-11-08: reran 02 → `check-lost-lineages.sh` → 03 → `check-alignment.slurm`
  → 04 with 179 forced references and the constraint, and checked Foraminifera and the
  free groups (step 6).
- Done 2026-11-08: Rhodophyta constrained, `HM103458.1.1000_U` dropped, and step 04
  changed to 5 constrained searches plus 1 unconstrained, followed by
  `04b-compare-trees.slurm` (step 6, decisions).
- Done 2026-11-08/09: second tree moved to `04-tree/run2-constrained/` (with a copy of
  its alignment), 02 rerun (job 20437164: 4,245 references; constraint 3,648, free 597),
  `check-lost-lineages.sh` reports only Ancyromonadida_XXXX, as expected.
- Done 2026-11-10: 03 (job 20452011) → `check-alignment.slurm` (job 20452012) reviewed
  (section 5, third alignment).
- Done 2026-11-16: 04 array job 20466180 and 04b job 20551440 (search 1 chosen).
- Done 2026-11-18: third tree reviewed (Cyanidiales, Malawimonadidae, forced
  references, Foraminifera stem, RF spread, AU result; step 6). *Bulbochaete* pruned
  with `04c-prune-references.R`.
- Done 2026-11-18: AU test of searches 1–5 only, `04d-au-constrained.slurm`
  (job 20598763). Searches 1–4 are not rejected; search 5 is:

  | search | logL (pruned) | deltaL | bp-RELL | p-AU |
  |---|---|---|---|---|
  | 1 (chosen) | −1,595,924.41 | 0 | 0.566 | 0.743 |
  | 4 | −1,596,007.66 | 83.2 | 0.308 | 0.486 |
  | 2 | −1,596,178.52 | 254.1 | 0.070 | 0.19 |
  | 3 | −1,596,207.57 | 283.2 | 0.051 | 0.14 |
  | 5 | −1,596,404.41 | 480.0 | 0.005 | 0.030 (rejected) |

  Search 1 remains the best tree and the one placement is reported on, but the data
  cannot tell it apart from searches 2–4, even though those differ from it at 23–27%
  of bipartitions (normalized RF). The robustness comparison in step 05 therefore
  covers searches 1–4, not only the top two (decided 2026-11-18; step 7). Details of
  the test: the 04b AU test included the unconstrained search, which rejected all
  five, so it cannot say whether search 1 beats searches 2–5. 04d runs the same test
  (`-z`, `-n 0`, `-zb 10000 -au`, GTR+F+R10, seed 20261101) on the five pruned trees
  (`search-N/reference-pruned.treefile`) and the pruned alignment, the same references
  step 05 places on. Output: `04-tree/compare-constrained/au-constrained.iqtree` and
  `au-constrained.tsv`. Searches with p-AU ≥ 0.05 fit about as well as the best and
  will all be used in the step 05 robustness comparison; rejected ones are left out.
- Decided 2026-11-18: Nephroselmidaceae `GU825178.1.1416_U` and *Paravannella*
  `KF895375.1.2066_U` are kept. Both sit next to Metamonada in searches 1, 3 and 5,
  but neither is a long branch and their position is stable, unlike *Bulbochaete*.
  Keeping them gives related ASVs a reference. After placement, check ASVs placed on
  or next to them before trusting a Metamonada assignment.
- Malawimonadidae (`PP680531.1.3998_U`, forced) changes position between searches.
  Read ASV placements on it as uncertain.
- After placement, check whether ASVs pile up on the Foraminifera stem (0.27 in the
  third tree, 1.00 in the second) or on the Nephroselmidaceae branch next to Metamonada.
- Support: report the unconstrained SH-aLRT from 04b. UFBoot is no longer run; it did not
  converge in either earlier tree. Supports on the enforced groups from a constrained run
  are not measurements and must not be reported.
- Submitted 2026-11-21: 05a (job 20640338), then the 05b array on searches 1–4
  (job 20640339, `afterok` on 05a; step 7).
- Done 2026-11-23: 05 reviewed; adapter artifacts and long-pendant ASVs found and
  flagged with `05c-flag-placements.R` (step 7, first placement run).
- Done 2026-11-23: across-tree comparison, `05d-compare-assignments.R` (step 7).
- Done 2026-11-23: pruned `EU446346.1.1543_U` (UI13E03, the only reference of that
  lineage) and `JN638031.1.2085_U` (*Squamamoeba*) as long-branch sinks (run 2). Then
  found that EPA-ng `--rate-scalers on` misplaced ASVs; fixed in 05b and rerun (run 3,
  step 7). The sink evidence came from the broken placements, so the pruning is
  unsupported.
- Decided 2026-11-25: both restored (user's choice), so only *Bulbochaete* is pruned
  (4,244 references). Tree-only check before deciding (no placements used): both move
  between searches 1–4, across the Discosea/Evosea split. `EU446346` (terminal ~0.67)
  sits with Himatismenida (search 1), Myxogastria (2, 3), and Archamoebea (4).
  `JN638031` (terminal ~1.6) sits in Vannellida (1), with Myxogastria (2), and next to
  *Protostelium* (3, 4), and never with the other Himatismenida. Unlike *Bulbochaete*,
  they stay inside Amoebozoa. Run 3 moved to `05-placement-run3-pruned/`. 04c rerun;
  05a job 20704769, 05b array job 20704771 (`afterok`) submitted = run 4. To do after
  run 4: 05c, 05d, ground-truth score (`score.py`), compare with run 3, and check ASVs
  placed on or next to the two restored references.
- Done 2026-11-28: run 4 analysed (step 7, results run 4): ground truth unchanged, about 100
  more long_pendant ASVs per search, 4–54 ASVs on each restored reference's edge.
- Decided 2026-11-28: run 4 (`05-placement/`, 4,244 references, searches 1–4) is the
  final placement. Restoring the two references did not change the ground-truth score
  or the robust-label results, and the extra ASVs on them are flagged long_pendant by
  05c, so they are excluded from the robust set.
- `05c` and `05d` overwrite `05-placement/`. Done 2026-11-28: `05-placement-run1/` and
  `05-placement-run2-ratescalers/` deleted (invalid, `--rate-scalers on`); their results
  are recorded above. `05-placement-run3-pruned/` is kept as the run-4 comparison until
  the write-up is done.
- Upstream: 1,097 ASVs in `ref-seqs-deepsea-DB_052025.fasta` contain Illumina adapter
  sequence. Find which source dataset(s) they come from and trim adapters there.
- `smoke-test.slurm` still calls the old `05-place-asvs.slurm` and does not run 04b,
  04c or 04d, so it cannot test placement. Update it before relying on it again.
- Check whether the longest branches (for example `JX481311.1.1276_G`, `EF616484.1.1801_U`)
  are real fast evolution or misalignment or chimeras.

## Known limits

- Placement can only attach an ASV to a lineage in the tree. Lineages absent from PR2
  will appear as placements near their closest reference, and ASVs on long
  pendant branches or with high uncertainty could be novel, chimeric or non-target.
- Forced short references carry less signal. In the second tree, 178 of 179 forced
  references sat in a reasonable position; the exception, `HM103458.1.1000_U`, was
  dropped.
- The deep backbone (Amorphea, Opisthokonta, Rhizaria, Alveolata, Stramenopiles,
  Discoba, Rhodophyta) is enforced, not inferred from 18S. Several enforced stems have
  length near zero.
- ASV coverage comes from a sample of 300 ASVs, not the full set. Step 7 reports the
  full count.
- References use PR2 5.1.1, while the ASV taxonomy in `annotation-pipeline/` was assigned
  against PR2 5.0.0 and crosswalked. Part of any disagreement between placement and
  assignment taxonomy may come from this version difference.
