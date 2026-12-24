# khalofx/noncodingdrivers: Validation

Every result below compares a run of this pipeline with the frozen regression baseline: the
per-element result tables of three PCAWG cohorts (Liver-HCC-public, LIRI-JP and PACA-CA, frozen on
2026-10-06) and of the synthetic cohort SYNTH-NC (2026-09-23), with the inputs, images, tool
versions and checksums recorded in [`tests/regression/PROVENANCE.md`](../tests/regression/PROVENANCE.md),
the checksums in `sha256sum -c` form in `tests/regression/baseline.sha256`, and the expected values
in `tests/regression/baseline.json`. The cohort data are not redistributed. The PCAWG consensus
mutation file of the ICGC donors is open-tier data (no access approval is needed; the ICGC
publication policy asks users to cite the source and to acknowledge the clinical contributors and
data producers), but no licence was found that permits redistributing donor-level tables (checked
2026-12-09). The regression runs are therefore made on the Karakoram cluster, where the baseline
folders are kept read-only. All runs are GRCh38.

The acceptance reference for current runs (datasheet 1.4.0, q-values within each element class) is
`tests/regression/reference_rb17.json` (the re-baseline of task 1.7, below; provenance in
`PROVENANCE.md`). `tests/regression/reference_pcawg_style.json` holds the values of the re-baseline on
the PCAWG-style catalogue with q-values over the cohort, `tests/regression/reference_phase2.json` those
of the Phase 2 re-baseline on the Regulatory Build catalogue, and `baseline.json` stays the frozen pre-v1 baseline;
the sections after the Phase 2 re-baseline describe runs made before those fixes, at the commit each
names.

## Re-baseline at the current defaults (task 1.7)

Runs of a frozen copy of `fbe4e8c` on Karakoram (2026-12-14 to 2026-12-17) at the defaults of that
commit: the PCAWG-style catalogue of datasheet 1.4.0, q-values within each element class
(`--fdr_scope class`), EBM, SNVs only, and the null calibration with 3 replicates. Cohorts: CLLE-ES,
MALY-DE, MELA-AU and PRAD-CA (hg19 MAF, `--allow_hg19_liftover`); ESAD-UK, LIRI-JP and PACA-CA in one
run with the pool `Digestive` of the three (`--pooled_cohorts`); Liver-HCC-public with its release
parameters and the null calibration (and an ACAT resume); and SYNTH-NC v3. Each run was resumed once
more with `--null_exclude_drivers --null_min_distance 50` (a paired arm: same seeds, only the null
replicates run again). The criteria were written before the runs. The acceptance values are in
`tests/regression/reference_rb17.json`.

**Null calibration** (default null; λ averaged over the 3 replicates, in brackets the largest number
of null elements at q < 0.1 in any replicate):

| Cohort or pool   | ActiveDriverWGS | OncodriveFML | EBM      |
| ---------------- | --------------- | ------------ | -------- |
| MELA-AU          | 0.41 (0)        | 0.98 (0)     | 0.48 (0) |
| ESAD-UK          | 0.44 (0)        | 0.97 (2)     | 0.51 (1) |
| CLLE-ES          | 0.43 (0)        | 1.07 (1)     | 0.63 (1) |
| MALY-DE          | 0.42 (1)        | 0.96 (0)     | 0.50 (1) |
| PRAD-CA          | 0.42 (0)        | 0.95 (1)     | 0.54 (1) |
| LIRI-JP          | 0.45 (0)        | 0.98 (1)     | 0.54 (0) |
| PACA-CA          | 0.45 (0)        | 0.97 (0)     | 0.53 (1) |
| Digestive (pool) | 0.45 (0)        | 0.96 (2)     | 0.53 (2) |
| Liver-HCC-public | 0.45 (0)        | 0.98 (0)     | 0.54 (1) |
| SYNTH-NC v3      | 0.49 (0)        | 1.05 (0)     | 0.59 (0) |

The pre-registered null gate (at most one null element at q < 0.1 per replicate and method) **fails**
in three of 90 cohort × replicate × method cells: ESAD-UK OncodriveFML (2 in one replicate), and the
pool OncodriveFML and EBM (2 each in one replicate). The OncodriveFML pairs sit at OncodriveFML's
smallest p-values (1e-6 to 4e-6) and share one q-value just below 0.1 within their class. ESAD-UK
OncodriveFML gave 2 in one replicate also in the re-baseline below, with q-values over the cohort, so
that cell is not explained by the class scope. OncodriveFML λ lies within 0.8–1.2 in every cohort and
the pool; ActiveDriverWGS and EBM are conservative. The rate of null elements will be measured with
10 replicates in the validation of the held-out cohorts.

**PCAWG Sanger steps** (paired arm): the observed consensus tables are byte-identical with and without
the steps. Under them, no cohort or pool has more than one null element at q < 0.1 in any replicate,
but CLLE-ES OncodriveFML λ leaves the band in one replicate (1.214; the advisory
`excluded_for_inflation` label is set). By the rule written before the runs, the steps stay opt-in.

**SYNTH-NC v3:** EBM and ACAT recover the five planted SNV drivers (E1–E5), the spectrum decoy E6 is
significant (as in v2), the indel-only driver E7 is missed (indels are off by default), and no other
element is significant; the same with the Sanger steps.

**Rheinbay benchmark.** EBM recovers 13 of 17 published elements under the any-overlap rule (3/5
clean, 5/6 mapping artefact, 5/6 process-confounded; 11 of 17 in the re-baseline below), ACAT 13 and
ActiveDriverWGS alone 12; both gains (ZSWIM6 and RMRP in MELA-AU) come from the class scope. Matched
elements: 9 of 16 for EBM (8 below), with 0 of 303 decile-matched and 0 of 320 nearest-neighbour
negatives at q < 0.1 for every method. TERT in MELA-AU: EBM q 1.3e-14.

**Significant elements (EBM, q < 0.1):** MELA-AU 370, ESAD-UK 49, CLLE-ES 14, MALY-DE 91, PRAD-CA 5,
LIRI-JP 49, PACA-CA 5, Digestive 133, Liver-HCC-public 44.

**Gate cohorts**

| Cohort           | EBM                                                | ACAT                                               |
| ---------------- | -------------------------------------------------- | -------------------------------------------------- |
| Liver-HCC-public | 44 significant at 34 loci; TERT rank 5, q 1.81e-08 | 33 significant at 27 loci; TERT rank 3, q 2.17e-09 |
| LIRI-JP          | 49 significant at 38 loci                          | 36 significant at 31 loci; minimum q 1.7e-14       |
| PACA-CA          | 5 significant                                      | 6 significant at 6 loci; minimum q 0.0031          |

**Pool `Digestive`** (ESAD-UK + LIRI-JP + PACA-CA): 133 significant elements; across the run, 69 are
significant only in the pool, 34 only in a member and 64 in both. Of PCAWG's 11 retained significant
`meta_Digestive_tract` elements (Rheinbay et al. 2020, Supplementary Table 5), 8 lift to GRCh38; the
pool recovers 3 of them (WDR74, TP53TG1, NEAT1), each also significant in a member cohort, and none
of the 69 pool-only elements is one of PCAWG's. PCAWG's meta-cohort held more tumour types and donors
than these three open cohorts.

## Re-baseline on the PCAWG-style catalogue (datasheet 1.3.0)

Runs of `fed4b01` on Karakoram (2026-11-23/24) with the shipped catalogue
(`GRCh38_pcawg_style.gencode_v50.bed`, MD5 `84c7a33b4d90e735095aabc99f9da559`) and otherwise the
parameters of the Phase 2 re-baseline: the seven benchmark cohorts with the null calibration (3
replicates), Liver-HCC-public with its release parameters (and an ACAT resume), and SYNTH-NC v2. The
canonical mutation tables are byte-identical to those of the Phase 2 runs. The acceptance values are
in `tests/regression/reference_pcawg_style.json`.

**Null calibration** (as in the Phase 2 table: λ over the null elements, in brackets the largest
number of null elements at q < 0.1 in any replicate):

| Cohort  | Null elements | ActiveDriverWGS | OncodriveFML | EBM      |
| ------- | ------------- | --------------- | ------------ | -------- |
| MELA-AU | 151,112       | 0.41 (0)        | 0.98 (0)     | 0.48 (0) |
| ESAD-UK | 40,429        | 0.44 (0)        | 0.97 (2)     | 0.51 (0) |
| CLLE-ES | 606           | 0.43 (0)        | 1.06 (1)     | 0.60 (0) |
| MALY-DE | 5,973         | 0.42 (1)        | 0.96 (0)     | 0.50 (1) |
| PRAD-CA | 1,752         | 0.42 (0)        | 0.95 (1)     | 0.56 (0) |
| LIRI-JP | 62,439        | 0.45 (0)        | 0.99 (1)     | 0.54 (0) |
| PACA-CA | 6,521         | 0.44 (0)        | 0.97 (0)     | 0.54 (0) |

Per element class (classes with at least 1,000 null elements; 29 class × cohort cells), OncodriveFML
λ is 0.796–1.108, with ESAD-UK 3′UTRs the one cell below 0.8 (0.796, as in the catalogue experiment),
and no class has an EBM null element at q < 0.1.

**Rheinbay benchmark.** The same as in the catalogue experiment: EBM recovers 11 of 17 published
elements under the any-overlap rule (2/5 clean, 4/6 mapping artefact, 5/6 process-confounded) and 8
of 16 matched elements, with 0 of 303 decile-matched and 0 of 320 nearest-neighbour negatives at
q < 0.1; mapping the truth set to the shipped catalogue (which adds mature miRNAs to the hsa-mir-142
and NEAT1 rows) changes no call. TERT in MELA-AU: EBM q 3.2e-13, rank 4.

**Significant elements (EBM, q < 0.1):** MELA-AU 212, ESAD-UK 34, CLLE-ES 13, MALY-DE 81, PRAD-CA 4,
LIRI-JP 37, PACA-CA 2, Liver-HCC-public 38.

**Gate cohorts**

| Cohort           | EBM                                                | ACAT                                               |
| ---------------- | -------------------------------------------------- | -------------------------------------------------- |
| Liver-HCC-public | 38 significant at 28 loci; TERT rank 5, q 1.18e-07 | 28 significant at 23 loci; TERT rank 3, q 2.36e-08 |
| LIRI-JP          | 37 significant                                     | 20 significant at 19 loci; minimum q 4.0e-13       |
| PACA-CA          | 2 significant                                      | none (minimum q 0.11)                              |

The TERT promoter core of Liver-HCC-public carries 10 SNVs in 10 patients (ActiveDriverWGS p 5.5e-14);
the Regulatory Build promoter (612 bp, two fragments) carried 11. SYNTH-NC v2: EBM and ACAT both
recover the five planted drivers (E1–E5, including E5 with three donors), the spectrum decoy E6 is
significant under both (as in v1: the pipeline has no A/T spectrum control, so a burden of A/T-only
mutations in a GC-rich element is called), and no other element is significant.

## Element catalogue: PCAWG-style against Regulatory Build (R4.B1x)

A pre-registered comparison of two GRCh38 element catalogues, run before the default was changed:
the Regulatory Build catalogue (`GRCh38_regulatory_build.ccre.noncoding.v50.bed`, the default up to
datasheet 1.2.0) and the PCAWG-style catalogue (the element definitions of Rheinbay et al. 2020
rebuilt on GRCh38; recipe in [`docs/references.md`](references.md)). Both arms are runs of `fed4b01`
with the parameters of the Phase 2 re-baseline; only `--elements_bed` differs. The seven benchmark
cohorts ran with the null calibration (3 replicates). The Rheinbay truth set was mapped to each
catalogue, and the matched negatives of the PCAWG-style arm were drawn and frozen before scoring
(16 positives with a matched element, 623 negatives). Decision rule, fixed in advance: the
PCAWG-style catalogue replaces the Regulatory Build catalogue only if all four criteria hold.

| Criterion                                                         | Threshold                       | PCAWG-style                           | Regulatory Build |
| ----------------------------------------------------------------- | ------------------------------- | ------------------------------------- | ---------------- |
| M1 clean-tier recall (EBM, any element overlapping the truth row) | ≥ 1/5                           | 2/5 (TERT q 3.2e-13, SDCCAG8 q 0.059) | 1/5              |
| M2 recall over all tiers (same rule)                              | ≥ 7/17                          | 11/17                                 | 7/17             |
| M3 matched negatives at q < 0.1                                   | ≤ 9                             | 0/623                                 | 6/680            |
| M4 null calibration per cohort: OncodriveFML λ; EBM null q < 0.1  | 0.8–1.2; ≤ 1 per replicate      | 0.947–1.061; at most 1                | 0.95–1.10        |
| M4 per element class (≥ 1,000 null elements): OncodriveFML λ      | 0.8–1.2 in every class × cohort | 28 of 29 within; ESAD-UK `3utr` 0.796 | 17 of 17 within  |

**Amendment after the results were known.** The per-class OncodriveFML criterion failed in one cell:
ESAD-UK 3′UTRs, λ 0.796 (replicates 0.791, 0.815 and 0.796; 5,565 null elements; no null element at
q < 0.1). The deviation is conservative. The rule had allowed λ below 0.8 for ActiveDriverWGS and EBM
but not for OncodriveFML; after seeing the results, the criterion was amended so that a conservative
OncodriveFML λ also passes (λ above 1.2 still fails), and the PCAWG-style catalogue was adopted. By the
rule as first written the Regulatory Build catalogue would have stayed. OncodriveFML is therefore
somewhat conservative on ESAD-UK 3′UTRs.

**Published elements.** The PCAWG-style catalogue recovers SDCCAG8, TP53TG1 (ESAD-UK, q 0.0037), RNU12
(MALY-DE) and NEAT1 (LIRI-JP) in addition to the seven elements of the Regulatory Build arm, and loses
none; 8 of the 16 matched elements are recovered (EBM AUC 0.900 clean, 0.833 mapping artefact, 1.000
process-confounded). Each published element was tested in a cohort of its own tumour type; the six
misses (EBM) and their likely causes:

| Element      | Cohort  | Tier               | Mutated patients (ours / Rheinbay)                     | EBM q | Likely cause                                                                                                                                                                                                                                         |
| ------------ | ------- | ------------------ | ------------------------------------------------------ | ----- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| ZSWIM6       | MELA-AU | clean              | 5 / 11                                                 | 0.27  | fewer patients (65 kept of 70 public melanomas; Rheinbay et al. had 107, 37 of them controlled-access); ActiveDriverWGS alone q 0.046, ACAT q 0.071                                                                                                  |
| IFI44L       | LIRI-JP | clean              | 4 / 8                                                  | 0.41  | fewer patients, and a promoter core of 2,062 bp (multiple start sites) against 921 bp                                                                                                                                                                |
| RP5-997D16.2 | PRAD-CA | clean              | 3 / 3                                                  | 1.0   | the lncRNA (ENSG00000230163) is in GENCODE v50 and passes the lncRNA filters, but its promoter core lies wholly inside the SMIM12 3′UTR and is removed by the subtraction order, so the mutations fall in that 5.3 kb 3′UTR; Rheinbay et al. q 0.043 |
| RMRP         | LIRI-JP | mapping artefact   | 6 / 8                                                  | 1.0   | no small-RNA promoter elements: the recurrent RMRP promoter mutations (chr9:35,658,044-46) lie in a 66 bp interval assigned to no element                                                                                                            |
| RMRP         | MELA-AU | mapping artefact   | 7 / 7                                                  | 0.59  | as above; the mutations split over the CCDC107 promoter core, the unassigned interval and the RMRP gene body                                                                                                                                         |
| G025135      | CLLE-ES | process-confounded | 4 in the PCAWG region, 0 in our catalogue elements / 4 | 1.0   | a MiTranscriptome lncRNA inside ZFP36L1, absent from GENCODE, so not in the catalogue; the catalogue elements matched to it (ZFP36L1 promoter core and splice sites) cover about 9 bp of the PCAWG region and hold no mutation                       |

**Catalogue gaps: no change (decision of 13 December 2026).** Four of the six misses have a cause in
the catalogue: no promoter elements for small-RNA genes (RMRP, two cohorts), a lncRNA promoter core
removed by the subtraction order (RP5-997D16.2) and a lncRNA outside GENCODE (G025135). To see what
closing each gap would give, each PCAWG region was tested as if it were an element, with
ActiveDriverWGS alone on the cohort tables of these runs (SNVs; in brackets, with indels of at most
20 bases). The bound is the p-value an element needs to be significant when it ranks first in its
class list of that cohort (`--fdr_scope class`; lncRNA promoters for the promoter regions, lncRNAs
for G025135, and for the 66 bp interval a list as long as the small-RNA class). With other
significant elements in the class the bound is looser, which changes none of the calls below.
OncodriveFML and the combination were not run on these regions.

| Region tested as an element                                     | Cohort  | Observed / expected | ActiveDriverWGS p | Bound in its class | Significant      |
| --------------------------------------------------------------- | ------- | ------------------- | ----------------- | ------------------ | ---------------- |
| RP5-997D16.2 promoter core (chr1:34,850,494-893)                | PRAD-CA | 2 / 0.06 (3 / 0.06) | 1.1e-03 (1.9e-05) | 3.7e-06            | no               |
| RMRP promoter, PCAWG region (chr9:35,657,818-8,103)             | LIRI-JP | 6 / 0.15            | 6.5e-09           | 3.7e-06            | yes              |
| RMRP, the 66 bp without an element (chr9:35,658,020-85)         | LIRI-JP | 4 / 0.03            | 3.1e-08           | 2.0e-05            | yes              |
| RMRP promoter, PCAWG region                                     | MELA-AU | 3 / 0.23            | 1.4e-03           | 3.7e-06            | no               |
| G025135, PCAWG region (two blocks, chr14:68,790,513-68,792,875) | CLLE-ES | 3 / 0.09 (4 / 0.12) | 2.5e-05 (1.7e-06) | 3.7e-06            | only with indels |
| G025135, PCAWG region                                           | MALY-DE | 24 / 0.95           | 1.1e-28           | 3.6e-06            | yes              |

The catalogue was left as it is, for these reasons. The one miss of the clean tier, RP5-997D16.2,
would stay a miss: PCAWG's own call rested on three mutated patients (q 0.043), and PRAD-CA has the
same count (two SNVs and one deletion in three patients). The regions that would become significant are
ones PCAWG itself sets apart: Supplementary Table 6 marks RMRP as a mapping artefact and G025135 as
an unknown mutational process, and in Lymph-BNHL the G025135 element failed PCAWG's AID filter
(Supplementary Table 5). PCAWG had no promoter type for small RNAs; its RMRP promoter existed because
GENCODE v19 annotated RMRP as a lincRNA. Keeping lncRNA promoter bases that lie inside a 3′UTR would
depart from the subtraction order of the PCAWG recipe. A new catalogue would also need a new null
calibration and a re-run of every cohort. Regions that no element covers are what an annotation-free
hotspot pass is for; the pipeline does not have one yet.

**Significant elements (EBM, q < 0.1).** PCAWG-style (Regulatory Build): MELA-AU 211 (68), ESAD-UK 34
(27), CLLE-ES 13 (8), MALY-DE 80 (77), PRAD-CA 4 (5), LIRI-JP 38 (33), PACA-CA 2 (0). The rise in
MELA-AU is in promoter cores and 5′UTRs (111 and 45 of the 211, plus 7 lncRNA promoters); whether
these are UV-associated promoter hotspots is the subject of the mutational-process flags (roadmap A3). Two of the three PRAD-CA loci that the Phase 1 benchmark
marked as likely artefacts are still significant; the third has no element in the PCAWG-style
catalogue (a Regulatory Build enhancer without a cCRE).

**After the experiment.** Two classes were added before the catalogue was shipped: GENCODE predicted
tRNA genes (`trna`, 514 elements) and miRBase mature miRNAs (`mirnaMature`, 2,405 elements). With the
two classes removed, the shipped file is byte-identical to the catalogue of the experiment. The
re-baseline below repeats every check on the shipped file.

## Re-baseline after Phase 2

Runs of `fed4b01` on Karakoram (2026-11-19/20), after the Phase 2 fixes: one hypermutator filter
applied before every caller (IntOGen rule) with ActiveDriverWGS's own filter off; one sample per donor
when donor information is given; OncodriveFML simulating with the cohort's trinucleotide signature;
ActiveDriverWGS testing the same bases as the other callers. Each run used the parameters of the run it
replaces. The seven benchmark cohorts also ran the null calibration (3 replicates), and LIRI-JP and
PACA-CA a donor map from the PCAWG sample sheet (`--donor_map`; WGS aliquot to ICGC donor). The truth
sets, the matched negatives and the scoring scripts are those of the Phase 1 benchmark. The acceptance
values of these runs are in `tests/regression/reference_phase2.json`.

**Samples entering the callers**

| Cohort           | Samples | Kept | Removed                                       |
| ---------------- | ------- | ---- | --------------------------------------------- |
| MELA-AU          | 70      | 65   | 5 hypermutators                               |
| ESAD-UK          | 98      | 93   | 5 hypermutators                               |
| CLLE-ES          | 95      | 95   | 0                                             |
| MALY-DE          | 98      | 90   | 8 hypermutators                               |
| PRAD-CA          | 116     | 114  | 2 hypermutators                               |
| LIRI-JP          | 261     | 245  | 10 second samples of a donor, 6 hypermutators |
| PACA-CA          | 147     | 129  | 2 second samples of a donor, 16 hypermutators |
| Liver-HCC-public | 261     | 254  | 7 hypermutators                               |
| SYNTH-NC         | 60      | 60   | 0                                             |

**Null calibration.** λ over the null elements (those with ActiveDriverWGS expected count ≥ 1); in
brackets, the largest number of null elements at q < 0.1 in any replicate. Band 0.8–1.2; λ below 0.8
is reported as conservative.

| Cohort  | Null elements | ActiveDriverWGS | OncodriveFML | EBM      |
| ------- | ------------- | --------------- | ------------ | -------- |
| MELA-AU | 173,097       | 0.41 (0)        | 0.98 (0)     | 0.48 (0) |
| ESAD-UK | 57,095        | 0.45 (0)        | 0.95 (0)     | 0.52 (0) |
| CLLE-ES | 479           | 0.44 (0)        | 1.10 (0)     | 0.61 (0) |
| MALY-DE | 8,773         | 0.45 (1)        | 1.01 (0)     | 0.53 (1) |
| PRAD-CA | 1,787         | 0.45 (0)        | 1.04 (0)     | 0.55 (0) |
| LIRI-JP | 92,773        | 0.46 (0)        | 0.99 (0)     | 0.55 (0) |
| PACA-CA | 8,897         | 0.45 (0)        | 0.97 (0)     | 0.55 (0) |

**Rheinbay benchmark** (17 published elements in six cohorts, 20 matched negatives each; before, the
Phase 1 runs; after, these runs):

| Method               | Positives at q < 0.1 | Decile-matched negatives | Nearest-neighbour negatives |
| -------------------- | -------------------- | ------------------------ | --------------------------- |
| EBM (default)        | 7/17 → 6/17          | 2/340 → 1/340            | 7/340 → 5/340               |
| ActiveDriverWGS only | 6/17 → 3/17          | 2/340 → 1/340            | 5/340 → 5/340               |
| OncodriveFML only    | 1/17 → 1/17          | 0/340 → 0/340            | 0/340 → 0/340               |
| ACAT                 | 6/17 → 4/17          | 2/340 → 1/340            | 5/340 → 4/340               |

The five clean-tier elements give the same result as before: EBM recovers the MELA-AU TERT promoter
(q 3.5e-6 → 3.4e-8, rank 1) and not the other four. Under EBM one element changed status, ESAD-UK
TP53TG1; the other changes are for ActiveDriverWGS alone. Every change is in a tier Rheinbay et al.
attributed to an artefact or a mutational process, and each element lost mutations that the new
filters removed. The matched-element score takes the catalogue element matched to each positive; the
any-overlap score takes the best q over all overlapping catalogue elements.

| Element                  | Tier             | Change                                              | Score                                                          | Mutations removed in the element   |
| ------------------------ | ---------------- | --------------------------------------------------- | -------------------------------------------------------------- | ---------------------------------- |
| ESAD-UK TP53TG1 enhancer | process          | EBM q 0.0099 → 0.12; ActiveDriverWGS q 0.031 → 0.18 | both                                                           | 3 SNVs from 2 hypermutators        |
| MALY-DE NEAT1 promoter   | process (AID)    | ActiveDriverWGS q 0.079 → 1; EBM still q 2.8e-4     | both                                                           | 79 SNVs from 7 hypermutators       |
| MALY-DE WDR74 promoter   | mapping artefact | ActiveDriverWGS q 0.012 → 0.22; EBM still q 0.0048  | matched element only; its CTCF site stays significant for both | 7 SNVs from 4 hypermutators        |
| LIRI-JP WDR74 CTCF site  | mapping artefact | ActiveDriverWGS q 0.014 → 0.12; EBM still q 5.8e-4  | any-overlap only                                               | 1 SNV from a donor's second sample |

The PRAD-CA artefact elements are unchanged: 3 of 3 significant under EBM.

**Significant elements per cohort** (q < 0.1; OncodriveFML only is Benjamini–Hochberg over every
OncodriveFML-tested element, as in Phase 1)

| Cohort  | EBM (default) | ActiveDriverWGS only | OncodriveFML only |
| ------- | ------------- | -------------------- | ----------------- |
| MELA-AU | 110 → 68      | 6 → 19               | 330 → 46          |
| ESAD-UK | 111 → 27      | 36 → 17              | 52 → 5            |
| CLLE-ES | 10 → 8        | 12 → 12              | 1 → 1             |
| MALY-DE | 112 → 77      | 111 → 96             | 14 → 9            |
| PRAD-CA | 6 → 5         | 6 → 8                | 1 → 1             |
| LIRI-JP | 36 → 33       | 25 → 17              | 14 → 7            |
| PACA-CA | 1 → 0         | 0 → 0                | 3 → 0             |

ActiveDriverWGS alone rises in MELA-AU because it now reads all 65 donors instead of 41. Most of the
drop in ESAD-UK and MELA-AU comes from OncodriveFML's signature and the hypermutator filter.

**Regression gates** (`reference_phase2.json`)

- **SYNTH-NC** (`test_full`): the same consensus set as the release run. EBM recovers 4 of 5 planted
  drivers (E5 missed, q 0.301) and ACAT 5 of 5; the spectrum decoy E6 is significant under both, with 1
  (EBM) and 2 (ACAT) further non-planted elements, as in `baseline.json`.
- **Liver-HCC-public** (release parameters): 541,906 elements tested (541,936 before). EBM 24
  significant at 19 loci (31 before), ACAT 23 at 19 loci (28 before); TERT promoter rank 4 under EBM
  (q 9.91e-6) and 3 under ACAT (q 3.41e-6), 11 SNVs in 11 patients as before. Of the 7 elements no longer
  significant under EBM, 5 lost mutations from the removed hypermutators and 2 were borderline
  (q 0.094 → 0.10 and 0.088 → 0.11). `benchmarks/validate_liver_hcc.py` checks these values
  (`--layer full`: 236 candidate rows, 11 TERT rows from 11 patients). The same run resumed with `--combination_method acat` passes the ACAT
  checks (23 at 19 loci, 217 candidate rows).
- **LIRI-JP**: EBM 33 (36 before), ACAT 18 (33 before). **PACA-CA**: EBM 0 (1 before), ACAT 0.
  `benchmarks/compare_to_baseline.py --baseline tests/regression/reference_phase2.json` passes for the
  three cohorts under both methods.

## Release runs (v1.0.0)

These runs predate the Phase 2 fixes; the current values are in the re-baseline above.

Pipeline commit `d171e8f` on Karakoram, with every container pinned by digest, ActiveDriverWGS in
its image instead of a site R installation, and the updated nf-core modules (bcftools 1.25).

| Run                                                   | Check                                                           | Result                                                                                                                                                                                                                                                                                                                                         |
| ----------------------------------------------------- | --------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `test_full` (SYNTH-NC, 60 donors, from test-datasets) | Planted drivers at q < 0.1 (`baseline.json`: EBM 4/5, ACAT 5/5) | EBM 4/5 (E1-E4), ACAT 5/5; ranks E1 1, E2 2, E3 4, E4 5, E5 8 (EBM q 0.31); spectrum decoy E6 rank 3                                                                                                                                                                                                                                           |
|                                                       | Against the SYNTH-NC run of the flags release                   | mutation table, OncodriveFML table, variant and element flags, callable territory, post-filters, candidates and nearest gene identical; evidence table identical apart from the 4 null-calibration rows of that run; ActiveDriverWGS p within 1.44e-12 and every consensus value within 3.15e-12 (relative)                                    |
|                                                       | Evidence table                                                  | 61,950 rows, 0 schema errors                                                                                                                                                                                                                                                                                                                   |
|                                                       | Cost                                                            | 44 min, 28.2 CPU-h, 403 tasks                                                                                                                                                                                                                                                                                                                  |
| Liver-HCC-public, 261 donors, annotation layers on    | Consensus against the annotation-layer run                      | 541,936 elements; EBM 31 and ACAT 28 significant, the same sets; TERT promoter rank 5 under both; `is_consensus` and `consensus_rank` identical; every q-value within 1.4e-14; ActiveDriverWGS p within 1.06e-10, EBM p within 7.0e-11, ACAT p within 1.01e-8 (below)                                                                          |
|                                                       | Annotation layers                                               | 315 candidate rows from 129 donors and 31 nearest-gene rows identical; regulatory context 1,519 rows identical; Ensembl VEP for 213/213 variants, consequence table identical (the TP53-adjacent CTCF site keeps its 3 splice variants); TERT C228T ELK4 (MA0076.3) gain; motifbreakR 699 SNV x TF rows at 175 SNVs identical; MultiQC renders |
|                                                       | Flags and evidence against the flags run                        | variant flags (3,379,254 rows), element flags, callable territory and post-filters identical; evidence table identical apart from the 4 null-calibration rows of that run                                                                                                                                                                      |
|                                                       | Cost                                                            | 4 h 20 min, 180.9 CPU-h, 191 tasks                                                                                                                                                                                                                                                                                                             |

**ACAT near p = 1.** The largest ACAT difference is at `enhancer_ENSR00001170012` (ACAT p
0.0571933325 against 0.0571933319, q 1 in both). Its two caller p-values are 0.9983
(ActiveDriverWGS) and 0.00159 (OncodriveFML), so their Cauchy terms nearly cancel and a change of
1e-12 in the ActiveDriverWGS p moves the combined p in the eighth digit. No significant set, rank
or q-value changes.

## Driver core: callers and combination

The cohorts were run from their canonical mutation tables with ActiveDriverWGS and OncodriveFML
(CADD v1.7) and both combinations. The checks of `benchmarks/compare_to_baseline.py` and the
regression gate script passed on all four runs (85 table checks).

| Check                                     | Liver-HCC-public (261 donors)                                                                                                                                                             | LIRI-JP (261 donors)                                                                                   | PACA-CA (147 donors)                                                                                                       |
| ----------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------- |
| Cohort mutation table                     | SHA-256 equal to the baseline (3,379,254 rows)                                                                                                                                            | SHA-256 equal to the baseline                                                                          | SHA-256 equal to the baseline                                                                                              |
| Per-caller p-values                       | identical for all 541,936 tested elements (ActiveDriverWGS and OncodriveFML; OncodriveFML seed 123 reproduces exactly)                                                                    | identical for all 542,138 elements                                                                     | identical for all 541,422 elements                                                                                         |
| ACAT (`--combination_method acat`)        | 28 significant, the baseline set; TERT promoter rank 5, q 9.54468254e-06 (baseline 9.54468554e-06, relative 3.1e-7)                                                                       | 33 significant, the baseline set; minimum q 6.928e-10 (baseline 7.223e-10)                             | 0 significant (minimum q 0.361), as in the baseline                                                                        |
| EBM (`--combination_method ebm`, default) | 31 significant: 25 shared with ACAT, 6 EBM-only, 3 ACAT-only (both discordant sets equal to the baseline combination check); TERT promoter rank 5, q 3.07e-05; Brown c 1.01380, df 3.9455 | 36 significant (28 shared, 8 EBM-only, 5 ACAT-only; discordant sets equal); Brown c 1.01444, df 3.9431 | 1 significant (`open_chromatin_region_ENSR00000763710`); Brown c 1, df 4 (negative covariance -0.0299, so Fisher's method) |

A second, independent Liver-HCC-public run under ACAT gave byte-identical caller and matched
tables. The TERT promoter (`promoter_ENSR00000746745`, two fragments) and the WDR74 CTCF site
(`CTCF_binding_site_ENSR00000431853`), both PCAWG liver elements (Rheinbay et al. 2020), are
significant under both combinations in Liver-HCC-public. Every ACAT-only element has an OncodriveFML
p above 0.05, and every EBM-only element has both caller p-values below 0.05.

**Tolerances.** The baseline ActiveDriverWGS runs used a site R installation; the pipeline image
agrees with it to a maximum relative difference of 1.1e-13 (OpenBLAS 0.3.26 against 0.3.32;
mutation counts identical), so ActiveDriverWGS p-values are compared with a relative tolerance of
1e-9. The baseline's ACAT q-values came from an in-house implementation of the Cauchy combination;
the pipeline uses the ACAT package, so its q-values are compared within the per-cohort bound that
the combination check recorded before any pipeline run (maximum difference in log10: Liver-HCC-public
3.81e-6, LIRI-JP 0.0181, PACA-CA 4.87e-12). OncodriveFML needed no tolerance.

## Annotation layers

Regression of the annotation layers against the annotation-layer baseline
(`tests/regression/PROVENANCE.md`, "Annotation-layer baseline"). Cohort: Liver-HCC-public, run with
`--run_regulatory_context --run_vep --run_motifbreakr`; the caller tasks were reused from the
driver-core runs (`-resume`).

### Continuity run (`--combination_method acat`, 28 significant elements)

| Check                                      | Result                                                                                                                                                                                                                                                                                                                                    |
| ------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Candidate rows                             | 268: the baseline's 266 sample x mutation x element rows, plus 2 rows in the first fragment of `enhancer_ENSR00000371308` (chr1:144,994,401-144,995,007), which the baseline table lacks because it located candidates by the element's last fragment only                                                                                |
| TERT promoter (`promoter_ENSR00000746745`) | 11 patient rows, 11 donors                                                                                                                                                                                                                                                                                                                |
| Nearest gene                               | equal to the baseline for 266/266 baseline rows (28/28 elements); `distance_to_tss` changes only for the two fragmented elements, measured from the midpoint of the element span (TERT promoter 156 -> -6, `enhancer_ENSR00000371308` 34,775 -> 34,375)                                                                                   |
| Regulatory context                         | 1,323/1,323 comparable element x file rows identical to the annotation-layer baseline on the same 49 ENCODE files (peak count, covered bases, covered fraction, maximum signal); 621 unstaged tissue x layer slots absent, not 0. `CTCF_binding_site_ENSR00001294671` (chrY) has no baseline value: the baseline table holds no chrY rows |
| Ensembl VEP 116.2 -> 116.3                 | 171/171 baseline variants have identical transcript consequences (Feature, Consequence, IMPACT, SYMBOL, BIOTYPE, CANONICAL, DISTANCE); coding and splice flags on protein-coding transcripts identical for every baseline candidate. **No differences to list**                                                                           |
| motifbreakR                                | TERT C228T (chr5:1,295,113 G>A): ELK4 (MA0076.3) gain, reference p 9.99e-4, alternative p 2.29e-5, as in the 10 Oct 2026 pilot; 507 SNV x TF rows at 139 SNVs, 52 with a p below `calculatePvalue()` resolution (flagged, not floored)                                                                                                    |
| MultiQC                                    | report renders with the per-caller run summary and the VEP summary                                                                                                                                                                                                                                                                        |

### Default run (`--combination_method ebm`, 31 significant elements)

| Check                                                                          | Result                                                                                                                                                                                                                                                                   |
| ------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Candidate rows                                                                 | 315 rows from 129 donors on 31 elements (4 fragmented): the candidate-row baseline of the default run                                                                                                                                                                    |
| Nearest gene                                                                   | one row per significant element, equal to the baseline rule (element span) for 31/31                                                                                                                                                                                     |
| Regulatory context                                                             | 1,519/1,519 element x file rows identical to the annotation-layer baseline; 713 unstaged slots absent                                                                                                                                                                    |
| TP53-adjacent `CTCF_binding_site_ENSR00000548580` (significant under EBM only) | all 3 candidate mutations are splice-site variants of protein-coding TP53 transcripts: chr17:7,673,533 A>G and chr17:7,673,700 C>T (splice donor), chr17:7,673,609 C>A (splice acceptor). Its signal is a coding-gene splice effect, not evidence of a non-coding driver |
| motifbreakR                                                                    | TERT C228T ELK4 gain as above; 699 SNV x TF rows at 175 SNVs, 73 with a p below resolution                                                                                                                                                                               |
| MultiQC                                                                        | renders with the per-caller run summary and the VEP summary                                                                                                                                                                                                              |

### A cohort without a significant element

PACA-CA under `--combination_method acat` has no element with `is_consensus == True`. The run logs
`no element has is_consensus == True; candidate mutations, nearest genes and annotation layers are
skipped, no candidate file is written` and publishes no candidate, nearest-gene or annotation file.

## Variant annotation layers (Step 7A: AlphaGenome AVI, OpenCRAVAT)

SYNTH-NC (`-profile test_full,karakoram`), 2 November 2026, in one launch folder with `-resume`.
Run A is the `dev` commit b56908a with `--run_vep`; runs B to D are this branch. The AVI score file
is synthetic (`tests/data/avi/make_avi_fixture.sh` over the 42 candidate SNVs, invented scores):
the AlphaGenome download had not been staged.

| Run                                                   | Check                                                                                                             | Result                                                                                                                                                                                                     |
| ----------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| B: `--run_vep`, layers off                            | task cache against run A                                                                                          | 404 of 405 tasks cached, `ENSEMBLVEP_VEP` among them (same hash `01/ddaf8d`); only MultiQC re-ran (its methods file is rewritten every run). 143/143 published files byte-identical to run A               |
| D: all defaults                                       | published files against run A                                                                                     | byte-identical (every file of A except the two VEP files)                                                                                                                                                  |
| D: all defaults                                       | published files against the Step 7 run (`runs/SYNTH-NC-test_full`, 28 Oct), `pipeline_info/` and `multiqc/` aside | 141/141 files present; 24 byte-identical, 116 differ only in `##` header lines (bcftools command lines with their dates), `consensus/intermediate/SYNTH-NC.matched.tsv` has the same rows in another order |
| C: `--run_vep --run_alphagenome_avi --run_opencravat` | VEP table                                                                                                         | 1,342 rows as in run A; the 14 Step 7 columns identical, `AVI_PHRED` and `AVI_RAW` added and filled in all 1,342 rows                                                                                      |
| C                                                     | `candidates/avi/SYNTH-NC.avi.tsv`                                                                                 | 42 of 42 candidate variants (all SNVs) `scored`; every value equal to the score file                                                                                                                       |
| C                                                     | `candidates/avi/SYNTH-NC.avi.element_summary.tsv`                                                                 | 6 elements                                                                                                                                                                                                 |
| C                                                     | `opencravat/SYNTH-NC.opencravat.tsv`                                                                              | 42 of 42 variants `annotated`, 71 columns, no hg19 column; SCREEN class for 10 (PLS 2, dELS 4, CTCF-only 4), a repeat for 10, a ClinVar record for 2                                                       |
| C                                                     | `opencravat/SYNTH-NC.opencravat.network.tsv`, `.telemetry.tsv`                                                    | connection attempts only to 127.0.0.1:9 (3 connect, 3 lookup calls), 0 non-local targets; 1 metrics payload kept locally by OpenCRAVAT and deleted by the task                                             |
| C                                                     | other published files against run D                                                                               | byte-identical                                                                                                                                                                                             |

The real AVI file was staged on 2026-11-08 (download of 2026-11-07; datasheet 1.2.0). The
Liver-HCC-public check with it (at most 201 of its 213 candidate variants can be scored; 12 are
indels) is part of the release runs.

## Input tiers and hg19 liftover (Liver-HCC-public, 261 donors)

The same cohort was run from three inputs: the canonical `mutations` table (the validated
baseline), 261 per-sample VCFs projected from that table (`benchmarks/table_to_vcfs.py`, indels
anchored on the FASTA), and the hg19 PCAWG MAF of the 261 aliquots (a `csvtk grep` subset of
`final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`, 3,380,218 records) lifted with
`--allow_hg19_liftover`. The criterion is an equal SNV set; every other difference is listed.

| Check                                          | VCF rows                                                                                                                 | MAF row (hg19, Picard LiftoverVcf)                                                                                                                                                                                                           |
| ---------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Assembly check                                 | 261/261 rows pass; 3,379,234/3,379,234 REF alleles match                                                                 | 3,152,665/3,152,665 MAF SNVs match hg19                                                                                                                                                                                                      |
| SNV rows (3,151,863)                           | sorted SHA-256 equal to the `mutations` table                                                                            | sorted SHA-256 equal to the `mutations` table                                                                                                                                                                                                |
| DNP, TNP, ONP (32,377, 361, 19)                | identical                                                                                                                | identical                                                                                                                                                                                                                                    |
| Deletions (129,518 in the table)               | 129,443: 405 left-aligned by `bcftools norm`; 75 were listed twice in the table (below)                                  | 129,439: 402 left-aligned; the same 75 duplicates; 4 rejected by Picard                                                                                                                                                                      |
| Insertions (65,116 in the table)               | 65,095: 5 left-aligned; 1 listed twice; 20 on alt or unplaced contigs                                                    | 65,095: 154 left-aligned; 1 listed twice; 20 on alt or unplaced contigs                                                                                                                                                                      |
| Records outside the analysis contigs           | 20 insertions on 7 alt/unplaced contigs (absent from the 25-contig FASTA)                                                | the same 20 are not in the run: the chain maps them to contigs the FASTA lacks, which Picard rejects as `NoTarget`                                                                                                                           |
| Caller results (ActiveDriverWGS, OncodriveFML) | both native result tables byte-identical to the `mutations`-tier run                                                     | both native result tables byte-identical to the `mutations`-tier run                                                                                                                                                                         |
| Consensus (`--combination_method ebm`)         | 541,936 elements, identical p and q; 31 significant, the same set; Brown c 1.013805, df 3.94553; TERT q 3.07e-05, rank 5 | identical, as for the VCF rows                                                                                                                                                                                                               |
| Liftover rejects                               |                                                                                                                          | 900 (802 SNVs: 797 `NoTarget`, 5 `MismatchedRefAllele`; 11 MNVs; 87 indels incl. 2 `IndelStraddlesMultipleIntervals`); the baseline's pyliftover conversion failed 875 (176 unmapped, 2 split, 697 REF mismatches) and kept the same SNV set |

**Duplicate representations.** The `mutations` table, converted from the PCAWG MAF without
normalisation, lists 75 deletions and 1 insertion twice for the same donor, in two equivalent
positions of a repeat (for example chr1:19,578,665 `AGAC>-` and chr1:19,578,666 `GACA>-` in a
`GAGACA` repeat). `bcftools norm` left-aligns both copies to one record (chr1:19,578,664
`GAGAC>G`), and the cohort merge keeps it once.

**Picard versus pyliftover.** Four deletions that pyliftover lifted (by their first base) are
rejected by Picard: two span a chain gap (`IndelStraddlesMultipleIntervals`) and two have their
anchor base in an unmapped interval (`NoTarget`).

**Wrong declared assembly.** The same MAF declared `GRCh38` stops at the assembly check with
`ASSEMBLY_MISMATCH` (818,924 of 3,152,665 REF alleles, 25.98%, match GRCh38); no caller task ran.

## Variant flags, evidence table and null calibration

Commit `6e71b36` on Karakoram. SYNTH-NC (60 synthetic donors, one GRCh38 `maf` row) and
Liver-HCC-public with 3 null replicates each; LIRI-JP without. The flags, evidence table and null calibration add files only: the
consensus of both PCAWG cohorts is unchanged.

| Gate                            | Criterion                                                                                                   | Result                                                                                                                                                                                                                                              |
| ------------------------------- | ----------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1. Spike-in recovery (SYNTH-NC) | Planted drivers recovered at q < 0.1, at least as in `baseline.json` (EBM 4/5, ACAT 5/5)                    | EBM 4/5 (E1-E4), ACAT 5/5; ranks E1 1, E2 2, E3 4, E4 5, E5 8 (EBM q 0.31, at the detection limit as in the baseline); the spectrum decoy E6 rank 3                                                                                                 |
| 2. Null calibration (one-sided) | At most one element at q < 0.1 per null replicate and method; no null lambda above 1.2                      | 0 elements in all 24 checks (2 cohorts x 3 replicates x ActiveDriverWGS, OncodriveFML, EBM, ACAT); highest null lambda 1.127 (OncodriveFML, SYNTH-NC)                                                                                               |
| 3. Liver-HCC-public unchanged   | Same consensus as the annotation-layer run: EBM 31 and ACAT 28 significant, TERT promoter rank 5 under both | 541,936 elements, maximum relative difference of every p- and q-value 0; EBM 31, ACAT 28; TERT promoter rank 5 under both (ranked by p; two elements tie at its ACAT q)                                                                             |
| 4. SRGAP2B flagged (LIRI-JP)    | `enhancer_ENSR00000371308` keeps its rank and carries the segdup and/or low-mappability flag                | rank 4, as in the annotation-layer run; 24 mutations in 22 patients, all in GIAB segmental duplications and low-mappability regions (both fractions 1, `flagged`); Umap uniqueness 0.46; callable fraction 0.498; fails the mappability post-filter |

**Variant flags.** No mutation is removed; the flags and fractions are added files.

| Cohort           | Rows      | Blacklist v2  | Segdup         | Low mappability | Umap mean | In gnomAD v4.1 | `germline_pop_common` | Germline NA |
| ---------------- | --------- | ------------- | -------------- | --------------- | --------- | -------------- | --------------------- | ----------- |
| SYNTH-NC         | 231,472   | 8,326 (3.6%)  | 12,231 (5.3%)  | 18,745 (8.1%)   | 0.964     | 21,525         | 1,498 (0.65%)         | 0           |
| Liver-HCC-public | 3,379,254 | 15,565 (0.5%) | 94,215 (2.8%)  | 80,549 (2.4%)   | 0.997     | 490,354        | 27,252 (0.81%)        | 20          |
| LIRI-JP          | 3,605,363 | 17,100 (0.5%) | 103,411 (2.9%) | 90,946 (2.5%)   | 0.997     | 602,363        | 39,568 (1.10%)        | 33          |

The germline NA rows are the insertions on alt and unplaced contigs that the 25-contig FASTA lacks
(see input tiers above). The planted TERT C228T (chr5:1,295,113 G>A) is a PASS gnomAD v4.1 genomes allele at
fafmax_faf95_max 1.1e-4, below `--germline_faf_threshold` (1e-3): it is not flagged. Of the 544,737
catalogue elements, 10,899 have a callable fraction below 0.5 (the same in every cohort: the
fraction depends on the territory only).

**Post-filters of the significant elements** (`--postfilter_mode flag_only`). In both liver cohorts
the same two significant elements fail, both on mappability (no mutation outside GIAB low
mappability), and every other significant element passes all three filters:

| Element                    | Region                                 | Liver-HCC-public rank (q) | LIRI-JP rank (q) | Mutations / patients | Segdup, low mappability | Callable fraction |
| -------------------------- | -------------------------------------- | ------------------------- | ---------------- | -------------------- | ----------------------- | ----------------- |
| `enhancer_ENSR00000371308` | chr1:144,994,401-145,004,400 (SRGAP2B) | 6 (3.2e-5)                | 4 (4.2e-6)       | 22/22 and 24/22      | 1, 1                    | 0.498             |
| `promoter_ENSR00000982577` | chr14:19,511,000-19,511,400            | 25 (0.030)                | 35 (0.041)       | 4/4 and 4/4          | 1, 1                    | 0                 |

SYNTH-NC: all 6 significant elements pass.

**Null calibration** (`--run_null_calibration`, D32, D35). The null moves each SNV to a random
position with the same trinucleotide within +/- 50 kb, in the same patient (PCAWG Sanger design,
Rheinbay et al. 2020, Supplementary Information section 6); lambda = chi-squared quantile of the
median p / 0.4549 over the elements with an ActiveDriverWGS expected count >= 1.

| Cohort (elements)          | Method          | Null lambda, median [min, max] | Null median p | Observed lambda | Observed median p | Null status  |
| -------------------------- | --------------- | ------------------------------ | ------------- | --------------- | ----------------- | ------------ |
| SYNTH-NC (485)             | ActiveDriverWGS | 0.471 [0.372, 0.513]           | 0.643         | 0.435           | 0.657             | conservative |
|                            | OncodriveFML    | 1.096 [0.925, 1.127]           | 0.480         | 0.933           | 0.515             | within_band  |
|                            | EBM             | 0.651 [0.562, 0.689]           | 0.586         | 0.540           | 0.620             | conservative |
|                            | ACAT            | 0.601 [0.582, 0.686]           | 0.601         | 0.521           | 0.626             | conservative |
| Liver-HCC-public (108,429) | ActiveDriverWGS | 0.452 [0.451, 0.453]           | 0.650         | 0.435           | 0.656             | conservative |
|                            | OncodriveFML    | 0.957 [0.949, 0.958]           | 0.509         | 0.847           | 0.535             | within_band  |
|                            | EBM             | 0.522 [0.520, 0.527]           | 0.626         | 0.463           | 0.646             | conservative |
|                            | ACAT            | 0.579 [0.568, 0.579]           | 0.608         | 0.519           | 0.627             | conservative |

The gate is one-sided (D35): only inflation produces false drivers, and power is gate 1. The
median-based lambda of ActiveDriverWGS sits near 0.45 by construction: it is a one-sided count
test that gives p = 1 to elements without mutations and inverts the p-value of depleted elements,
so the null median p is about 0.65 instead of 0.5; EBM and ACAT inherit this. The observed runs
match their own nulls (observed / null lambda 0.83-0.96), and PCAWG likewise removed only inflated
methods and kept deflated ones (Supplementary Information section 7). `--null_lambda_band` keeps
the default `0.8,1.2`; its lower bound sets the `conservative` label only. Because the null
mirrors ActiveDriverWGS's own +/- 50 kb trinucleotide model, which its authors benchmarked, the
check mainly validates the EBM/ACAT consensus, the pipeline's caller set-up (fragmented catalogue,
sharded ActiveDriverWGS with FDR over all shards) and OncodriveFML. It cannot detect effects below
the 50 kb scale (CTCF-site hypermutation, APOBEC hairpins, mapping artefacts such as the two
elements above): those are what the variant flags and post-filters report. Cost: one observed run
per replicate (Liver-HCC-public with 3 replicates: 10 h, 1,773 CPU-h on Karakoram).

**The `excluded_for_inflation` label is advisory.** The pipeline does not remove a labelled method
from the combination; `docs/usage.md` gives the re-run that does. In the 57 calibration tables
produced up to December 2026 (repeats of a run included), no combined caller and no combination
received the label: ActiveDriverWGS, EBM and ACAT were `conservative` in all of them, and
OncodriveFML was `within_band` in 56 and `conservative` in one. The only assignment was the former
OncodriveCLUSTL summary described under "Opt-in callers" below, which was no verdict.

**Test profile.** The SYNTH-TERT fixture carries a chrM row, while the test FASTA covers chr5:1-1.4
Mb: the first test-profile run showed that the sites VCF for the gnomAD lookup must leave out
contigs absent from the FASTA index (bcftools sort stops on an undeclared contig). Fixed before
these runs; the germline columns of such rows are NA.

## Insertions and deletions (`--test_indels`): calibration

Runs of 2026-12-11 on the commit that added the indel null simulation: both callers, EBM, two null
replicates, criteria written before the runs. Cohorts: Liver-HCC-public (254 donors; 142,563
insertions and deletions of 20 bases or less next to 2,934,595 SNVs) and SYNTH-NC v3 (SYNTH-NC v2
plus 11,499 background indels at uniform positions and E7, an indel-only driver planted in 12 of 60
donors; `data/synth_nc_v3/` of the test-datasets repository). The null moves each SNV as before and
each indel to a position within +/- 50 kb with the same 5' and 3' neighbouring bases (the Broad
simulation of PCAWG, Rheinbay et al. 2020, Supplementary Information section 6).

| Cohort           | Method          | Null lambda (replicates 1, 2) | Null elements at q < 0.1 |
| ---------------- | --------------- | ----------------------------- | ------------------------ |
| Liver-HCC-public | ActiveDriverWGS | 0.449, 0.455                  | 0, 0                     |
|                  | OncodriveFML    | 0.993, 0.997                  | 0, 0                     |
|                  | EBM             | 0.547, 0.549                  | 0, 0                     |
| SYNTH-NC v3      | ActiveDriverWGS | 0.497, 0.483                  | 0, 0                     |
|                  | OncodriveFML    | 0.946, 0.981                  | 0, 0                     |
|                  | EBM             | 0.522, 0.553                  | 0, 0                     |

- **OncodriveFML on the elements that hold an indel.** Over the elements with at least one null
  indel, the OncodriveFML lambda is 1.188 and 1.172 in Liver-HCC-public (16,518 and 16,410 elements;
  0.994 and 0.990 over the elements without one) and 1.263 and 1.268 in SYNTH-NC v3 (1,553 elements
  each; 1.023 and 0.985 without). The limit set beforehand was 1.2, so SYNTH-NC v3 fails it and
  `--test_indels` stays off by default. The smallest q among these elements is 0.26 and 0.39, so the
  inflation produced no false discovery here. A likely reason is the way OncodriveFML scores an
  indel: the highest substitution score over its length, compared with single substitutions.
- **Power.** With `--test_indels`, E7 is recovered (ActiveDriverWGS p 3.4e-17, OncodriveFML p 1e-06,
  consensus q 2.9e-16); without it, E7 is not (q 1). The five planted SNV drivers and the decoy are
  significant in both runs, and no other element is.
- **Liver-HCC-public, observed.** 46 elements at consensus q < 0.1 with indels against 38 without;
  34 are shared, 12 are gained and 4 are lost (their q moves from 0.0996 to 0.12-0.21; none holds an
  indel). Eleven of the 12 gained elements hold indels, among them the ALB 3' UTR (58 patients with
  an indel, 68 % of its indels 2-5 bases long, against 14.3 % in the cohort), the ALB splice sites
  (90 %), the TF 3' UTR (36 patients, 79 %), the SELENOP 3' UTR (93 %) and the SERPINA1 3' UTR. PCAWG
  found the same pattern in ALB and other highly expressed, tissue-specific genes and attributed it
  to a transcription-associated indel process, not to selection (Rheinbay et al. 2020).
- **Indel-process check on these runs** (`indel_process/`, the per-gene test of PCAWG). In
  Liver-HCC-public 16 genes are flagged, among them ALB (433 indels, 60 % of 2-5 bases against 14.6 %
  over all genes), TF, MIR122HG, SELENOP and its neighbour CCDC152, CPS1, CYP3A5, ADH1B and FGA. Six of
  the 46 significant elements overlap a flagged gene. The ALB 3' UTR and the ALB splice sites are
  `flagged`: ALB stays flagged without their own indels. The TF, SELENOP and MAB21L4 3' UTRs and the
  MIR122HG lncRNA element are `flagged_only_with_element`: their gene is flagged by the published
  test, but not once the element's own indels are left out (for MIR122HG the element is most of the
  gene). The MAB21L4 3' UTR holds one identical indel in five patients and the MIR122HG element one
  site shared by 23 patients. In SYNTH-NC v3 no gene is flagged and the planted indel driver E7 is
  `not_flagged`.
- **Limit of the null.** The moved indels leave the repeats in which most real indels lie: 17.9 % of
  the Liver-HCC-public indels sit in a run of seven or more copies of their own sequence, 0.2 % of
  the null indels do. The null therefore does not test whether repeat-rich elements give false
  positives.

## FDR within element classes (`--fdr_scope class`)

Computed on 2026-12-12 from the stored consensus tables of the runs above (the eight real cohorts
and SYNTH-NC of the re-baseline on the PCAWG-style catalogue, SNVs only; Liver-HCC-public and
SYNTH-NC v3 with `--test_indels`) and of their null replicates, with the design and the criteria
written before the computation. The p-values are those of the stored runs; only the list over which
Benjamini-Hochberg is applied differs (15 classes of the catalogue against all elements).

- **Null replicates.** 25 neutral cohort copies (seven cohorts with three replicates, two with two),
  375 class lists. 8 lists (2.1 %) hold a null element at q < 0.1; a calibrated list is expected to
  do so in about 10 % of cases, and the criterion was the 95th percentile of that expectation (47
  lists). No class of a cohort holds a null element in all its replicates. Classes with a null
  element: CTCF binding sites 2, lncRNA promoters 2, small RNAs 2, 5' UTRs 1, splice sites 1.
- **False elements per run.** A null copy holds a null element at q < 0.1 in 8 of 25 copies under
  `class` and in 1 of 25 under `cohort`, never more than one. Each list is conservative, but a run
  holds 15 lists, so a cohort without drivers shows one false element in about a third of runs.
  PCAWG had one list per element type for all cohorts together; the lists here are per class and
  cohort.
- **Planted drivers.** SYNTH-NC v3 with indels: the seven planted elements are significant under
  both scopes (the weakest, E5: q 0.052 pooled, 0.022 within enhancers) and no other element is.
- **Significant elements, cohort scope to class scope (gained, lost).** CLLE-ES 13 to 14 (1, 0);
  ESAD-UK 34 to 49 (16, 1); LIRI-JP 37 to 49 (12, 0); Liver-HCC-public 38 to 44 (10, 4); MALY-DE 81 to
  91 (13, 3); MELA-AU 212 to 370 (177, 19); PACA-CA 2 to 5 (3, 0); PRAD-CA 4 to 5 (1, 0); SYNTH-NC 6
  to 6; Liver-HCC-public with indels 46 to 46 (8, 8). The lost elements are mostly enhancers, the
  largest class (235,207 elements); the gained ones are in the smaller classes.
- **Melanoma.** 139 of the 177 elements gained in MELA-AU are core promoters and 38 are 5' UTRs,
  the classes that hold the UV-related promoter hotspots; the pipeline has no mutational-process
  rule yet, so most of this gain is probably not selection.
- **Benchmark elements.** Of the 16 PCAWG benchmark elements matched to the catalogue in six cohorts,
  8 are significant under `cohort` and 9 under `class`: the ZSWIM6 promoter in MELA-AU is gained
  (q 0.26 to 0.017) and none is lost. The SDCCAG8 promoter in ESAD-UK moves from q 0.21 to 0.47 and
  is no longer within 0.25.
- **Not shown.** The cohorts were not re-run: the numbers are a re-computation of the
  q-values from stored p-values, which is exact for this change. The regression references are
  still those of the cohort scope until the re-baseline.

## Pooled cohorts and the cross-cohort summary (`--pooled_cohorts`)

Checked on 2026-12-13 and 2026-12-14 on Karakoram, with the design and the criteria written before
the code. A pooled cohort is analysed like a cohort, so the checks are about how the pool is formed
and about the summary; the callers and the combination are those validated above.

- **Default identity.** The test profile (one cohort, no pool) on the commit before this change and
  with it: the 27 published result files are byte-identical and so are the MultiQC data tables
  (MultiQC's own `llms-full.txt` differs in the command line, the output path and the time stamp).
- **A pool equals the merged cohort.** The 30 donors of the test cohort were split into two cohorts
  of 15, and the whole cohort was run as a third. The pool of the two halves has the same rows as
  the whole cohort, and the ActiveDriverWGS, OncodriveFML and ACAT p-values and the consensus q of
  the pool and of the whole cohort are identical on all six elements (largest relative difference
  0). ACAT decides in this test because each half has two elements tested by both callers, too few
  for the EBM covariance.
- **Donor rule over the pool.** A donor map gives one sample of each half the same donor. Both are
  kept in their own cohort; in the pool the second is removed, as in the whole cohort (448 rows
  instead of 463). The pool's `sample_filter.tsv` has `rule` `none`: the hypermutator rule is not
  applied a second time.
- **Checks before any task.** Eight pool tables covering the six `POOL_*` codes each stop the run
  with no task started.
- **Cross-cohort summary.** A separate recomputation from the consensus tables alone agrees with
  the elements table, the long table and the MultiQC counts on the fixture run (one element, four
  rows) and on the seven stored consensus tables of the PCAWG benchmark cohorts (the re-baseline on
  the PCAWG-style catalogue; q-values over the cohort, as in those runs). There, 365 elements are
  significant in at least one cohort and 13 in two or more; the WDR74 CTCF site
  (`CTCF_binding_site_ENSR00000431853`) is significant in four (CLLE-ES, LIRI-JP, MALY-DE, PRAD-CA).
  Significant elements that are significant in no other of the seven cohorts: CLLE-ES 4 of 13,
  ESAD-UK 30 of 34, LIRI-JP 31 of 37, MALY-DE 72 of 81, MELA-AU 211 of 212, PACA-CA 1 of 2, PRAD-CA
  3 of 4.
- **One pool on real data.** The re-baseline of task 1.7 (above) ran the pool `Digestive`
  (ESAD-UK, LIRI-JP and PACA-CA) with the null calibration. OncodriveFML λ is within the band and
  ActiveDriverWGS and EBM are conservative, but the pool fails the null gate in one replicate each for
  OncodriveFML and EBM (2 null elements at q < 0.1), and its pool-only elements include none of
  PCAWG's digestive-tract hits. One pool is not enough to call pooling calibrated: run the null
  calibration on a pool before its results are interpreted.

## Options of the null simulation (`--null_exclude_drivers`, `--null_min_distance`, `--null_indel_model`)

Checked on 2026-12-14 on Karakoram, with the design and the criteria written before the code and
the amendment of the repeat model written before any comparison run. The three options are off by
default. Each comparison below uses the stored null replicates of the same cohort as reference
(same seeds, same parameters; Broad indel design, no exclusion, no minimum distance), and the gate
of the null calibration (at most one element at q < 0.1 per replicate and method) is applied to
every new design. The q-values are over the cohort (`--fdr_scope cohort`), as in the stored runs.

- **Default identity.** With the options off, the null tables and summaries of six stored
  replicates (PACA-CA, SYNTH-NC v3 and Liver-HCC-public, two each) are reproduced byte for byte.
  The test profile on the commit before this change and with it: the 27 published result files and
  the 5 MultiQC data tables are identical. In the three comparison runs with the observed run
  compared (PACA-CA, Liver-HCC-public, SYNTH-NC v3 with indels), the observed combined p-values are
  identical on every element.
- **PCAWG Sanger steps 1 and 3, PACA-CA (2 replicates).** `--null_exclude_drivers` removes 8,154
  of 675,139 SNVs (1.2 %; CDS of GENCODE v50, TERT promoter, NEAT1, MALAT1) before the move, and
  `--null_min_distance 50` drops 1,549 and 1,607 moved SNVs. λ, stored to new: ActiveDriverWGS
  0.430 to 0.457 and 0.439 to 0.452; OncodriveFML 0.971 to 0.965 and 0.930 to 0.982; EBM 0.542 to
  0.533 and 0.494 to 0.516. One null element at q < 0.1 in the second replicate for
  ActiveDriverWGS and EBM (stored: none); the gate passes.
- **PCAWG Sanger steps 1 and 3, SYNTH-NC v3, SNVs only (2 replicates).** 2,928 of 230,047 SNVs
  excluded (1.3 %); 329 and 327 dropped by the minimum distance. λ, stored to new: ActiveDriverWGS
  0.505 to 0.341 and 0.530 to 0.394; OncodriveFML 0.932 to 1.056 and 1.037 to 1.076; EBM 0.575 to
  0.465 and 0.545 to 0.638. No null element at q < 0.1. The shifts go in opposite directions for
  the two callers; two replicates do not show whether they are systematic.
- **Repeat-matched indel null, correctness.** In Liver-HCC-public, null indels of 20 bases or
  less lying in a run of 7 or more copies of their own sequence: 16.4 % in both replicates
  (observed 17.9 %; Broad design 0.2 %). 5,570 of 148,488 indels (3.8 %) have no repeat-matched
  position other than their own and move by the Broad rule (4,490 in a repeat, 1,080 others).
- **Repeat-matched indel null, Liver-HCC-public (2 replicates, `--test_indels`).** λ over all
  null elements changes by less than 0.01 for every caller and combination. No null
  element at q < 0.1. λ over the elements that hold a null indel, Broad to repeat: OncodriveFML
  1.188 to 1.173 and 1.172 to 1.129; ActiveDriverWGS 1.579 to 1.548 and 1.533 to 1.533.
- **Repeat-matched indel null, SYNTH-NC v3 (2 replicates, `--test_indels`).** No null element at
  q < 0.1. 143 of 11,511 indels move by the Broad rule (27 in a repeat, 116 others). λ over the
  elements that hold a null indel (about 1,400 elements), Broad to repeat: OncodriveFML 1.263 to
  1.284 and 1.268 to 1.439.
- **Interpretation, fixed before the runs.** Repeat-rich elements would have been reported as a
  source of false indel hits if, under the repeat model, a replicate and method had more than one
  null element at q < 0.1 or OncodriveFML's λ over indel-holding elements in Liver-HCC-public
  exceeded 1.2. Neither happened: the repeat-matched null shows no excess of null hits in
  repeats. The inflation of OncodriveFML on indel-holding elements is reduced only slightly by
  matching the repeat context, so it does not come mainly from repeats, and `--test_indels` stays
  off by default.
- **Not decided here.** The defaults are unchanged. Whether the PCAWG Sanger steps or the repeat
  model become the default will be decided at the next re-baseline, with more replicates.

## Opt-in callers: OncodriveCLUSTL and `--consensus_callers`

Branch `feat/new-callers` on Karakoram, SYNTH-NC `test_full`. Run A: `--run_oncodriveclustl true
--run_null_calibration true --null_replicates 3` (job 390177; 446 tasks, 104.5 CPU-h). Default-identity
and resume runs, all from one launch and work folder: D, dev at the merge-base `abcbe40` with
defaults (jobs 390406 and 390555, resumed after a scheduler stop); E, the branch (`430cb65`) with
defaults from its own checkout (job 390556, effectively fresh: 3 of 403 tasks reused); E2, the branch
checked out in D's worktree with defaults, `-resume` (job 390602); F2, the same with
`--run_oncodriveclustl true`, `-resume` (job 390603). Comparisons cover every published file except
`pipeline_info/` and the MultiQC report, plots, log, JSON, parquet and source lists (146 files).

**Default identity.** Two fresh runs of the same code already differ in bytes. They differ in the
`##` header lines of the bcftools outputs (command and date), in the tabix index of a VCF whose header
changed length, and in the row order of `consensus/intermediate/<cohort>.matched.tsv` (csvtk join). So
the reference is the fresh dev run D, and two comparisons are made:

| Comparison                                        | Byte-identical | Different | Different after normalisation                                           |
| ------------------------------------------------- | -------------- | --------- | ----------------------------------------------------------------------- |
| E2 (branch, defaults, `-resume` D) vs D           | 146 of 146     | 0         | 0                                                                       |
| E (branch, defaults, fresh) vs D                  | 30 of 146      | 116       | 55, all `harmonisation/vcf/*.pass.vcf.gz.tbi`; their VCFs are identical |
| D (dev, fresh) vs the Step 7 results (dev, fresh) | 32 of 146      | 114       | 53, all `*.pass.vcf.gz.tbi`                                             |

Normalisation drops the `##` lines (60 VCFs) and sorts the `matched.tsv` rows (1 file). The consensus
table is byte-identical in D, E, E2 and the Step 7 run (md5 `6f9ef619a74556c51e48be57b393fd2f`).
In E2 the 13 tasks that ran again are COMBINEPVALUES (its script and command changed: `--callers`) and
the 12 tasks downstream of its consensus table. Their outputs are byte-identical to D's.

**Task hashes.** Nextflow 25.10 names every `eval()` output `nxf_out_eval_<n>` from one counter
over the pipeline's process definitions, and the name enters the task hash
(nextflow-io/nextflow#7572). A new module with an `eval()` output therefore renames the outputs of
later modules and `-resume` re-runs them. The first version of this branch had three nf-core
`gawk`/`bedtools intersect` helper processes for the OncodriveCLUSTL prefilter. Its run A matched D's
`eval` output names in 4 of 34 processes, and a default run resumed from A reused 1 of the 387 tasks it started.
ONCODRIVECLUSTL now emits its version with `env()` and prefilters inside its task
(`bin/oncodriveclustl_prefilter.py`). The branch's default run matches D's `eval` names in 33 of 33
processes, and E2 reuses 390 of 403 tasks. Enabling OncodriveCLUSTL on a resumed default run (F2)
reuses 389 of 405 tasks: ActiveDriverWGS, OncodriveFML and every task upstream stay cached. The 16
that run are ONCODRIVECLUSTL, its HARMONIZECALLS, ANCHOR_JOIN, COMBINEPVALUES and the 12 consensus
consumers. A resume also needs the same checkout path: staged `projectDir` assets are hashed by path,
size and modification time, so E, from another worktree of the same commit, reused 3 tasks.

**Prefilter.** OncodriveCLUSTL analyses only elements with at least `-emut` SNVs, and its run time
grows with the size of the regions file, so the task passes only the rows of those ids. On SYNTH-NC
and its three null replicates, `bin/oncodriveclustl_prefilter.py` writes the same bytes as the
earlier `gawk` + `bedtools intersect -c` + `gawk` path. It keeps 3,088, 3,195, 3,227 and 3,219 of
544,737 ids (4,700-4,938 of 595,725 rows) in 2 s with 0.34 GB maximum RSS. F2 (prefilter in the
task) and A (helper processes) give the same OncodriveCLUSTL tables and the same consensus.

**SYNTH-NC: OncodriveCLUSTL reported alongside.** Cutting the two carried columns
(`p_oncodriveclustl`, `q_oncodriveclustl`) from the consensus of A or F2 leaves the default consensus
(md5 `6f9ef619a74556c51e48be57b393fd2f`; EBM parameters identical). OncodriveCLUSTL analysed 3,088
elements and tested 36; an element is tested only if it has an observed cluster. Two of the 36 are at
q < 0.1. Its tables are identical to the design prototype's (md5 `d4cd8ad7c4f4f71386680b0c68e244ee`,
clusters `64dd8852938a1c7339013bd834c53f60`).

| Planted (design)                                   | SNVs | Clusters (clustered SNVs) | OncodriveCLUSTL p | q      | Rank of 36 tested | Consensus rank (EBM q) |
| -------------------------------------------------- | ---- | ------------------------- | ----------------- | ------ | ----------------- | ---------------------- |
| E1 `promoter_ENSR00000746745` (TERT hotspots)      | 18   | 2 (18)                    | 3.75e-5           | 0.0014 | 1                 | 1 (6.5e-32)            |
| E2 `enhancer_ENSR00001140199` (top-CADD positions) | 14   | 3 (13)                    | 0.0055            | 0.099  | 2                 | 2 (1.7e-28)            |
| E3 `enhancer_ENSR00000839370` (random positions)   | 10   | 0                         | not tested        |        |                   | 4 (1.5e-15)            |
| E4 `enhancer_ENSR00001144769` (4 top-CADD SNVs)    | 4    | 1 (4)                     | 0.23              | 0.33   | 23                | 5 (7.8e-9)             |
| E5 `enhancer_ENSR00001173236` (random positions)   | 3    | 0                         | not tested        |        |                   | 8 (0.31)               |
| E6 `enhancer_ENSR00001022568` (spectrum decoy)     | 12   | 1 (2)                     | 0.76              | 0.76   | 36                | 3 (3.3e-24)            |

OncodriveCLUSTL recovers the two planted elements whose SNVs cluster (E1, E2) and ranks the spectrum
decoy E6 last of the 36 tested. The consensus ranks E6 third. Burden at random positions (E3, E5) is
not a clustering signal. OncodriveCLUSTL complements the combined callers here and does not replace
them.

**Null calibration (OncodriveCLUSTL).** The median-p `lambda` of CALIBRATECALLERS is not defined for
OncodriveCLUSTL. Within the ActiveDriverWGS element set (expected count >= 1), OncodriveCLUSTL has a
p-value for 0, 1, 1 and 0 elements (observed run, nulls 1-3). Its former null summary (`lambda` 2.32
from two single elements, `excluded_for_inflation`) was therefore no verdict, and CALIBRATECALLERS no
longer reports a `lambda` or QQ points for it (S7A.41). It writes the null false-positive rate over
the elements OncodriveCLUSTL analysed instead, per run, in `null_calibration/<cohort>.null_fpr.tsv`
(and `null_fpr_oncodriveclustl` in `driver_evidence.tsv`). On the staged inputs of run A's
CALIBRATECALLERS task (observed and three null consensus tables, the four native OncodriveCLUSTL
tables), the new script reproduces the table below exactly; its `null_summary` row is 9,641
analysed, 94 tested, minimum p 0.014, 3 at p <= 0.05 (0.032), 0 at p <= 0.01, 0 at q < 0.1, `pass`.
The other methods' rows of `null_calibration.tsv` and `null_qq.tsv` are byte-identical to run A's
with the OncodriveCLUSTL rows removed.

| Run      | Analysed | Tested | Minimum p | p <= 0.05 | p <= 0.01 | q < 0.1 |
| -------- | -------- | ------ | --------- | --------- | --------- | ------- |
| observed | 3,088    | 36     | 3.75e-5   | 3         | 2         | 2       |
| null 1   | 3,195    | 30     | 0.014     | 3         | 0         | 0       |
| null 2   | 3,227    | 30     | 0.053     | 0         | 0         | 0       |
| null 3   | 3,219    | 34     | 0.057     | 0         | 0         | 0       |

No null element reaches q < 0.1; the gate allows at most one per replicate. Over all analysed null
elements, 3 of 9,641 are at p <= 0.05, with untested elements counted as p = 1. Over the 94 tested null
elements it is 3 (3.2%; binomial P(X >= 3) = 0.85 at a 5% rate), and none is at p <= 0.01.
OncodriveCLUSTL is not inflated on SYNTH-NC. This is one synthetic cohort: combining it
(`--consensus_callers`) still prints the opt-in warning until it passes calibration on real cohorts.

**Shards.** A used one shard (3,088 ids; `--oncodriveclustl_shard_size` 5,000). With seven shards of 500
ids (job 390252) the following are unchanged:

- the observed counts and scores (TOTAL_MUT, CLUSTERED_MUT, CLUSTERS, SCORE, LENGTH);
- the 36 tested elements and the 39 cluster coordinates;
- the two elements at q < 0.1, with q-values that are Benjamini-Hochberg over all shards.

The simulated p-values change with the layout, because each shard draws its own simulations from
`--seed`: 35 of 36 differ, by at most 0.48 in log10 (E1: 3.75e-5 with one shard, 1.25e-5 with seven).

**Run time.** ONCODRIVECLUSTL on SYNTH-NC takes 48.5 s, and each null replicate 44-54 s. The largest
single process uses 1.49 GB (`/usr/bin/time`, job 389973). Nextflow's process-tree `peak_rss` for the same
run was 1.3 GB in A and 9.3 GB in F2: it adds up the forked workers, whose shared pages count once per
worker, at its sampling times. `process_medium` allows 36 GB. For comparison, OncodriveFML takes 17.6
min and ActiveDriverWGS 26 min on the same cohort.

**OncodriveFML coordinates (S7A.14).** OncodriveFML 2.5.0 reads the START of its regions as 1-based when
it maps mutations, but queries its CADD background with 0-based half-open coordinates. With the
adapter's START = BED start (unchanged), the scored positions are exactly the BED interval. One extra 5'
base per fragment is mapped, but it has no score and is dropped (43 of 231,472 SYNTH-NC SNVs). START + 1
would drop the first base of every fragment from the background. The adapter is kept.

## MutEnricher calibration check

The pipeline does not run MutEnricher (QC-only) on the null replicates, so its calibration was
checked outside it. ESAD-UK (93 samples) on the PCAWG-style catalogue: the observed mutation table
and the three null replicates of the re-baseline above were projected to per-sample VCFs
(`benchmarks/table_to_vcfs.py`) and run in the pinned image with the module's command and options,
the pipeline's callable territory as mappable regions, once with the tool's default hotspot
thresholds (3 mutations from 2 samples) and once with 5 mutations from 3 samples (the latter: jobs
399448–399451). MutEnricher tests each of the 2,050,985 catalogue rows on its own.

| ESAD-UK: regions at the tool's FDR < 0.1                   | Null replicates 1 / 2 / 3 | Observed |
| ---------------------------------------------------------- | ------------------------- | -------- |
| Region (burden) test, `FDR_BH`                             | 0 / 0 / 3                 | 53       |
| Region + hotspot, `Fisher_FDR`, default hotspot thresholds | 630 / 600 / 685           | 2,112    |
| Region + hotspot, `Fisher_FDR`, 5 mutations from 3 samples | 4 / 7 / 8                 | 247      |

The region table is identical under both threshold settings. ActiveDriverWGS calls no element on the
same null replicates.

The hotspot test is the cause. MutEnricher 1.3.3 forms candidate hotspots from the data (the
minimum number of mutations, from the minimum number of samples, within 50 bp), tests each
candidate's own span with a binomial test as if the window had been fixed in advance, corrects over
the candidates only and Fisher-combines the result with the region p-value. On the null replicates
every candidate passed that correction: 775 of 775, 757 of 757 and 843 of 843 with the defaults, and
6 of 6, 7 of 7 and 6 of 6 with the stricter thresholds. The stricter thresholds are those Soltis et
al. 2020 state for their exome runs; they make chance candidates rare and do not calibrate the test,
and the number of chance candidates grows with the mutation burden (one cohort was tested). The
main text of Soltis et al. 2020 reports agreement with other tools and the recovery of the _TERT_
promoter in liver cancer, and no test on null data.

The module therefore publishes the region table as MutEnricher's result and the combined table as
exploratory, with the stricter hotspot thresholds (`conf/modules.config`).

## SigProfiler signature QC

**Reference.** SigProfilerMatrixGenerator 1.6.0 accepts only its own registered GRCh38 and checks
each chromosome file against a built-in checksum, so it cannot read the pipeline's FASTA. Its
GRCh38 (installed from the Alexandrov lab FTP, 1.8 GB) was decoded and compared with the pipeline's
`hg38.chr.fa` (md5 838cd9f56ca7d7dd345cb025d188c991): chr1-22, X and MT have the same lengths and
the same bases (the FASTA's 99 IUPAC ambiguity codes are N in MatrixGenerator's copy). On chrY,
2,778,693 positions are N in MatrixGenerator's copy and bases in the FASTA, all within PAR1
(chrY:10,001-2,781,479), whose sequence the FASTA also carries on chrX.

**Counting rules.** `bin/sbs96_matrix.py` applies the rules MatrixGenerator 1.6.0 showed on two
crafted inputs: single-base substitutions only; an exact duplicate row counted once; an SNV skipped
when its REF differs from the reference or a base from position - 2 to + 2 is not A, C, G or T
(MatrixGenerator reads that window for its SBS1536 context: an N at + 2 skips the SNV, an N at + 3
does not); an SNV next to another SNV of the same sample still counted (MatrixGenerator also
reports the pair as a doublet). The unit tests (`tests/test_sbs96_matrix.py`) cover each rule.

**Matrices.** MatrixGenerator 1.6.0 (on its reference) and `SBS96MATRIX` (on the FASTA) on the
cohort tables of the PCAWG-style re-baseline:

| Cohort           | Samples | SNVs counted (pipeline) | SNVs counted (MatrixGenerator) | Cells that differ                     |
| ---------------- | ------- | ----------------------- | ------------------------------ | ------------------------------------- |
| Liver-HCC-public | 254     | 2,934,595               | 2,934,595                      | 0                                     |
| MELA-AU          | 65      | 5,183,580               | 5,183,580                      | 0                                     |
| ESAD-UK          | 93      | 2,246,930               | 2,246,928                      | 2 (chrY:1,086,240 and 1,198,315 PAR1) |

The 96 rows come in MatrixGenerator's order and the samples are the same. `SBS96MATRIX` took 19-37 s
(1.8-2.7 GB); MatrixGenerator took 70-151 s after its reference install.

**Extraction.** SigProfilerExtractor 1.6.1 from a matrix needs no reference genome; it ran with no
network (`--containall`). Without `--cpu`, as in the nf-core module, it started one worker per core
of the 384-core node in a 16-CPU task (387 workers, about 105 GB) and made no progress; with the
task's CPUs a reduced extraction of Liver-HCC-public (1-4 signatures, 10 NMF replicates, 8 CPUs)
took 2 min 50 s and 4.8 GB. SigProfilerAssignment writes COSMIC plot templates on first use; the
module points `--volume` at a task folder because the image is read-only.

## Published-cohort validation (D42)

Runs of `d6346d1`, before the Phase 2 fixes; the re-baseline above gives the current benchmark numbers.

Pipeline commit `d6346d1`, default configuration (ActiveDriverWGS and OncodriveFML combined by EBM, the
annotation layers, `--allow_hg19_liftover`); all layers on for MELA-AU and ESAD-UK. Input: the PCAWG open
consensus MAF (GRCh37), one tumour per donor. Five cohorts were run; LIRI-JP and PACA-CA are older runs
(Step 6 and Step 3.14) scored the same way. The pass criteria were fixed before any run (D42). Truth sets:
the Rheinbay et al. 2020 (doi:10.1038/s41586-020-1965-x) Table 5 rows of each tissue and the headline
elements of the original ICGC papers, lifted to GRCh38 and matched to catalogue elements by overlap. An
element is powered with at least 3 input donors inside the published element.

| Cohort  | Donors | Reference papers               | Gate                                           | Result                                                                                                  |
| ------- | ------ | ------------------------------ | ---------------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| MELA-AU | 70     | Hayward 2017; Rheinbay 2020    | TERT promoter                                  | PASS: rank 1, consensus q 3.5e-6, 26 donors (54 published)                                              |
| ESAD-UK | 98     | Frankell 2019; Rheinbay 2020   | TP53TG1 enhancer                               | PASS: rank 28, q 9.9e-3, 9 donors (9 published)                                                         |
| CLLE-ES | 95     | Puente 2015; Rheinbay 2020     | WDR74 5' UTR                                   | PASS as fixed (rank 4, q 1.2e-5, 6 donors), but uninformative: PCAWG removed WDR74 for mapping problems |
| MALY-DE | 98     | Hübschmann 2021; Rheinbay 2020 | hsa-mir-142                                    | PASS: rank 24, q 1.5e-10, 13 donors (15 published)                                                      |
| PRAD-CA | 116    | Fraser 2017; Rheinbay 2020     | negative control: ≤ 5 consensus, none q < 1e-6 | FAIL: 6 consensus, minimum q 5.8e-25 (input artefacts, below)                                           |
| LIRI-JP | 261    | Fujimoto 2016; Rheinbay 2020   | none (recall only)                             | WDR74 and MED16 recovered, RMRP missed                                                                  |
| PACA-CA | 147    | Feigin 2017; Rheinbay 2020     | none (recall only)                             | 1 consensus element; Rheinbay found none                                                                |

**Recall.** Of the 13 powered Rheinbay elements in the five new cohorts, 7 are recovered (consensus q < 0.1),
2 are nominal and 4 missed (ZSWIM6 and RMRP promoters in MELA-AU, SDCCAG8 in ESAD-UK, RP5-997D16.2 in
PRAD-CA); with LIRI-JP, 8 of 17 are recovered, 1 is significant for one caller, 3 are nominal and 5 missed.
WDR74 needs care: PCAWG removed its 5' UTR and promoter after manual review because of mapping problems
(Rheinbay et al. 2020, main text), although the judgement column of Table 5 keeps the 5' UTR. It accounts for 2
of the 7 recovered elements (CLLE-ES and MALY-DE) and 1 of the 8 with LIRI-JP; without it, 5 of 11 are
recovered (5 of 14 with LIRI-JP). The WDR74 promoter element is consensus in five cohorts here, which fits a
recurrent artefact rather than a driver; the CLLE-ES gate is to be revised before any rerun.
PCAWG's external-evidence table (Supplementary Table 6) also lists conflicting evidence for two other gate
elements, TP53TG1 (unknown mutational process) and hsa-mir-142 (AID mutagenesis), and for NEAT1 and MALAT1
(transcription-associated mutagenesis); of its elements without conflicting evidence, only TERT is recovered here.

**Negative control.** Three of the six PRAD-CA consensus elements are a single position with one allele in
8–16 donors (chr2:123,542,446 A>T, chrX:84,712,544 T>G, chrY:16,918,840 T>A). In the PRAD-CA input at least
12 positions are called in 12–16 donors each, with variant allele fractions mostly 0.05–0.25 and support
from 2–3 of the 4 PCAWG callers: a project-specific calling artefact. Of these calls, only one chrX call occurs in another cohort (PACA-CA).
The pipeline has no evidence item that shows this pattern yet.

**Interpretation.** In MELA-AU 96 of 110 consensus elements are driven by OncodriveFML alone, mostly UV
promoter hotspots; ActiveDriverWGS removed 29 of the 70 donors as hypermutated, and its TERT promoter
count is 12 patients against 27 with a mutation in the element. In CLLE-ES and MALY-DE the top consensus
elements include somatic-hypermutation targets (CLLE-ES: IGH, BCL6, CXCR4; MALY-DE: BCL6 rank 1, BCL2 rank 12). These hits need interpretation before
being called drivers.

**Run integrity.** Evidence tables have 0 schema errors in every run. The fraction of tested elements with
p < 0.05 is 1.50–1.85% for ActiveDriverWGS and 4.46–6.12% for OncodriveFML (release Liver-HCC-public run:
1.86% and 4.80%). All-on consensus tables equal the default ones without the two OncodriveCLUSTL columns. The
MALY-DE run did not finish: MOTIFBREAKR (11,245 candidate SNVs) reached the 24 h limit twice; every discovery
and evidence output was published.

**Caveats.** The open subsets are smaller than the published cohorts (70 of Hayward's 183 melanomas, 98
PCAWG donors against Frankell's 551), so low-frequency elements are underpowered. Puente 2015 is closed
access (the PAX5 enhancer was tested as a locus window), and only a corrigendum of Fujimoto 2016 was
read. Regulatory Build elements can be larger than the published ones.

## OncodriveFML signature (A1)

The mutational signature OncodriveFML simulates with was chosen by a pre-registered experiment
(2026-11-17/18), not in advance. The arms differed only in the `[signature]` section of the
configuration: `none` (the earlier default); `complement` (the cohort's 96-channel signature,
strand-collapsed) normalised to whole-genome trinucleotide counts; `complement` without
normalisation; and `bysample` with normalisation. Each arm ran on MELA-AU, ESAD-UK, MALY-DE, PRAD-CA
and SYNTH-NC with two null replicates (pipeline `5f7ce9c`; ActiveDriverWGS identical across arms).
Criteria, in order: (1) OncodriveFML null λ within 0.8–1.2 in every cohort and at most one element at
q < 0.1 per null replicate; (2) the planted SYNTH-NC elements and the MELA-AU TERT promoter at
q < 0.1; (3) the nearest-neighbour negative elements and the three PRAD-CA artefact elements at
q < 0.1; then the simpler arm.

| Arm                                | Null λ: ESAD-UK, MALY-DE, MELA-AU, PRAD-CA, SYNTH-NC | Null elements at q < 0.1 (worst replicate) | (1)  |
| ---------------------------------- | ---------------------------------------------------- | ------------------------------------------ | ---- |
| `none`                             | 1.17, 1.01, 0.92, 1.01, 1.03                         | ESAD-UK 7, PRAD-CA 2                       | fail |
| `complement`, normalised (default) | 0.96, 1.00, 0.98, 1.08, 0.96                         | 0                                          | pass |
| `complement`, not normalised       | 0.84, 0.89, 0.89, 1.00, 0.86                         | ESAD-UK 2, PRAD-CA 1                       | fail |
| `bysample`, normalised             | 0.96, 0.99, 0.98, 1.07, 0.97                         | 0                                          | pass |

The two passing arms tie on (2) and (3). OncodriveFML alone recovers the planted E2 and E4 in every
arm, and not the MELA-AU TERT promoter (q 0.91 and 0.89; the combined EBM q is 3.4e-8 and 2.9e-8). None
of the 220 nearest-neighbour negatives reaches q < 0.1, and one of the three PRAD-CA artefacts does, in
every arm. `complement` is the simpler of the two. OncodriveFML significant elements, `none` to
`complement`: MELA-AU 241 to 110, ESAD-UK 25 to 20, MALY-DE 14 to 13, PRAD-CA 1 to 1.

Until this experiment the module also passed `--sequencing wgs`, which in OncodriveFML 2.5 overrides
`[signature] normalize_by_sites` with `whole_genome`; the module no longer passes it, and the
configuration sets the normalisation. Rerunning the SYNTH-NC OncodriveFML task this way gives output
byte-identical to the `complement` arm above.

## Component checks against independent re-implementations

Each component checked against something computed independently of the pipeline (2026-11-12, `d6346d1`).
The multiple-testing and intersection checks cover the five validation cohorts above (531,038–542,134
tested elements each); the motif check uses MELA-AU.

| Component                           | Independent reference                                                                                                                                                | Result                                                                                                                                                                                                                                 |
| ----------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| ActiveDriverWGS wrapper             | The package README example (ATM, MYD88, NOTCH1; hg19), run through `bin/run_activedriverwgs.R` (`benchmarks/activedriverwgs_readme.R`)                               | The authors' direct call and the wrapper at shard sizes 5000 and 1 reproduce every printed value (ATM p 0.002092488, MYD88 0.003309630, NOTCH1 0.004964277; observed 2/1/2; FDR 0.004964277); the wrapper tables equal the direct call |
| ActiveDriverWGS module on real data | A direct `ActiveDriverWGS()` call on inputs prepared in R from the CLLE-ES mutation table and the catalogue (27 element ids, including WDR74 and both PAX5 elements) | p-value, observed and expected counts equal for all 27                                                                                                                                                                                 |
| Multiple testing                    | Benjamini–Hochberg recomputed from the p-values of each consensus table                                                                                              | `q_activedriverwgs`, `ebm_q`, `acat_q` within relative 1e-12; `consensus_q` = `ebm_q`; `is_consensus` = `consensus_q` < 0.1; 0 decisions change                                                                                        |
| Element–mutation intersection       | SNVs per element counted from the mutation table                                                                                                                     | OncodriveFML's SNV count equals the bedtools count `(start, end]` for every element; ActiveDriverWGS's `element_muts_obs` equals distinct patients in `[start, end]` after its hypermutator filter for every element                   |
| Motif disruption                    | TERT C228T and C250T create an ETS site                                                                                                                              | Both are `gain` for ETS factors (C228T: ELK4, fold 43.7; C250T: ELF4, ELK4, ELF2); GABPA is not among the called factors at this threshold                                                                                             |

The nf-tests `tests/activedriverwgs_shards.nf.test` (shard size and element boundary on the fixture) and
the recomputed Benjamini–Hochberg assertions of `modules/local/combinepvalues/tests/main.nf.test` keep these
checks.

**ActiveDriverWGS behaviours found by these checks.**

- **Hypermutated samples.** ActiveDriverWGS drops samples with more than 3,000 × `filter_hyper_MB` (30)
  mutations before testing: 29 of 70 MELA-AU donors (its SNVs fall from 7,767,405 to 1,270,852), 2 of 98
  ESAD-UK, 1 of 98 MALY-DE, none in CLLE-ES and PRAD-CA. EBM therefore combines p-values computed on
  different donor sets in such cohorts.
  Since the cohort filter (`--hypermutator_filter`, applied once before every caller), this filter is off by
  default (`--adwgs_filter_hyper_mb`); the figures above describe the validation commit d6346d1.
- **Coordinates.** The module passes the BED start unchanged, and ActiveDriverWGS builds closed 1-based
  ranges (`IRanges(start, end)`), so the base 5' of each BED fragment is counted: 46–386 elements per cohort
  count more patients than with bedtools semantics. The package's own `prepare_elements_from_BED4` does the same.
  Since C5 the module passes BED start + 1, so ActiveDriverWGS tests the BED interval; the counts above describe the
  validation commit d6346d1.
  OncodriveFML (above) counts exactly the BED interval.
- **SNVs only in the validated runs.** With the default `--test_indels false` the module passes SNVs, and OncodriveFML's configuration excludes indels too (`[[indels]] include = False`), so no indel reaches either caller. On the
  ActiveDriverWGS README example (hg19), run with the pipeline's image, all rows reproduce the README p-values (ATM
  0.002092, MYD88 0.003310, NOTCH1 0.004964), and SNV-only input moves NOTCH1 to p = 1 (its two mutations are
  deletions) and ATM to 0.047. `--test_indels` passes indels to both callers (`docs/usage.md`); its calibration
  on null data is not part of the runs reported here.

## Recorded differences from the baseline

- **Candidate rows** come from every fragment of a significant element; the baseline located them by
  the last fragment only (2 extra rows under ACAT, in `enhancer_ENSR00000371308`).
- **Nearest gene** distances are measured from the midpoint of the element span (changes only for
  fragmented elements).
- **Ensembl VEP** 116.3 instead of 116.2: no consequence differs.
- **Liftover** with Picard LiftoverVcf instead of pyliftover: the same SNV set; four deletions that
  pyliftover lifted are rejected (chain gap or unmapped anchor).
- **Duplicate indel representations** in a mutation table are left-aligned to one record by
  `bcftools norm` (75 deletions and 1 insertion in Liver-HCC-public).
- **ActiveDriverWGS** in its image instead of a site R install: relative 1.1e-13.
- **ACAT** from the package instead of an in-house implementation: within the recorded bounds.
- **ACAT near p = 1** amplifies the ActiveDriverWGS image difference to at most 1.01e-8 in an ACAT p-value (release runs), with no change of any q-value, set or rank.
- **Null calibration band**: `--null_lambda_band 0.8,1.2`, one-sided; a lambda below 0.8 is
  reported as `conservative`, never as a failure.

## Phase 1 input and opportunity checks

The development fixture tests engineering behaviour only. Eight synthetic pairs include a donor with no variants. Of 49 unique validated SNVs, 42 are inside the 58,400-base intersection. A completely uncallable element is excluded from caller input. A separate 100-base fixture checks unions, SBS counts, callable-only draws and fixed-rate units. No caller is validated for selection or calibrated discovery by these checks.

Reproduce with `pytest tests/test_strict_snvs.py` and `nf-test test --ci --profile test_strict,singularity tests/strict_snvs.nf.test`. The four-tier comparison checks canonical, MAF, VCF and Sarek encodings against the same 42 events. The one-thread exploratory caller comparison uses relative tolerance 1e-10 and absolute tolerance 1e-14. Test data and outputs used to design these checks are development data.

The [VCF specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf) defines genotype allele indices and the distinction between PASS and unapplied filters. The [SEQC2 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532138/) motivates independent high-confidence call and territory assessment. [PCAWG](https://www.nature.com/articles/s41586-020-1965-x) motivates separating putative drivers from mapping and mutational-process confounding. No independent patient callability study or statistical qualification was conducted.

### Public download smoke test

The `download_pipeline.yml` workflow downloads the immutable PR head commit (or the checked-out commit of the manually selected branch) and runs `test_strict,singularity` from the downloaded directory. It checks the locked fixture's sequence identity, 42 eligible SNVs, seven mask exclusions, 58,400 common bases, exploratory native results and negative publication qualification. The container cache count must remain unchanged across execution. This is an engineering smoke test, not a calibration or driver-discovery benchmark. It neither enables OncodriveFML nor supplies private registry credentials; authorised OncodriveFML tests remain separate.

### Closeout safeguards

Review the [benchmark protocol](../benchmarks/README.md#reviewed-region-concordance) before interpreting historical comparisons. Unit tests cover negative qualification, masks, allele evidence, fragment boundaries and coding subtraction. Independent verification uses [BEDTools subtraction](https://bedtools.readthedocs.io/en/latest/content/tools/subtract.html) and intersections. A fixture, a historical match or a nominal q-value cannot establish clinical or statistical validity. Real patient callability and caller calibration are separate research milestones.

## Synthetic review probe

The separate [caller diagnostics](caller_audit.md) include fabricated status records and private synthetic controls. The order and boundary counterexamples remain unresolved. These checks do not qualify the exploratory pipeline for driver discovery.

In a pinned synthetic regression, all 14 ActiveDriverWGS configurations gave byte-identical result and untested-ID files across the original runner and both audit settings within each configuration. In one configuration a singleton shard failed, changing the available adjustment family relative to the joint run. The audit retains this failure. Three independent preloaded starts were clean. The cause of two stack warnings during cold lookup remains unresolved.

For the seven-ID OncodriveFML fixture, a boundary-only candidate changed the allocation of random seeds. With fixed external weights, four of five reported p-values and three of four adjusted values differed between the matched presentations. These are reproducibility checks on synthetic examples. Neither the magnitude of population bias nor the behaviour of other versions follows from them.
