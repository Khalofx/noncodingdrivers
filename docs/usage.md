# khalofx/noncodingdrivers: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

The pipeline tests every element of a non-coding element catalogue for an excess of somatic
mutations in a cohort and explains the significant elements. Its inputs are pre-called somatic
variants on GRCh38 (VCF, nf-core/sarek output or MAF) and a reference set described by a datasheet.
Nothing in the pipeline filters a mutation or changes a p-value after the combination step: the
variant flags, post-filter flags, null calibration and annotation layers add files beside the
consensus table.

## Samplesheet input

The samplesheet is a comma-separated file with a header row. Each row is one input file of a
cohort. Rows with the same `cohort` are merged into one cohort mutation table before the callers
run.

```bash
--input '[path to samplesheet file]'
```

| Column          | Description                                                                                                                                                     |
| --------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`        | Row identifier (`[A-Za-z0-9._-]`). For `vcf` and `sarek` rows it is also the sample name in the cohort table.                                                   |
| `entry`         | `vcf`, `sarek` or `maf` (below).                                                                                                                                |
| `cohort`        | Cohort the row belongs to; empty makes the row its own cohort.                                                                                                  |
| `donor`         | Optional, `vcf` and `sarek` rows: the donor (patient) of the sample; one sample per donor is kept ([sample filters](#sample-filters-donors-and-hypermutators)). |
| `cancer_type`   | Optional label. `--pooled_cohorts` can select cohorts by it ([Pooled cohorts](#pooled-cohorts)).                                                                |
| `assembly`      | `GRCh38` (default) or `hg38`; `GRCh37` or `hg19` for rows lifted to GRCh38 (with `--allow_hg19_liftover`).                                                      |
| `vcf`, `index`  | `vcf` and `sarek` rows: bgzipped VCF (`.vcf.gz`) and optional `.tbi`/`.csi`.                                                                                    |
| `maf`           | `maf` rows: MAF (`.maf` or `.maf.gz`), one or many tumours.                                                                                                     |
| `vcf_tumour_id` | Tumour column of a multi-sample VCF; required for `sarek` rows.                                                                                                 |
| `mutations`     | Internal: the canonical-table tier used by the test profile and the regression gates. It is not supported for analyses; leave it empty.                         |

### Entry tiers

- **`vcf`**: one sample's somatic calls. A VCF with several sample columns needs `vcf_tumour_id`.
- **`sarek`**: a tumour/normal VCF (for example nf-core/sarek output); `vcf_tumour_id` names the
  tumour column.
- **`maf`**: a MAF with any number of tumours (`Tumor_Sample_Barcode`); each tumour becomes one
  sample. Characters outside `[A-Za-z0-9._-]` in barcodes become `_`.

Every row goes through `INPUT_HARMONISATION`: contig names are mapped to UCSC names, maf rows are
converted with maf2vcf.pl, GRCh37/hg19 rows are lifted with Picard LiftoverVcf, then bcftools
normalises (multiallelic records split, indels left-aligned, records whose REF disagrees with the
FASTA dropped) and keeps PASS or missing-FILTER records on chr1-22, X and Y. The records are
written to the cohort table `sample chrom pos ref alt vtype`: deletions start at their first
deleted base with `alt` `-`, insertions sit on the base before them with `ref` `-`, and `vtype` is
`SNP`, `DNP`, `TNP`, `ONP`, `INS` or `DEL`. The per-sample PASS VCFs are published under
`harmonisation/vcf/` and are what MutEnricher (`--run_mutenricher`) reads.

### Assembly check

Every row is checked against the FASTA of its declared assembly before anything else reads it (EBI
`vcf_assembly_checker`). A row in which fewer than `--assembly_min_match` (default 0.99) of the REF
alleles match stops the run with `ASSEMBLY_MISMATCH`; for maf rows the check reads the MAF SNVs
themselves. A row with fewer than `--assembly_min_records` (default 50) checkable SNVs keeps its
declared assembly with an `ASSEMBLY_LOW_EVIDENCE` warning. Summaries are published under
`harmonisation/assembly_check/`.

GRCh37/hg19 rows stop the run with `ASSEMBLY_NOT_ENABLED` unless `--allow_hg19_liftover true` is
set; they then need the hg19 FASTA (`HG19_FASTA_MISSING` otherwise) and the chain (see
[references](references.md)). Rejected liftover records are published under
`harmonisation/liftover_rejects/`. Lifted rows are labelled as such in the evidence table
(`native_or_lifted`). The UCSC chain (`hg19ToHg38.over.chain.gz`, `--liftover_chain`) is staged by
you and is not open data: UCSC makes chain files free for non-commercial use by independent
researchers and nonprofit organisations only; commercial use needs a UCSC licence, and a copy you
redistribute must carry UCSC's liftOver README (see [references](references.md#liftover-chain)).
The chain fixture of the test-datasets repository is a real UCSC-derived file under the same terms.

```csv title="samplesheet.csv"
sample,entry,cohort,cancer_type,assembly,mutations,vcf,index,maf,vcf_tumour_id
D01,vcf,LIVER,HCC,GRCh38,,D01.vcf.gz,D01.vcf.gz.tbi,,
D02,sarek,LIVER,HCC,GRCh38,,D02.mutect2.filtered.vcf.gz,D02.mutect2.filtered.vcf.gz.tbi,,D02_T
pcawg_liver,maf,LIVER,HCC,hg19,,,,liver.hg19.maf.gz,
```

## References

The GRCh38 reference set comes from the datasheet `assets/references/GRCh38.yml`: the analysis
FASTA (UCSC names), the CDS-excluded element catalogue, the GENCODE v50 GTF, the Ensembl VEP 116
cache, the ENCODE peak files, the OncodriveFML genome, the variant-flag masks and the gnomAD
archive, each with its checksum. Set `--reference_base` to the folder holding the files, or give
each file explicitly; an explicit parameter wins over its datasheet value. See
[references](references.md) for the checksums and the recipes that build each asset. CADD is never
in the datasheet: it is supplied by the user (`--oncodrivefml_score`).

## Sample filters: donors and hypermutators

Two filters are applied once, to the cohort table, before any caller runs; every caller, the null
calibration, the variant flags and the signatures then read the same samples.

### One sample per donor

Driver tests count how many patients carry a mutation in an element, so each sample should come
from a different patient. When donor information is given, one sample per donor is kept: of the
samples of one donor, the first in alphabetical order (IntOGen). Without donor information every
sample is its own donor and nothing is removed.

- `vcf` and `sarek` rows (one sample each): the samplesheet column `donor`.
- `maf` and `mutations` rows (which can hold several samples): `--donor_map`, a TSV with the columns
  `sample` (the tumour sample name, e.g. the MAF `Tumor_Sample_Barcode`) and `donor`. A `donor`
  value on such a row stops the run (`DONOR_COLUMN_MULTISAMPLE`).

Both sources can be combined; a sample given two different donors stops the run, and map rows for
samples that are not in the cohort are ignored. Donor duplicates are removed before the hypermutator
rule, so its quartiles are computed over one sample per donor.

### Hypermutator filter

- `--hypermutator_filter intogen` (default): a sample is removed when it has more than
  `--hypermutator_min_mutations` (10,000) mutations **and** more than Q3 + `--hypermutator_iqr_factor`
  (1.5) x IQR of the per-sample counts of its cohort. This is IntOGen's preprocessing rule for
  whole genomes. The count condition keeps cohorts where every sample is heavily mutated (most
  melanomas exceed 10,000), and the IQR condition removes only the cohort's outliers.
- `--hypermutator_filter cap`: removes every sample with more than `--hypermutator_min_mutations`.
- `--hypermutator_filter none`: keeps every sample.

A sample's count is its number of rows in the cohort table (SNVs, MNVs and indels). Removed samples
(by either filter, with `removed_by` `donor` or `hypermutator`), their counts and the cohort thresholds
are written to `mutations/<cohort>.sample_filter.tsv`, their rows to
`mutations/<cohort>.removed_mutations.tsv`, and the MultiQC report lists them per cohort. The run stops
if the rule would remove every sample of a cohort.

ActiveDriverWGS has its own hypermutator cut (`filter_hyper_MB`, more than 3,000 x the value in mutations
per sample). It is off by default (`--adwgs_filter_hyper_mb` not set), so it does not re-filter the
already filtered cohort; `--adwgs_filter_hyper_mb 30` reproduces runs made before this option existed.

On the published validation cohorts the intogen rule removes 5 of 70 MELA-AU donors, 5 of 98
ESAD-UK, 8 of 98 MALY-DE, 2 of 116 PRAD-CA and none of 95 CLLE-ES; a plain 10,000 cap would remove 54 of
70 MELA-AU and 88 of 98 ESAD-UK donors.

## Pooled cohorts

`--pooled_cohorts` names a CSV that defines pooled cohorts: groups of cohorts that are analysed
together as one more cohort, next to their member cohorts and in the same run. Without it no pool
is made.

```csv title="pools.csv"
pool,cohort,cancer_type
Digestive,,Eso-AdenoCa
Digestive,,Liver-HCC
Digestive,PACA-CA,
Carcinoma,,Eso-AdenoCa
Carcinoma,,Liver-HCC
Carcinoma,,Prost-AdenoCa
```

- Each row names one member of a pool: a `cohort` of the samplesheet, or a `cancer_type` (every
  cohort whose rows carry that type). Fill one of the two columns, not both.
- Pools may overlap. A cohort reached twice in one pool counts once. A pool needs a name that no
  cohort has, and at least two member cohorts.
- The pool's mutation table is its members' tables **after their own sample filters**. Exact
  duplicate rows are dropped, and the same sample name in two members is one sample. The donor rule
  is applied again over the whole pool, with the same donor information, so a donor present in two
  members is counted once. The hypermutator rule is not applied again: it compares a sample with
  its own cohort, and over a pool of several tumour types it would remove the types with the
  highest burden.
- From there a pool is a cohort. The callers, the combination and its FDR, the flags, the evidence
  table, the null calibration, the annotation layers and the MultiQC report treat it like any other
  cohort, and its files carry the pool's name. `mutations/<pool>.pool_members.tsv` lists its member
  cohorts.
- Each pool adds a full run of the callers on the combined mutations.

Which tumour types to pool is the user's decision: the pipeline leaves no type out of a pool. PCAWG's
pan-cancer cohort, for example, left out melanoma and lymphoid tumours (Rheinbay et al. 2020). One pool has
been run on real data so far, and it did not pass the null gate in every replicate (see
`docs/validation.md`), so run the null calibration on a pool before its results are interpreted.

The pool table is checked against the samplesheet before any task. The run stops with
`POOL_ROW_AMBIGUOUS` (a row with both or neither of `cohort` and `cancer_type`),
`POOL_UNKNOWN_MEMBER` (a cohort or cancer type that is not in the samplesheet),
`POOL_CANCER_TYPE_MIXED` (the named type is set on only some rows of a cohort), `POOL_NAME_CLASH`
(a pool named like a cohort), `POOL_TOO_SMALL` (fewer than two member cohorts) or
`POOL_DUPLICATE_MEMBERS` (two pools with the same member cohorts).

### Cross-cohort summary

A run with two or more cohorts, pooled cohorts included, also writes a summary across them
(`cross_cohort/`, [output](output.md#cross-cohort-summary)): for every element that is significant in
at least one cohort or pool, the cohorts and pools in which it is significant, and whether it is
significant only in cohorts, only in a pool, or in both. It is read from the consensus tables and
changes no p-value, q-value or call; nothing is tested again.

## Callers and licences

The validated configuration combines ActiveDriverWGS and OncodriveFML (the default
`--consensus_callers`). OncodriveFML is opt-in, so a run with the defaults is a one-caller analysis whose
consensus rests on ActiveDriverWGS alone; enable OncodriveFML (below) to reproduce the validated
configuration. By default both callers test SNVs only; `--test_indels` adds insertions and
deletions (see [Insertions and deletions](#insertions-and-deletions) below).

- **ActiveDriverWGS** (`--run_activedriverwgs`, default `true`): SNVs (and indels with
  `--test_indels`), against a +/- 50 kb background with trinucleotide context. Elements are run in shards of `--adwgs_shard_size` (5,000)
  and the FDR is recomputed over all shards.
- **OncodriveFML** (`--run_oncodrivefml`, default `false`): functional-impact bias of the element's
  mutations, scored with CADD v1.7 (`--oncodrivefml_score`, bgzipped with a `.tbi`). OncodriveFML
  is AGPL-3.0, and its authors' README adds that it may not be copied or distributed for commercial
  purposes or for redistribution without a licence from Universitat Pompeu Fabra; CADD is free for
  non-commercial use only. The pipeline therefore runs it only with
  `--accept_oncodrivefml_licence true`, and its image is not published: build it from
  `containers/oncodrivefml/` and point the process at it in a config file:

  ```bash
  docker build -t oncodrivefml-local:2.5.0 containers/oncodrivefml
  ```

  ```groovy title="oncodrivefml.config"
  process { withName: 'ONCODRIVEFML' { container = 'oncodrivefml-local:2.5.0' } }
  ```

  The bundled configuration (`assets/oncodrivefml.CADD_GRCh38.conf`, used unless
  `--oncodrivefml_conf` names another) simulates with the cohort's trinucleotide signature
  (`[signature] method = 'complement'`, normalised to whole-genome trinucleotide counts), the
  setting chosen by the null-calibration experiment in `docs/validation.md`. A configuration given
  with `--oncodrivefml_conf` is used as written, its `[signature]` section included (with
  `--test_indels` its `[[indels]]` block is set by the pipeline).

- **OncodriveCLUSTL** (`--run_oncodriveclustl`, default `false`): positional clustering of an
  element's SNVs against a local, trinucleotide-matched simulation (OncodriveCLUSTL 1.2.0,
  AGPL-3.0-or-later, no licence gate; public image). It is **reported alongside** the consensus
  unless named in `--consensus_callers` (below). It reads the same offline bgdata hg38 genome as
  OncodriveFML (`--oncodrivefml_genome`, datasheet key `oncodrivefml_genome`). Options (fixed in
  `conf/modules.config`): mutation-centred simulation (31 bp), smoothing and clustering windows
  of 11 bp, k-mer 3, 1,000 simulations, `--seed` from `--seed`, no `--concatenate` (the fragments
  of a CDS-split element are not joined into one sequence). OncodriveCLUSTL analyses only
  elements with at least `--oncodriveclustl_element_mutations` (2) SNVs and tests only those with
  an observed cluster (a few thousand elements per cohort); its run time grows with the size of
  the regions file, so the pipeline passes only the catalogue rows of the ids with enough SNVs
  (exact: the analysed elements' results do not change). Elements are run in shards of
  `--oncodriveclustl_shard_size` (5,000) ids with the signature of the whole cohort, and the
  q-values are recomputed over all shards; a cohort with more analysed ids than one shard gets
  per-shard simulation seeds, so its p-values depend on the shard size (reproducible for a fixed
  value). The COSMIC Cancer Gene Census list bundled in the OncodriveCLUSTL wheel is reduced to its
  header in the image; the `CGC` column is `Non Available` on hg38 in any case.
- **MutEnricher** (`--run_mutenricher`, default `false`): QC only. Its native region (burden) test
  table is published and never enters the combination; it reads the per-sample VCFs. The table that
  adds MutEnricher's hotspot test is published as exploratory, because that test is not calibrated
  ([output](output.md#driver-discovery)).

The per-caller p-values are combined per element with the empirical Brown's method
(`--combination_method ebm`, default) or ACAT (`acat`); both are always published, and the chosen
one sets `consensus_q` and `is_consensus` (Benjamini–Hochberg, `--fdr_threshold` 0.1; within each
element class by default, see [Scope of the FDR](#scope-of-the-fdr)). Robust rank
aggregation and the caller votes are sensitivity columns. `--skip_acat true` leaves out ACAT where
the package is unavailable.

Next to `is_consensus`, `caller_support` records how many combined callers are nominally
significant on their own (p < 0.05): `all_callers`, `some_callers` (with three or more combined
callers), `one_caller` or `no_caller`. The combination can make an element significant from one
very small p-value, so a consensus element with `one_caller` rests on a single caller and deserves
a closer look before it is interpreted. The column is descriptive: it changes no q-value and no
call.

### Background models

Every caller estimates what is expected without selection from the neighbourhood of the element
itself:

- ActiveDriverWGS compares the element with its +/- 50 kb flanks, with trinucleotide context as a
  covariate.
- OncodriveFML compares the functional-impact scores of the observed mutations with those of
  mutations simulated inside the same element.
- OncodriveCLUSTL compares the observed clustering with a local, trinucleotide-matched simulation.

The pipeline has no caller that predicts the background rate across the genome from covariates
such as replication timing, chromatin state or expression. Two tools of that kind were examined in
December 2026 and not added: Dig (Sherman et al. 2022,
[doi:10.1038/s41587-022-01353-8](https://doi.org/10.1038/s41587-022-01353-8)) publishes its
mutation-rate maps and annotation files for hg19, and
[fishHook](https://github.com/mskilab-org/fishHook) fits a regression on covariate tracks that the
user supplies. A covariate set chosen for this pipeline would be a model of its own, to be
validated as such, and the pipeline runs published methods as published.

A mutational process that acts on an element and not on its flanks can therefore look like
selection to the local models. The variant flags, the post-filter flags and, with `--test_indels`,
the indel-process check report the known cases
([Flags, evidence and null calibration](#flags-evidence-and-null-calibration),
[Insertions and deletions](#insertions-and-deletions)); they do not replace a covariate model.

### Scope of the FDR

`--fdr_scope` sets the list over which Benjamini–Hochberg is applied:

- `class` (default): one list per element class of the cohort, as Rheinbay et al. (2020) controlled
  the FDR within each element type. `consensus_q`, `ebm_q`, `acat_q` and `rra_q` are per class;
  `consensus_q_pooled` keeps the cohort-wide value, and `element_class` and `n_class_tested` name the
  list and its length.
- `cohort`: one list over all elements of the cohort. This is what versions before this option did.

The class of each element comes from a table, `--element_classes`: tab-separated, with the header
columns `element_id` and `element_class`, one row per element id (class names: letters, digits and
`. _ @ / + -`). The datasheet supplies the table of the default catalogue (15 classes; written by
the catalogue recipe, [references](references.md#element-catalogue)). With your own `--elements_bed`
the datasheet table is not used: pass the table of your catalogue. Under `class` every tested element
must be listed, or the run stops and names the missing ids. Without a table the run uses `cohort`
and logs `FDR_SCOPE_NO_CLASS_TABLE`; the column `fdr_scope` of the consensus table records the scope
that was applied.

What changes with `class`: a small class is no longer corrected for the size of the whole
catalogue, and a borderline element is no longer helped by strong elements of other classes. Each
class is its own list at `--fdr_threshold`, so a run holds 15 lists instead of one: over 25 neutral
copies of nine cohorts a false element appeared in 8 copies under `class` and in 1 under `cohort`,
never more than one per copy ([validation](validation.md#fdr-within-element-classes---fdr_scope-class)).
PCAWG concatenated all cohorts within an element type; this pipeline analyses one cohort per
consensus table, so its lists are per class and cohort. The null calibration, the post-filter
(`q_postfilter`) and the evidence table follow the scope of the run.

### Insertions and deletions

`--test_indels` (default `false`) passes insertions and deletions to ActiveDriverWGS and
OncodriveFML in addition to SNVs. It is off by default because the validated runs
(`docs/validation.md`) tested SNVs only. In the calibration of the indel tests (`docs/validation.md`,
Insertions and deletions) no null element reached q < 0.1 and a planted indel-only driver was
recovered, but OncodriveFML's p-values were mildly inflated on the elements that hold indels, and in
a liver cohort most elements gained with indels lie in highly expressed genes with an excess of
2-5-base indels, which PCAWG attributed to a mutational process and not to selection. Read indel
results with that in mind.

- **Which rows.** `INS` and `DEL` rows of the cohort table with at most `--indel_max_size` (20) bases,
  for both callers. Longer indels and multi-base substitutions (`DNP`, `TNP`, `ONP`, `COMPLEX`) are not
  tested by any caller; they stay in the cohort table and in the candidate tables.
- **ActiveDriverWGS** receives a deletion with its deleted span and counts it in every element the
  span overlaps; an insertion is placed on the base before it. The package counts one mutation per
  patient and element.
- **OncodriveFML** assigns an indel to the element that holds its first deleted base (or the base
  before an insertion), so a deletion that starts outside an element and reaches into it is counted
  by ActiveDriverWGS only. The module sets the `[[indels]]` block of the configuration (also of one
  given with `--oncodrivefml_conf`): `include = True`, `max_size` = `--indel_max_size`,
  `method = 'max'`, `max_consecutive = 7`. OncodriveFML scores an indel with the highest
  substitution score over its length (an insertion from the base before it), compares it with the
  substitution scores of the element, and drops indels inside a run of seven or more repeats.
- **Steps that do not assess indels.** They say so in their output instead of staying silent:

  | Step                                       | Indels                                                                       |
  | ------------------------------------------ | ---------------------------------------------------------------------------- |
  | ActiveDriverWGS, OncodriveFML              | tested with `--test_indels` (up to `--indel_max_size` bases)                 |
  | OncodriveCLUSTL                            | not assessed (substitutions only by design)                                  |
  | MutEnricher (QC)                           | not assessed (`--snps-only`)                                                 |
  | SBS96 matrix, SigProfiler                  | not assessed (single-base substitutions)                                     |
  | motifbreakR                                | not assessed; listed in `motifbreakr/<cohort>.motifbreakr.not_assessed.tsv`  |
  | AlphaGenome AVI                            | not assessed; `avi_status` `not_scored_non_snv`, counted in `avi_n_unscored` |
  | Variant flags, germline lookup, candidates | included (every row of the cohort table)                                     |

- **Indel-process check.** With `--test_indels` and a GENCODE GTF (`--gencode_gtf`, or `gtf` in the
  datasheet), `indel_process/` holds the per-gene test of PCAWG for localized indel hypermutation
  (Rheinbay et al. 2020, Supplementary Information section 19): a gene is flagged when both its
  share of 2-5-base indels and its indel rate are above those of all protein-coding and lncRNA
  genes (binomial tests, q < 0.1 each). Highly expressed, tissue-specific genes such as ALB in
  liver are hit by this process, and their elements then look like indel drivers. Each element gets
  a status: `flagged` when a flagged gene it overlaps is still flagged without the element's own
  indels (a gene-wide excess), `flagged_only_with_element` when it is not (a focal excess: the gene
  test alone cannot tell a process from selection there), or `not_flagged`. The table also gives the
  number of distinct indel sites and the patients at the commonest site: one identical indel in
  many patients points to a recurrent artefact or a germline variant. The check is a flag: no
  element is removed or re-ranked.
- **Support counts.** `n_mutations`, `n_patients` and `max_sample_fraction` of the element flags and
  the post-filter count the rows of the classes the callers test in that run (SNVs; indels within
  the limit with `--test_indels`); the element's other rows are counted in `n_rows_not_tested`.
- **Null calibration.** With `--run_null_calibration` and `--test_indels` the null copies hold moved
  indels as well. Each insertion or deletion moves to a random position within +/- `--null_window`
  bases, in the same patient, whose 5' and 3' neighbouring reference bases equal those of the indel:
  the Broad simulation of PCAWG (Rheinbay et al. 2020, Supplementary Information section 6). An
  insertion keeps its sequence; a deletion keeps its length and removes the reference bases at the
  new position, where it must be left-aligned like the input deletions (a rule added here). This null
  does not keep an indel inside a repeat of its own sequence, where most real indels lie, so it
  does not test whether repeat-rich elements give false positives.

### Combined and alongside callers

`--consensus_callers` (default `activedriverwgs,oncodrivefml`) names the callers whose p-values are
combined. A default caller that does not run is simply left out (OncodriveFML is off by default).
Every other enabled caller is **reported alongside**: it is harmonised and joined on `element_id`,
its `p_<caller>` and `q_<caller>` columns are carried in the consensus table and the evidence
table, and it runs on the null replicates, but it does not enter EBM, ACAT, RRA, `vote_count`,
`n_tested_callers`, `caller_support` or `consensus_q`. The rows of the consensus table are the elements tested by at
least one combined caller, so turning on a caller reported alongside adds its two columns and
changes nothing else.

A caller outside the default set may be named in `--consensus_callers` only after it has passed
the opt-in gate for the element catalogue in use: null calibration within band with no null element
at q < `--fdr_threshold` over at least three replicates, and recovery of the planted SYNTH-NC
elements at least as good as the default consensus, on SYNTH-NC and Liver-HCC-public, recorded in
`docs/validation.md`. The pipeline warns when such a caller is combined. A non-default caller named
in `--consensus_callers` must also be enabled with its `--run_` flag; unknown names, duplicates and
MutEnricher (QC-only) stop the run before any task. The EBM covariance of each pair of combined
callers is estimated from the elements both callers tested, so combining another caller leaves the
combined p-value of an element it did not test unchanged; the q-values still change, because the
p-values of the elements it did test change. Two combined callers that tested only one or two
elements in common have no covariance estimate: with `--combination_method ebm` the run stops and
names the pair, with `acat` the `ebm_p` of the elements concerned is `NA`.

### Software licences

| Software                                              | Licence                                                                                                                                           |
| ----------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------- |
| ActiveDriverWGS                                       | GPL-3.0-only                                                                                                                                      |
| OncodriveFML                                          | AGPL-3.0-or-later, with a non-commercial notice (above)                                                                                           |
| OncodriveCLUSTL                                       | AGPL-3.0-or-later                                                                                                                                 |
| CADD v1.7 scores (user-supplied)                      | free for non-commercial use; commercial use needs a licence                                                                                       |
| UCSC hg19ToHg38 liftover chain (user-staged)          | UCSC Chain Files: non-commercial use by independent researchers and nonprofits; other use needs a UCSC licence; redistribution with UCSC's README |
| MutEnricher                                           | MIT                                                                                                                                               |
| EmpiricalBrownsMethod                                 | MIT                                                                                                                                               |
| ACAT                                                  | GPL-3.0-only                                                                                                                                      |
| RobustRankAggreg                                      | GPL-2.0-only                                                                                                                                      |
| motifbreakR                                           | GPL-2.0-only                                                                                                                                      |
| universalmotif                                        | GPL-3.0-only                                                                                                                                      |
| JASPAR 2026 CORE vertebrates (bundled motifs)         | CC BY 4.0                                                                                                                                         |
| bcftools, htslib                                      | MIT                                                                                                                                               |
| bedtools                                              | MIT                                                                                                                                               |
| csvtk                                                 | MIT                                                                                                                                               |
| echtvar                                               | MIT                                                                                                                                               |
| GNU Awk                                               | GPL-3.0-or-later                                                                                                                                  |
| Picard                                                | MIT                                                                                                                                               |
| vcf2maf (maf2vcf.pl)                                  | Apache-2.0                                                                                                                                        |
| EBI vcf-validator (vcf_assembly_checker)              | Apache-2.0                                                                                                                                        |
| Ensembl VEP                                           | Apache-2.0                                                                                                                                        |
| VEP AVI plugin (`AVI.pm`, in the VEP image)           | Apache-2.0                                                                                                                                        |
| AlphaGenome AVI SNV scores (user-downloaded)          | permissive-use download: commercial and non-commercial use                                                                                        |
| OpenCRAVAT 3.2.4 and its modules' code                | MIT                                                                                                                                               |
| OpenCRAVAT module data (ccre_screen, repeat, clinvar) | ENCODE, UCSC table and NCBI terms: unrestricted use                                                                                               |
| MultiQC                                               | GPL-3.0-or-later                                                                                                                                  |
| SigProfiler suite (QC image), PyTorch CPU wheel       | BSD-2-Clause; PyTorch BSD-3-Clause                                                                                                                |
| gnomAD v4.1 data                                      | CC0 1.0 (attribution requested)                                                                                                                   |
| ENCODE Blacklist v2                                   | GPL-3.0 (repository licence)                                                                                                                      |
| GIAB v3.6 stratifications                             | U.S. Government work (NIST)                                                                                                                       |
| Umap k100                                             | GPL                                                                                                                                               |
| COSMIC data (user-supplied, `--cosmic_ncv`)           | restricted: COSMIC licence (registration; commercial: QIAGEN)                                                                                     |
| ENCODE data (ENCODE-rE2G links, SCREEN V4 cCREs)      | unrestricted (ENCODE data use policy)                                                                                                             |
| ENCODE-rE2G code (predictions only, not run)          | MIT                                                                                                                                               |
| Pipeline code (`bin/`, local modules)                 | MIT                                                                                                                                               |

## Flags, evidence and null calibration

None of these options filters a mutation or changes a p- or q-value; they add files.

- **Variant flags** (`--run_variant_flags`, default `true`) need the four mask BEDs and, for the
  germline flag, the gnomAD v4.1 genomes echtvar archive and the GRCh38 FASTA. With
  `--reference_base` they come from the datasheet; otherwise give `--blacklist_bed`,
  `--segdup_bed`, `--low_mappability_bed`, `--umap_bed`, `--gnomad_echtvar` and `--fasta`. Without
  a gnomAD archive, `--skip_germline_flags true` writes the germline columns as NA. A run that
  needs none of this sets `--run_variant_flags false`.
- **Post-filter flags and the evidence table** (`--run_driver_evidence`, default `true`).
  `--postfilter_mode pcawg` adds `q_postfilter` beside the unchanged q-values; `--evidence_scope all`
  writes every element instead of the nominal ones. Each annotation or context layer that is on
  (AlphaGenome AVI, OpenCRAVAT, COSMIC, cancer gene list, ENCODE-rE2G, SCREEN V4) adds a few
  element-level summary items per significant element (`avi_*`, `opencravat_*`, `cosmic_*` counts
  only, `cancer_gene_*`, `re2g_*`, `ccre_v4_*`; [output](output.md#post-filter-flags-and-evidence-table));
  with every layer off the table is unchanged. Evidence tiers are assigned downstream from
  `driver_evidence.tsv`.
- **Null calibration** (`--run_null_calibration`, default `false`) re-runs the callers on
  `--null_replicates` neutral copies of each cohort (seed `--seed` + replicate), each costing about
  as much as the observed run, and reports the inflation factor of every caller and combination
  against `--null_lambda_band`. OncodriveCLUSTL, which tests only clustered elements, gets a
  false-positive-rate check per null replicate instead (`null_fpr.tsv`). The neutral copies hold the
  SNVs, each moved to the same trinucleotide within +/- `--null_window` bases, and with
  `--test_indels` the insertions and deletions too (see
  [Insertions and deletions](#insertions-and-deletions)). A method with a null replicate above the
  band is labelled `excluded_for_inflation` in `null_calibration.tsv` and in the evidence table.
  The label is advisory: nothing is removed from the combination. To combine without a labelled
  caller, repeat the command with `-resume` and name the other callers in `--consensus_callers`,
  for example `--consensus_callers activedriverwgs`; the caller results are taken
  from the cache, and the combination and the steps after it run again.
  When the label is on a combination (`ebm` or `acat`) and not on a caller, `--combination_method`
  selects the other combination.

  Three options change how the neutral copies are made. All are off by default, and the default
  null is unchanged:

  - `--null_exclude_drivers` removes, before the move, the SNVs in the coding sequence (the CDS
    features of the GENCODE GTF of the run) and in the TERT promoter, NEAT1 and MALAT1
    (`assets/null_exclude_regions.GRCh38.bed`). This is step 1 of PCAWG's Sanger simulation
    (Rheinbay et al. 2020, Supplementary Information section 6).
  - `--null_min_distance 50` drops a moved SNV that lands within 50 bases of its original position;
    it is not drawn again. This is step 3 of the same simulation. Together with
    `--null_exclude_drivers` the null follows the published Sanger design.
  - `--null_indel_model repeat` (with `--test_indels`) moves each indel only to positions with the
    same repeat context: the number of consecutive copies of the indel's sequence at the new position
    is the same as at the original one (0 to 10, or 11 or more), and a deletion inside a repeat keeps
    its sequence. A deletion outside a repeat keeps only its length, as in Broad. With the default
    `broad` (PCAWG's Broad design), most indels in a repeat move out of it, so that null does not test
    whether repeat-rich elements give false indel hits. An indel with no other position of its kind in
    the window moves by the Broad rule instead, so no indel keeps its real position; these are counted
    (`indels_broad_fallback_repeat`, `indels_broad_fallback_other`). This model is in-house: none of
    PCAWG's simulations matched repeat context.

  The counts of each option are written to `null_calibration/simulation/<cohort>.null<r>.null_summary.tsv`
  ([output](output.md#null-calibration)); their effect on the calibration is in `docs/validation.md`.

## Annotation layers

They run on the significant elements only (`is_consensus`); a cohort without one publishes no
candidate or annotation file.

- Candidate mutations per patient on the fragments of each significant element, and the nearest
  gene from the element midpoint to the GENCODE gene TSSs with a strand-aware signed distance
  (always; `--gencode_gtf` from the datasheet, or a pre-built `--gene_tss_bed`).
- ENCODE regulatory context per tissue and layer (`--run_regulatory_context`;
  `--regulatory_peaks_dir`, layout `<dir>/<tissue>/<layer>.<accession>.bed.gz`).
- Ensembl VEP 116.3 on the candidate mutations (`--run_vep`; offline cache `--vep_cache`). The
  `--regulatory` option of VEP is never used.
- motifbreakR on the candidate SNVs (`--run_motifbreakr`; JASPAR 2026 CORE vertebrates bundled,
  `--jaspar_motifs` to replace them).
- AlphaGenome Variant Impact (AVI) scores of the candidate SNVs (`--run_alphagenome_avi`, needs
  `--run_vep`; score file `--alphagenome_avi`, downloaded by you, see below).
- OpenCRAVAT 3.2.4 on the candidate mutations (`--run_opencravat`; annotators `ccre_screen`,
  `repeat` and `clinvar` in the pipeline image; no telemetry, see below).
- SigProfiler cohort-level signature QC (`--run_sigprofiler`; see below).

### AlphaGenome AVI scores

The Ensembl VEP AVI plugin (`AVI.pm`, part of the pinned ensembl-vep 116.3 image) adds `AVI_PHRED`
and `AVI_RAW` to the VEP table of the candidate mutations; `candidates/avi/` then holds one row
per candidate variant and one per element (`docs/output.md`). The scores cover GRCh38
single-nucleotide substitutions only: insertions, deletions and multi-base substitutions are never
scored, and the element table says how many candidates could not be. `AVI_PHRED` is a
genome-wide PHRED-scaled quantile (20 = top 1 % of all possible substitutions); higher means a
larger predicted effect. The scores are annotation and hypothesis: AlphaGenome was trained and
benchmarked on germline variation, its validity for somatic non-coding drivers is not established,
and nothing in the pipeline filters or re-ranks on them.

The score file is not bundled and the pipeline never downloads it. To stage it:

1. Sign in with your Google account at <https://deepmind.google.com/science/alphagenome/downloads>,
   accept the terms and download "AVI SNV scores" (`avi_scores_snvs_tabix.zip`, 88.5 GB) in your
   own browser session. Do not share the sign-in. It is listed as a permissive-use download
   (commercial and non-commercial use); read the terms on sharing outputs when you download.
2. Put the archive in `<reference_base>/alphagenome/` and unpack it there (allow about 180 GB
   free: the archive stores `alphagenome_variant_impact_score_snvs.tsv.gz` and its `.tbi` uncompressed;
   `python3 -m zipfile -e avi_scores_snvs_tabix.zip .` works where `unzip` is not installed). The score file must be bgzip-compressed TSV with
   the columns chrom, pos, ref, alt, raw, phred (the order the plugin reads) and have a tabix
   `.tbi` index beside it: the plugin does not accept a `.csi`.
3. Compare the MD5s of the archive, the score file and the `.tbi` with the datasheet
   (`assets/references/GRCh38.yml`, download of 2026-11-07; `docs/references.md`). If AlphaGenome
   has published a different file since, record its name, MD5s and download date there, or pass
   `--alphagenome_avi <file>`.

The run stops before any task when `--run_alphagenome_avi` is set without `--run_vep`, without a
score file or without its `.tbi` (`AVI_NEEDS_VEP`, `AVI_FILE_MISSING`, `AVI_INDEX_MISSING`),
because VEP itself only warns and exits 0 when the plugin cannot load. The plugin folder is the
one that holds the `vep` script in the image (`--dir_plugins`). The plugin's `links=1` option,
which points to the non-commercial AlphaGenome Atlas, is not used.

### OpenCRAVAT

`--run_opencravat` runs `oc run -l hg38` on the distinct sample x variant pairs of the candidate
table, with the annotators `ccre_screen` (SCREEN cCREs, registry V2), `repeat` (UCSC RepeatMasker
and Simple Repeats) and `clinvar` (ClinVar 2026.10.01), and joins the variant-level text report
back to the candidates by chrom, pos, ref and alt (`opencravat/`). It runs in its image only
(`ghcr.io/khalofx/noncodingdrivers-opencravat:3.2.4`, `containers/opencravat/`); conda is not
supported. The input is GRCh38 and is never lifted over: `-l hg38` is fixed, and the image holds
neither the `hg19` annotator nor a UCSC liftOver chain file (non-commercial licence), so no hg19
coordinates are produced. For the same reason the `encode_tfbs` annotator (ENCODE TFBS 2012, hg19
data) is not included.

**Telemetry.** OpenCRAVAT 3.2.4 sends usage metrics after every run to
`metrics.opencravat.org` (operating system, memory, CPU count, file system, a machine id derived
from the network card's MAC address, the configured email, genome, module names, variant and
sample counts, run times), and has no switch to stop it. In the pipeline image every remote
address of the OpenCRAVAT configuration, the metrics address included, is a closed local port
(`http://127.0.0.1:9`), so the metrics cannot be sent. Each `OPENCRAVAT` task also routes all
HTTP(S) requests to that port, records every connection attempt and fails if one is not local
(`opencravat/<cohort>.opencravat.network.tsv`), and deletes the copy of the metrics that
OpenCRAVAT saves after the failed upload (`<cohort>.opencravat.telemetry.tsv` records the count).
An OpenCRAVAT installed outside this image keeps the default configuration and does send these
metrics.

**Module licences** (details in `containers/opencravat/README.md`): OpenCRAVAT and its module code
are MIT; SCREEN cCREs are ENCODE data (free to use without restrictions); the UCSC RepeatMasker
and Simple Repeats tables are free for public and commercial use; ClinVar is NCBI data with no
restrictions on use (some submitters may claim rights in their records); the hg38 gene mapper uses
GENCODE 47 gene models and the UCSC hg38 sequence; the Gene Ontology module installed with the
viewer widgets is CC BY 4.0 and is not run.

### SigProfiler signature QC

`--run_sigprofiler` adds two steps per cohort; nothing downstream reads them.

- `SBS96MATRIX` counts each sample's single-base substitutions in the 96 SBS classes (the
  pyrimidine-centred trinucleotide) on the pipeline's GRCh38 FASTA, the reference every other step
  uses. SigProfilerMatrixGenerator builds its matrices only on its own registered, checksum-verified
  copy of GRCh38, so the pipeline counts the matrix itself with MatrixGenerator 1.6.0's rules: an
  SNV is skipped when its REF differs from the FASTA, when a base within 2 bp is not A, C, G or T,
  or when it is an exact duplicate. On three PCAWG cohorts the matrix equals MatrixGenerator's
  except for chrY PAR1, which MatrixGenerator's reference masks ([validation](validation.md#sigprofiler-signature-qc)).
- `SIGPROFILEREXTRACTOR` runs SigProfilerExtractor 1.6.1 on that matrix (de novo extraction and
  its decomposition to COSMIC v3.6 with SigProfilerAssignment) in the pipeline's image
  `ghcr.io/khalofx/noncodingdrivers-sigprofiler:1.6.1` (`containers/sigprofiler`). No reference is
  downloaded and the task runs offline. The root seed is `--seed`, so a rerun gives the same
  solution; the task uses its own CPU allocation.

SigProfilerExtractor's default extraction (1 to 25 signatures, 100 NMF replicates per rank) takes
hours on a large cohort. Change it with `ext.args` of `SIGPROFILEREXTRACTOR` in a custom config, for
example `ext.args = '--cosmic_version 3.6 --maximum_signatures 10 --nmf_replicates 50'` (keep
`--cosmic_version`; the options are SigProfilerExtractor's own). The step needs a container
profile.

## Context layers

Four more layers describe what is already known about each significant element. Each is off by
default, publishes its own tables ([output](output.md#context-layers)) and never filters, re-ranks
or weights an element or a mutation; with all four off the run is unchanged.

| Layer                           | Switch                      | Input                                                                                                            | Output folder                   |
| ------------------------------- | --------------------------- | ---------------------------------------------------------------------------------------------------------------- | ------------------------------- |
| COSMIC known-cancer context     | `--run_cosmic_context`      | your COSMIC Non-Coding Variants file (`--cosmic_ncv`, `--cosmic_release`, optional `--cosmic_ncv_md5`)           | `cosmic/`, `cosmic/restricted/` |
| Cancer gene-list labels         | `--cancer_gene_list`        | Cancer Gene Census or any gene list (`--cancer_gene_list_name`)                                                  | `cancer_genes/`                 |
| ENCODE-rE2G enhancer-gene links | `--run_enhancer_gene_links` | staged ENCODE-rE2G files (`--enhancer_gene_dir`, `--enhancer_gene_tissues`)                                      | `enhancer_gene/`                |
| SCREEN Registry V4 cCREs        | `--run_ccre_overlay`        | V4 agnostic cCREs (`--ccre_v4_bed`); optional biosample files (`--ccre_celltype_dir`, `--ccre_celltype_tissues`) | `ccre/`                         |

### COSMIC

The layer matches every candidate mutation exactly (same GRCh38 chromosome, position, reference
and alternate allele; the candidate table's `-` equals COSMIC's empty allele) against your own copy
of the COSMIC Non-Coding Variants file. COSMIC is never bundled, downloaded or pinned by the
pipeline, and it is not in the reference datasheet: give the file, its release and (optionally) its
MD5 at run time.

1. Log in at <https://cancer.sanger.ac.uk/cosmic/download/cosmic> with your own registered account
   (academic use; commercial use needs a QIAGEN licence). Never put your COSMIC password into a
   Nextflow config, a parameter file, a script in this repository or a shared folder.
2. Select GRCh38 and the current release, then download "Non Coding Variants TSV"
   (`Cosmic_NonCodingVariants_Tsv_v<release>_GRCh38.tar`) and, for the gene-list labels, "Cancer
   Gene Census" (`Cosmic_CancerGeneCensus_Tsv_v<release>_GRCh38.tar`).
3. Check the MD5 of each tar against the download page, extract it (`tar -xf`) and keep the
   extracted file names unchanged. Record the MD5 of the extracted `.tsv.gz` if you want the run to
   check it (`--cosmic_ncv_md5`).
4. Run with, for example,
   `--run_cosmic_context true --cosmic_ncv <dir>/Cosmic_NonCodingVariants_v104_GRCh38.tsv.gz --cosmic_release v104`.

The file name must be COSMIC's own, `Cosmic_NonCodingVariants_v<release>_GRCh38.tsv.gz`: its release
must equal `--cosmic_release`, and a GRCh37 file stops the run (`COSMIC_ASSEMBLY`); COSMIC is never
lifted. Columns are read by name (`MUTATION_NC_ID` or `COSMIC_NCV_ID`), CRLF line ends are
accepted, every `CHROMOSOME` value must be 1-22, X, Y or MT, and the MD5 of the file is computed
while it is read and recorded in the provenance JSON.

**Use the current release.** COSMIC supports its latest release and the three before it; using an
older one is at your own risk, and COSMIC recommends the most recent release. When a new release
appears (about twice a year), download it and rerun the layer. The release and the MD5 of the file
used are in `cosmic/<cohort>.cosmic.provenance.json`.

**Same-cohort observations.** A COSMIC observation is flagged `possible_self_overlap` only when its
`SAMPLE_NAME` or `COSMIC_SAMPLE_ID` equals a sample id of the cohort exactly; every other match is
`not_assessed`, because COSMIC may already hold the cohort under other names (PCAWG aliquot UUIDs
never equal COSMIC sample names). `benchmarks/cosmic_sample_audit.py` crosswalks PCAWG names for
benchmark audits. COSMIC recurrence reflects mutational processes and curation as well as
selection; it is a prior observation, not a driver label.

**Sharing results.** The COSMIC licence (<https://www.cosmickb.org/terms/>, clause 2.1.2) lets
academic users disclose COSMIC data "solely to the extent necessary to enable publication" of their
papers, with an acknowledgement that names the COSMIC release; any other sharing, including on a
public website or repository, needs written consent. COSMIC identifiers count as COSMIC data. The
pipeline therefore writes counts without COSMIC identifiers to `cosmic/` and the matched COSMIC
records only to `cosmic/restricted/` with a `NOTICE.txt`: do not re-host that folder.

### Cancer gene list

`--cancer_gene_list` labels three gene assignments of every significant element: the nearest gene
(any biotype, from `candidates/<cohort>.nearest_gene.tsv`, which is not changed), the nearest
protein-coding gene (bedtools closest from the element midpoint to the protein_coding TSSs of the
same TSS BED) and, with `--run_enhancer_gene_links`, the ENCODE-rE2G target genes. The list may be
the COSMIC Cancer Gene Census TSV (`GENE_SYMBOL`, `TIER`, `ROLE_IN_CANCER`; Ensembl ids in
`SYNONYMS` are used), a table with a `gene_symbol` column (optional `ensembl_gene_id`, `tier`,
`role`) or one symbol per line, optionally gzipped. A gene matches by Ensembl id without version
when the list has one for it, otherwise by exact, case-sensitive symbol. The Census is COSMIC data
under the same licence as above.

### ENCODE-rE2G enhancer-gene links

ENCODE-rE2G (Gschwind et al. 2026) predicts which genes an element regulates in a biosample; the
ENCODE portal holds its thresholded predictions (DNaseOnly model) for 1,458 biosample files. The
layer intersects the fragments of every significant element with the staged files of the requested
tissues and reports each link with its target gene, score and self-promoter flag, and a summary per
element and tissue: self-promoter genes apart from distal targets, the top target and whether the
nearest gene is the top target, among the targets, or not linked (`nearest_gene_status`).

Self-promoter links (`isSelfPromoter TRUE`) arise because a promoter element is linked to its own
gene by construction; they are reported, but separately from distal links. Predictions come from
normal tissues and cell lines, not tumours.

Tissues are the folders of `--enhancer_gene_dir` (datasheet: `${reference_base}/encode_re2g`),
named as the regulatory-context tissues. `--enhancer_gene_tissues liver` selects one; without it
every staged supported tissue is used. A tissue without ENCODE-rE2G predictions stops the run with
`ENHANCER_GENE_TISSUE_UNSUPPORTED`, and a supported tissue without staged files with
`ENHANCER_GENE_TISSUE_NOT_STAGED`: **no other tissue is ever used as a substitute**. The coverage
table `assets/references/encode_re2g.GRCh38.tsv` lists every ENCODE-rE2G file of each tissue
(matched by the ENCODE organ slim) with its biosample, accession, MD5 and size; the `selected`
column marks the files the staging recipe ([references](references.md#encode-re2g-and-screen-v4))
downloads: for liver the 11 files of decision D-E1 (HepG2, liver, right lobe of liver, hepatocyte),
for every other tissue its normal tissue samples (cell lines and primary cells are listed but not
staged). A staged file that is not in the table is used with a warning.

| Tissue folder     | ENCODE-rE2G files on the portal | Files staged and used | Staged biosamples (files)                                                                                      |
| ----------------- | ------------------------------- | --------------------- | -------------------------------------------------------------------------------------------------------------- |
| `brain`           | 245                             | 219                   | 18 tissue biosamples (e.g. head of caudate nucleus, dorsolateral prefrontal cortex, posterior cingulate gyrus) |
| `esophagus`       | 3                               | 2                     | esophagus muscularis mucosa (1), esophagus squamous epithelium (1)                                             |
| `kidney`          | 87                              | 70                    | 10 tissue biosamples (e.g. kidney, renal cortex interstitium, renal pelvis)                                    |
| `liver`           | 15                              | 11                    | HepG2 (2), hepatocyte (2), liver (2), right lobe of liver (5)                                                  |
| `lung`            | 82                              | 52                    | 7 tissue biosamples (e.g. left lung, lung, right lung)                                                         |
| `ovary`           | 9                               | 9                     | ovary (9)                                                                                                      |
| `pancreas`        | 18                              | 12                    | body of pancreas (4), pancreas (8)                                                                             |
| `prostate_gland`  | 8                               | 1                     | prostate gland (1)                                                                                             |
| `skin_of_body`    | 58                              | 5                     | lower leg skin (2), skin of body (1), suprapubic skin (2)                                                      |
| `stomach`         | 21                              | 21                    | stomach (21)                                                                                                   |
| `thyroid_gland`   | 4                               | 4                     | thyroid gland (4)                                                                                              |
| `urinary_bladder` | 1                               | 1                     | urinary bladder (1)                                                                                            |

All 12 tissue folders of the regulatory-context layer are supported (ENCODE-rE2G files queried
on 2 November 2026; every released GRCh38 ENCODE-rE2G thresholded file uses the DNaseOnly model, so
no tissue depends on another model).

### SCREEN Registry V4 cCREs

`--run_ccre_overlay` reports the SCREEN Registry V4 cCREs (Moore et al. 2026) covering each
significant element: one row per element and cCRE with its class (PLS, pELS, dELS, CA-H3K4me3,
CA-CTCF, CA-TF, CA, TF) and overlap, and a summary with the covered fraction and the class with
most bases. The cell-type-agnostic registry (ENCODE ENCFF420VPZ, datasheet `ccre_v4_bed`, checked
against its MD5) is used by default; `--ccre_celltype_tissues liver` adds the biosample-specific
classes of the files staged under `--ccre_celltype_dir/<tissue>/` (staged: HepG2 ENCFF762XMN and
liver ENCFF253OXM). This is annotation only: the element universe stays the element catalogue.

### Data licences of the context layers

| Data                                           | Licence                                                                                                                      | In the pipeline                                                                |
| ---------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------ |
| COSMIC Non-Coding Variants, Cancer Gene Census | COSMIC licence: registration for academic use, QIAGEN licence for commercial use; disclosure only for Publication Enablement | user-supplied at run time, never bundled; records only in `cosmic/restricted/` |
| ENCODE-rE2G predictions, SCREEN V4 cCREs       | ENCODE data use policy: free to download, analyse and publish                                                                | staged by the recipe, checksummed                                              |
| ENCODE-rE2G code (not run by the pipeline)     | MIT                                                                                                                          | predictions used as published                                                  |

## Karakoram

`-profile karakoram` (`conf/karakoram.config`) sets SLURM on the `cpu` partition, Apptainer with
the project image cache, the validated reference folder as `--reference_base` and the CADD file as
`--oncodrivefml_score`. ActiveDriverWGS runs with 48 CPUs and 72 GB for up to 120 h. The
per-sample harmonisation tasks run with the local executor inside the head job, so the head job
needs about 10 CPUs and 72 GB. Compute nodes cannot rely on the Nextflow plugin registry: run with
`NXF_OFFLINE=true` and the nf-schema plugin cached, and export `APPTAINER_CACHEDIR` to a writable
folder (the site default is not writable). A digest-pinned image is cached under a new name, so the
private OncodriveFML image needs `apptainer registry login docker://ghcr.io` once per account.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run khalofx/noncodingdrivers --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run khalofx/noncodingdrivers -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull khalofx/noncodingdrivers
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [khalofx/noncodingdrivers releases page](https://github.com/khalofx/noncodingdrivers/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `test_full`
  - SYNTH-NC v3, a synthetic genome-wide cohort (60 donors, 230,047 SNVs and 11,511 indels, five
    planted SNV drivers, one spectrum decoy and one indel-only driver in elements of the default
    catalogue) from the test-datasets repository; `benchmarks/score_synth_nc.py` scores a run against
    its answer key (without `--test_indels` the indel-only driver is expected to be missed)
  - Needs the full-size references: `--reference_base` and `--oncodrivefml_score`, or a site
    profile that sets them (`-profile test_full,karakoram`)
- `karakoram`
  - The site profile of the Karakoram cluster (SLURM and Apptainer); see [Karakoram](#karakoram)
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). ActiveDriverWGS, OncodriveFML and MutEnricher have no conda package, so the callers cannot run under this profile, nor can the SigProfiler step (its image pins the CPU-only PyTorch wheel), and ACAT needs `--skip_acat true` until an `r-acat` package is available. Use a container profile.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```

## Strict autosomal SNVs

Run from the repository root with Nextflow and a container engine. The small public example uses only this checkout, the pinned utility image and the ActiveDriverWGS image. Once Nextflow, its plugins and the images are cached, set `NXF_OFFLINE=true` for offline execution.

```bash
nextflow run . -profile test_strict,singularity --outdir strict_demo
```

The public pipeline-download CI uses this profile instead of `test`, which needs the restricted OncodriveFML image and score resources. The existing authorised caller tests are unchanged.

The example contains eight synthetic matched pairs, synthetic masks, overlapping elements and a GRCh38 chr5 prefix. Its native caller output is exploratory. The common mask restricts observations and tested fragments. ActiveDriverWGS still uses its own background model and sees only donors with events. No patient-specific callability or statistical qualification follows from the example.

For an input audit, supply a normal samplesheet with one cohort and explicit GRCh38 assembly, one row per distinct input file. Use unique basenames. Leave the sheet donor field empty. Names in the separate manifest are authoritative. The strict path accepts pre-called, native GRCh38 matched WGS only. It fails closed on incompatible builds, including requests for liftOver. Use the established exploratory profiles for other analyses.

```bash
nextflow run . -profile singularity --input samples.csv --strict_bundle bundle \
    --run_activedriverwgs false --run_driver_evidence false --run_variant_flags false --outdir audit
```

Use the files under `tests/data/strict` as the format example. The bundle is staged as a directory. Use local regular files or files mounted read-only in the container. Input variants can live outside it, with their SHA256 recorded under each samplesheet basename. Keep the lock under independent version control. It is a trust input, never auto-generated from the files being tested.

- `manifest.tsv` contains every tumour and its matched normal, including samples with no events. Give the study and immutable donor IDs, unique tumour, normal, assay, assembly, caller and version, source certification, variant basename, mask basename, callability source, sequencing batch, purity or NA, selection and selection reason. Exactly one tumour per study and donor must have `selected=yes`. Document the prespecified timepoint or quality criterion. Other tumours stay in the audit only. IDs use letters, digits, dots, underscores and hyphens. Reserve double underscores for the caller ID separator. Avoid trailing underscores. Distinct studies may reuse local donor names. A repeated person across studies requires upstream linkage.
- The source must document matched-normal somatic PASS selection. `matched_signed_PASS` records that attestation, with a required evidence identifier after the colon for input-only bundles. The submitter checks the source signature and identity outside the pipeline. The workflow checks the locked record and sample bindings. It cannot authenticate a laboratory or establish somatic origin from alleles alone.
- Choose `paired_gt` for informative VCF or Sarek. Identify the Sarek tumour with `vcf_tumour_id`. A joint VCF may use manifest tumour names directly. Each PASS ALT requires a complete tumour genotype carrying its own index and a complete matched normal genotype lacking it. If present, the pipe-delimited AS_FilterStatus must include PASS for that allele. Missing calls, reference-only tumours, filtered alleles and symbolic records are recorded separately. Caller-specific noninformative GT conventions are unsupported. Use `certified_sites` only for one documented, biallelic, FORMAT-free PASS tumour VCF per file. Use `certified_table` for prefiltered MAFs with Tumor_Seq_Allele2 as ALT. Missing read fields remain unknown.
- SNVs require exact chr1–chr22 names, one-based coordinates, matching uppercase FASTA REF and distinct A/C/G/T alleles. The audit retains unsupported rows including MNVs and indels. Deduplication uses study-qualified donor, chromosome, position, REF and ALT. Cohort filtering applies the existing rule to the selected donors' unique validated SNV burdens, including zero counts, before intersecting masks. Whole-genome coding passengers remain in the background.
- `scope=input_only` requires the complete autosomal projection of the pinned FASTA, `callability_source=unknown_proxy`, mask name NA and the native caller off. It produces validated inputs only. Real cohort intersections require separate approval. `scope=synthetic` requires per-donor synthetic BED0 masks. Supply sorted, disjoint half-open intervals in plain text or gzip. All selected and retained donors, including zero-event donors, constrain the intersection. An empty mask leaves no testable bases. Static annotation tracks are proxies.
- Extra analysis processes, pooling, indels, implicit reference overrides, null calibration and combination are unavailable on this bounded path. For a synthetic standalone relocation check, `bin/simulate_null.py --callable-bed cohort_territory.bed.gz` restricts both SNV origins and possible destinations. Supply the other simulator arguments as usual. This option provides no calibration guarantee.

Strict input uses [the lock contract](../assets/schema_strict_lock.json) and the [reviewed derivative](references.md#strict-derivative-v1) for `input_only`. Give a verifiable external source identifier such as `matched_signed_PASS:receipt-001`. Attestation requires independent review. The public entry types are VCF, Sarek VCF and MAF. The internal table fixture is used only for software regression. Native strict execution is restricted to the locked demonstration assets, donor masks and canonical event digest. Use a fresh output directory for each distinct run. Never combine prior outputs with a different audit.

## Synthetic review probe

The [caller audit](caller_audit.md) is a separate synthetic test harness. The pipeline exposes no audit or external-signature parameter.
