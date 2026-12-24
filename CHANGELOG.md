# khalofx/noncodingdrivers: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0 - [unreleased]

- Add isolated synthetic caller diagnostics for test availability, genome startup, native versus pooled reporting and frozen external signatures. Production parameters and ranking remain unchanged.

- Run the public pipeline-download smoke test on the actual PR head commit using the locked `test_strict` synthetic fixture, without the restricted OncodriveFML caller. Keep the container cache comparison and the existing authorised caller tests. Preserve the release branch guard while comparing GitHub repository names case-insensitively.

- Added an offline recipe for evaluating an isolated GRCh38.p14 autosomal reference. The workflow does not load this candidate.

- Added a separate strict catalogue recipe, fragment-based reviewed-region concordance, source checks and explicitly unqualified strict reports. Historical references and the default catalogue are unchanged.

Initial release of khalofx/noncodingdrivers, created with the [nf-core](https://nf-co.re/) template (nf-core/tools 4.2.2).

### `Added`

- Opt-in locked GRCh38 autosomal SNV audit with a complete specimen roster, genotype-specific ALT attribution, synthetic callable intersections and per-element technical QC. The public `test_strict` profile runs exploratory ActiveDriverWGS after a BSgenome sequence check. Existing exploratory defaults are unchanged.

- Options of the null simulation, all off by default (the default null is unchanged):
  `--null_exclude_drivers` and `--null_min_distance` (steps 1 and 3 of PCAWG's Sanger simulation:
  SNVs in the CDS, TERT promoter, NEAT1 and MALAT1 removed before the move; moved SNVs within the
  given distance of their origin dropped), and `--null_indel_model repeat` (with `--test_indels`:
  indels move only to positions with the same repeat context). New asset
  `assets/null_exclude_regions.GRCh38.bed`; new checks `NULL_EXCLUDE_GTF_MISSING` and
  `NULL_INDEL_MODEL_NEEDS_INDELS`. Calibration results in `docs/validation.md`.
- Pooled cohorts (`--pooled_cohorts`, a CSV `pool,cohort,cancer_type`): groups of cohorts, named by
  cohort or by the samplesheet's `cancer_type`, that are analysed together as one more cohort next
  to their member cohorts. A pool's table is its members' tables after their own sample filters,
  with the donor rule applied over the pool and no second hypermutator rule; every later step treats
  the pool like a cohort. `mutations/<pool>.pool_members.tsv` lists the members. Six `POOL_*`
  checks stop the run before any task. Off unless the table is given; cohort results do not change.
- Cross-cohort summary (`CROSSCOHORTSUMMARY`, `bin/cross_cohort_summary.py`) for a run with two or
  more cohorts, pooled cohorts included: `cross_cohort/cross_cohort_elements.tsv` (the cohorts and
  pools in which each significant element is significant; `pooling_status`),
  `cross_cohort/cross_cohort_long.tsv` and a MultiQC table. Descriptive: read from the consensus
  tables, no value changes.
- Repository metadata: `CITATION.cff`, the author's affiliation in the manifest, and a metro map of
  the workflow (`docs/images/metro_map.svg`, shown in the README and named in `manifest.diagram`).
  `docs/validation.md` states the access tier and citation terms of the PCAWG consensus mutation
  file, and `CITATIONS.md` cites it.
- PCAWG-style element catalogue as the default `element_catalogue` (datasheet `1.3.0`):
  `GRCh38_pcawg_style.gencode_v50.bed` (642,261 elements), the element definitions of Rheinbay et
  al. 2020 rebuilt natively on GRCh38 from GENCODE v50 (promoter core, UTRs, splice sites, lncRNAs,
  small RNAs, miRNA precursors, predicted tRNAs), miRBase v23.1 mature miRNAs, Regulatory Build 110
  enhancers trimmed to SCREEN V4 cCREs, and Regulatory Build 110 CTCF, open chromatin and TF sites.
  Recipe script `assets/recipes/build_pcawg_style_catalogue.py` with its unit test; recipe and
  departures from Rheinbay et al. in `docs/references.md`; the catalogue benchmark against the
  Regulatory Build catalogue in `docs/validation.md`. The Regulatory Build catalogue stays available
  with `--elements_bed`. New acceptance reference `tests/regression/reference_pcawg_style.json`
  (Liver-HCC-public, LIRI-JP, PACA-CA and SYNTH-NC on the new catalogue). `test_full` runs SYNTH-NC
  v2 (the six designs planted in elements of the new catalogue; test-datasets `data/synth_nc_v2/`),
  scored by the new `benchmarks/score_synth_nc.py`.
- Post-Phase-2 regression reference `tests/regression/reference_phase2.json` (re-baseline of
  Liver-HCC-public, LIRI-JP, PACA-CA and SYNTH-NC at `fed4b01`), read by
  `benchmarks/compare_to_baseline.py --baseline` and `benchmarks/validate_liver_hcc.py`;
  `baseline.json` stays the frozen pre-v1 baseline. Re-baseline section in `docs/validation.md`
  (null calibration and the Rheinbay benchmark on seven PCAWG cohorts).
- Caller support next to `is_consensus` (`bin/combine_pvalues.R`): `n_nominal_callers` (combined
  callers with p < 0.05 on their own) and `caller_support` (`all_callers`, `some_callers`,
  `one_caller`, `no_caller`), carried into the driver evidence table (item `caller_support`) and
  counted for the significant elements in the MultiQC run overview. Descriptive; no q-value or call
  changes.
- One sample per donor when donor information is given (`COHORT_FILTER`, before the hypermutator
  rule): the samplesheet column `donor` (vcf and sarek rows) and `--donor_map` (TSV sample, donor; for
  maf and mutations rows). Of the samples of one donor the first in alphabetical order is kept
  (IntOGen); `sample_filter.tsv` gains `donor` and `removed_by`. Without donor information nothing
  changes.
- Hypermutator filter applied once to each cohort table, before every caller (local
  `COHORT_FILTER`, `bin/filter_hypermutators.py`): `--hypermutator_filter intogen` (default; more
  than `--hypermutator_min_mutations` 10,000 mutations and above Q3 + `--hypermutator_iqr_factor`
  1.5 x IQR of the cohort), `cap` or `none`. Removed samples and rows are published under
  `mutations/` and listed in the MultiQC report; MutEnricher's per-sample VCFs of removed samples
  are dropped too. ActiveDriverWGS's own filter is off by default (`--adwgs_filter_hyper_mb`; the
  package default 30 had removed 29 of 70 MELA-AU donors from ActiveDriverWGS only).
- Published-cohort validation and component checks against independent re-implementations in
  `docs/validation.md`; nf-test `tests/activedriverwgs_shards.nf.test` (shard size and element
  boundary of the ACTIVEDRIVERWGS module); recomputed Benjamini–Hochberg assertions in the
  COMBINEPVALUES test; `benchmarks/activedriverwgs_readme.R` (the ActiveDriverWGS README example
  through the module's script).
- Entry tiers `vcf`, `sarek` and `maf` (`assets/schema_input.json`) through the
  `INPUT_HARMONISATION` subworkflow: contig renaming (nf-core `bcftools/annotate`), MAF split per
  tumour and conversion with maf2vcf.pl (local `MAF2VCF`, vcf2maf 1.6.22), sorting, normalisation,
  PASS and primary-chromosome filtering and the canonical cohort table (nf-core `bcftools/sort`,
  `bcftools/norm`, `bcftools/view`, `bcftools/query`, gawk); per-sample PASS VCFs published. The
  canonical `mutations` tier is kept for the test profile and the regression gates only.
- Assembly check of every row against the FASTA of its declared build (local `ASSEMBLYCHECK`, EBI
  vcf_assembly_checker 0.10.2): below `--assembly_min_match` (0.99) the run stops with
  `ASSEMBLY_MISMATCH` before any caller.
- Opt-in GRCh37/hg19 liftover (`--allow_hg19_liftover`; nf-core `picard/liftovervcf`) with the
  rejected records published; hg19 rows without the opt-in stop with `ASSEMBLY_NOT_ENABLED`.
- Reference datasheet `assets/references/GRCh38.yml` (schema `assets/schema_references.json`): the
  validated GRCh38 reference set with checksums, paths relative to `--reference_base`; explicit
  parameters take precedence. Asset recipes in `docs/references.md`. `datasheet_version` 1.2.0
  (Step 7A keys); licence keys for CADD, COSMIC, ENCODE data, AlphaGenome AVI and the user-staged
  UCSC hg19ToHg38 liftover chain (`liftover_chain_licence`: non-commercial use by independent
  researchers and nonprofits, redistribution with UCSC's README), summarised in `licence_summary`.
- Driver discovery (`DRIVER_DISCOVERY`) on a CDS-excluded element catalogue (the PCAWG-style catalogue above):
  ActiveDriverWGS 1.2.1 (sharded, FDR over all shards) and OncodriveFML 2.5.0 with CADD v1.7
  (licence-gated: `--accept_oncodrivefml_licence`); MutEnricher 1.3.3 as a QC-only caller
  (`--run_mutenricher`). Element coordinates as fragment spans with `n_fragments`. OncodriveFML's
  two coordinate conventions (elements mapped 1-based inclusive, CADD scored over exactly the BED
  interval) are documented in its module and `docs/validation.md`; the adapter is unchanged.
- P-value combination (`COMBINEPVALUES`): the empirical Brown's method (default) or ACAT sets
  `consensus_q` (Benjamini–Hochberg, `--fdr_threshold`); ACAT, robust rank aggregation and caller
  votes are published as sensitivity columns; `--skip_acat` where the ACAT package is unavailable.
- OncodriveCLUSTL 1.2.0 (`--run_oncodriveclustl`, off by default; local `ONCODRIVECLUSTL`, public
  image `ghcr.io/khalofx/noncodingdrivers-oncodriveclustl:1.2.0` from `containers/oncodriveclustl`
  with the bundled COSMIC CGC list reduced to its header), reported alongside the consensus:
  `p_oncodriveclustl`/`q_oncodriveclustl` (`P_`/`Q_ANALYTICAL`) carried in the consensus table,
  cluster counts in the evidence table. The regions are prefiltered to the ids with at least
  `--oncodriveclustl_element_mutations` SNVs inside the task (`bin/oncodriveclustl_prefilter.py`; exact) and
  run in shards of `--oncodriveclustl_shard_size` ids with one cohort signature and q-values over
  all shards (`bin/merge_oncodriveclustl_shards.py`). It reads the OncodriveFML bgdata genome.
- `--consensus_callers` (default `activedriverwgs,oncodrivefml`): the callers whose p-values are
  combined (`combine_pvalues.R --callers`). Every other enabled caller is reported alongside: its
  `p_`/`q_` columns are carried in the consensus and evidence tables, not combined. Validation
  stops unknown names, MutEnricher, duplicates, a named non-default caller that is not run and an
  empty combined set; combining a non-default caller prints the opt-in warning. Caller roles in
  `driver_evidence.tsv` (`caller_role_<caller>`), the MultiQC run summary and the methods text,
  written only when a caller is reported alongside, so the default outputs are unchanged.
- Variant flags (`VARIANT_FLAGS`, on by default; flag, never filter): ENCODE Blacklist v2, GIAB v3.6
  segmental duplications and low mappability, Umap k100 uniqueness (nf-core `bedtools/intersect`,
  `bedtools/coverage`, `bedtools/subtract`) and gnomAD v4.1 genomes germline flags (nf-core
  `echtvar/anno`; archive built with `echtvar/encode`); element-level fractions and callable
  fraction.
- PCAWG-style post-filter flags (`POSTFILTERFLAGS`: minimum support, mappability, maximum sample
  fraction; `--postfilter_mode pcawg` adds `q_postfilter`) and the long-form evidence table
  (`WRITEDRIVEREVIDENCE`, `evidence/<cohort>.driver_evidence.tsv`, layout
  `assets/schema_driver_evidence.json`). Evidence tiers are assigned downstream from this table.
  Each annotation or context layer that is on adds element-level summary items per significant
  element (`avi_*`, `opencravat_*`, `cosmic_*` counts only, `cancer_gene_*`, `re2g_*`, `ccre_v4_*`;
  read from the layer's own table, never filtering or re-ranking); with every layer off the table is
  unchanged.
- Null calibration (`NULL_CALIBRATION`, `--run_null_calibration`, off by default): neutral copies
  of each cohort (each SNV moved within +/- 50 kb to the same trinucleotide, same patient) re-run
  through the callers; inflation factor, null discoveries and QQ points per caller and
  combination, with a one-sided `--null_lambda_band` gate. Reported only. OncodriveCLUSTL, which
  tests only clustered elements, gets a false-positive-rate check per null replicate instead of the
  median-p lambda (`null_calibration/<cohort>.null_fpr.tsv`: analysed and tested null elements,
  counts at p <= 0.05, p <= 0.01 and q < FDR; `null_fpr_oncodriveclustl` in the evidence table).
- Annotation layers of the significant elements (`EXPLAIN`; none filters or re-ranks): candidate
  mutations per patient on the element fragments (nf-core `bedtools/intersect`), nearest GENCODE
  gene TSS with a strand-aware signed distance (nf-core `bedtools/closest`), ENCODE regulatory
  context per tissue and layer (`--run_regulatory_context`; nf-core `bedtools/coverage`,
  `bedtools/map`), Ensembl VEP 116.3 on candidate mutations (`--run_vep`; nf-core
  `ensemblvep/vep`, offline cache) and motifbreakR 2.24.0 on candidate SNVs (`--run_motifbreakr`;
  JASPAR 2026 CORE vertebrates bundled).
- AlphaGenome Variant Impact scores of the candidate SNVs (`--run_alphagenome_avi`, off by
  default, needs `--run_vep`): the Ensembl VEP AVI plugin of the ensembl-vep 116.3 image adds
  `AVI_PHRED` and `AVI_RAW` to the VEP table; gawk adapters write `candidates/avi/<cohort>.avi.tsv`
  (one row per candidate variant with `avi_status`) and `<cohort>.avi.element_summary.tsv`. The
  user-downloaded score file (`--alphagenome_avi`, datasheet key `alphagenome_avi` with the file
  name and MD5s of the download of 2026-11-07) is checked with its `.tbi` before any task (`AVI_NEEDS_VEP`,
  `AVI_FILE_MISSING`, `AVI_INDEX_MISSING`), and `AVI_TABLE` fails when the plugin did not load.
  Annotation only; with the layer off the VEP command is unchanged.
- OpenCRAVAT 3.2.4 on the candidate mutations (`--run_opencravat`, off by default; local
  `OPENCRAVAT` with gawk adapters): `oc run -l hg38` with the annotators `ccre_screen`, `repeat`
  and `clinvar`, joined back to the candidates by chrom, pos, ref and alt
  (`opencravat/<cohort>.opencravat.tsv`). Telemetry is neutralised: every remote address of the
  OpenCRAVAT configuration is a closed local port, every connection attempt is audited
  (`<cohort>.opencravat.network.tsv`) and a non-local one fails the task, and the locally saved
  metrics payload is deleted (`<cohort>.opencravat.telemetry.tsv`). No liftover: the image holds
  no `hg19` annotator and no UCSC chain file, so `encode_tfbs` is not included.
- Optional cohort-level signature QC (`--run_sigprofiler`; nf-core `sigprofiler`).
- MultiQC 1.35 report with a per-cohort run summary (`RUNSUMMARYMQC`).
- Pipeline-owned images `ghcr.io/khalofx/noncodingdrivers-{utils,activedriverwgs,mutenricher,combinepvalues,motifbreakr,oncodriveclustl,opencravat}`,
  built from `containers/` by `.github/workflows/build-containers.yml` and pinned by digest; the
  OncodriveFML image is built locally from `containers/oncodrivefml/`.
- Profiles `test` (synthetic TERT-window cohort), `test_full` (SYNTH-NC, synthetic genome-wide
  cohort with planted drivers) on `Khalofx/noncodingdrivers-test-datasets`, and the `karakoram`
  site profile.
- Regression baseline records (`tests/regression/`) and gate tools (`benchmarks/`); pytest and ruff
  CI.
- Context layers (`CONTEXT_LAYERS`, after `EXPLAIN`; each off by default, annotation only, own
  tables): COSMIC known-cancer context (`--run_cosmic_context`, local `COSMICCONTEXT`,
  `bin/cosmic_context.py` ported from `benchmarks/cosmic_compare.py`): exact GRCh38 matches of the
  candidate mutations in the user's own COSMIC Non-Coding Variants file, given at run time
  (`--cosmic_ncv`, `--cosmic_release`, `--cosmic_ncv_md5`; never in the datasheet), with file-name
  release and assembly checks, MD5 and provenance JSON and exact sample-name self-overlap flags;
  counts in `cosmic/`, COSMIC records only in `cosmic/restricted/` with a NOTICE.
- Cancer gene-list labels (`--cancer_gene_list`, local `CANCERGENECONTEXT`): nearest gene, nearest
  protein-coding gene (nf-core `bedtools/closest` on protein_coding TSSs) and ENCODE-rE2G targets
  against the COSMIC Cancer Gene Census or a plain list (`cancer_genes/`).
- ENCODE-rE2G enhancer-gene links (`--run_enhancer_gene_links`, `--enhancer_gene_tissues`; nf-core
  `bedtools/intersect` and gawk): links per element and file with the self-promoter split and the
  agreement with the nearest gene (`enhancer_gene/`). Coverage table
  `assets/references/encode_re2g.GRCh38.tsv` (12 tissues supported; 407 DNaseOnly files selected:
  the 11-file liver set and the normal tissue samples of the other tissues); an unsupported or
  unstaged tissue stops the run, never a substitute.
- SCREEN Registry V4 cCRE overlay (`--run_ccre_overlay`, optional `--ccre_celltype_tissues`): V4
  classes, covered fraction and dominant class per element (`ccre/`). Datasheet keys
  `enhancer_gene_dir`, `ccre_v4_bed` (ENCFF420VPZ, MD5 checked at start), `ccre_v4_md5`,
  `ccre_v4_rows`, `ccre_v4_source`, `ccre_celltype_dir`; staging recipe in `docs/references.md`.
- `--test_indels` (default `false`) and `--indel_max_size` (20): ActiveDriverWGS and OncodriveFML also
  test insertions and deletions of at most `--indel_max_size` bases. ActiveDriverWGS receives a
  deletion with its span (overlap rule of the package), OncodriveFML the rows of the cohort table with
  its `[[indels]]` block set by the module (`include = True`, `method = 'max'`, `max_consecutive = 7`).
  Off by default: in the calibration runs (`docs/validation.md`, Insertions and deletions) no null
  element reached q < 0.1, but OncodriveFML was mildly inflated on the elements that hold indels
  (lambda up to 1.27, limit 1.2) and the liver hits gained with indels are mostly known targets of a
  transcription-associated indel process. OncodriveCLUSTL, MutEnricher and the annotation steps keep
  using SNVs only (`docs/usage.md`, Insertions and deletions).
- FDR within element classes: `--fdr_scope class` (new default) computes the Benjamini-Hochberg
  q-values (`ebm_q`, `acat_q`, `rra_q`, `consensus_q`) within each element class of the cohort, as
  Rheinbay et al. (2020) controlled the FDR within each element type; `--fdr_scope cohort` keeps one
  list over all elements (the behaviour until now). The class of each element comes from
  `--element_classes` (TSV `element_id`, `element_class`); the datasheet (`1.4.0`) supplies the table
  of the default catalogue, written by the catalogue recipe. Without a table the run uses `cohort`
  and logs `FDR_SCOPE_NO_CLASS_TABLE`. The consensus table gains four closing columns
  (`element_class`, `fdr_scope`, `n_class_tested`, `consensus_q_pooled`); without them a table
  computed with `cohort` is byte-identical to the earlier one. `q_postfilter`, the null calibration
  and the MultiQC run summary follow the scope; under `class` the evidence table adds
  `consensus_q_pooled` and `element_class`. Each class is its own list, so a run can hold more false
  elements than under `cohort` (calibration in `docs/validation.md`).
- Indel-process check (`--test_indels` with a GENCODE GTF; module `INDELPROCESS`, `bin/indel_process.py`):
  the per-gene test of PCAWG for localized indel hypermutation (share of 2-5-base indels and indel
  rate against all protein-coding and lncRNA genes, binomial tests, q < 0.1 in both; Rheinbay et al.
  2020, Supplementary Information section 19) in `indel_process/<cohort>.indel_process.genes.tsv`, and
  per element its indel counts, distinct indel sites, the flagged genes it overlaps and a status
  (`flagged`, `flagged_only_with_element`, `not_flagged`) in
  `<cohort>.indel_process.element_summary.tsv`. Five evidence items for significant elements
  (`indel_process_n_genes`, `indel_process_n_genes_without_element`, `indel_share_2to5`,
  `indel_n_sites`, `indel_max_patients_per_site`). Flag only. New warning `INDEL_PROCESS_GTF_MISSING`.
- motifbreakR writes `<cohort>.motifbreakr.not_assessed.tsv`: the candidate mutations it did not scan
  (insertions, deletions, multi-base substitutions, contigs outside the genome package), with the reason.
- Null simulation for indels: with `--run_null_calibration` and `--test_indels`, `bin/simulate_null.py`
  (`--indels`) also moves each insertion and deletion to a random position within +/- `--null_window`
  bases, in the same patient, with the same 5' and 3' neighbouring reference bases (the Broad
  simulation of PCAWG, Rheinbay et al. 2020, Supplementary Information section 6; a moved deletion
  must also be left-aligned). The SNV rows of a null copy do not depend on the option, and without
  `--test_indels` the null copies are unchanged. New `indel*` rows in
  `simulation/<cohort>.null<r>.null_summary.tsv`.

### `Changed`

- Regression reference `tests/regression/reference_rb17.json` for runs at the current defaults
  (datasheet 1.4.0, q-values within each element class): the re-baseline of task 1.7 on the seven
  benchmark cohorts, the pool `Digestive`, Liver-HCC-public and SYNTH-NC v3, with the null
  calibration (results and the failed null-gate cells in `docs/validation.md`). The older references
  stay for runs with the cohort scope or the Regulatory Build catalogue.
- `-profile test_full` runs SYNTH-NC v3 (SNVs and indels, with an indel-only planted driver) in place
  of v2.

- OncodriveFML simulates with the cohort's trinucleotide signature
  (`assets/oncodrivefml.CADD_GRCh38.conf`: `[signature] method = 'complement'`,
  `normalize_by_sites = 'whole_genome'`; was `method = 'none'`), chosen by a pre-registered
  null-calibration experiment on five cohorts (`docs/validation.md`): without a signature, null
  data gave OncodriveFML q < 0.1 in ESAD-UK (7 elements) and PRAD-CA (2). Every OncodriveFML
  p-value changes. The module no longer passes `--sequencing wgs`, which overrode the
  configuration's `normalize_by_sites`; a configuration given with `--oncodrivefml_conf` is used
  as written.

- MutEnricher (QC-only, `--run_mutenricher`): `callers/mutenricher/<cohort>.mutenricher.tsv` is now
  the tool's region (burden) test table; the table that Fisher-combines it with the hotspot test is
  published as `<cohort>.mutenricher.hotspot_combined.tsv` and documented as exploratory. On
  shuffled ESAD-UK data the combined table called 600–685 regions per replicate at the tool's FDR <
  0.1 (region test: 0–3), because the hotspot test forms its windows from the mutations it then
  tests. A hotspot candidate now needs at least 5 mutations from at least 3 samples
  (`--min-hs-vars 5 --min-hs-samps 3`, the exome-run setting of Soltis et al. 2020; tool defaults 3
  and 2), which lowers the chance calls to 4–8 per replicate without calibrating the test
  (`docs/validation.md`). MutEnricher never enters the combination: no consensus result changes.
- Signature QC (`--run_sigprofiler`) rebuilt. The nf-core `sigprofiler` module could not run: its
  image's SigProfilerMatrixGenerator 1.3.5 fails the in-task GRCh38 install since the Alexandrov
  lab replaced that archive, and it started one SigProfilerExtractor worker per core of the node.
  New `SBS96MATRIX` (`bin/sbs96_matrix.py`) counts the SBS96 matrix on the pipeline's own GRCh38
  FASTA with SigProfilerMatrixGenerator 1.6.0's rules (identical matrices on Liver-HCC-public,
  MELA-AU and ESAD-UK, apart from two ESAD-UK SNVs in chrY PAR1, which MatrixGenerator's reference
  masks); new `SIGPROFILEREXTRACTOR` runs SigProfilerExtractor 1.6.1 on it in the new
  pipeline-owned image `containers/sigprofiler`: no reference download, the task's CPUs, root seed
  `--seed`, COSMIC v3.6. `--sigprofiler_genome`, the nf-core `sigprofiler` module and
  `assets/awk/sigprofiler_input.awk` are removed. New start-up check `SIGPROFILER_FASTA_MISSING`.
- Element flags and post-filter: `n_mutations`, `n_patients` and `max_sample_fraction` count the rows of
  the mutation classes the callers test (SNVs; indels with `--test_indels`). Until now they also
  counted indel and multi-base substitution rows, which no caller tested. The element's other rows
  are in the new last column `n_rows_not_tested` of `<cohort>.element_flags.tsv`; the mask fractions
  still describe all the element's rows.

### `Fixed`

- P-value combination (`bin/combine_pvalues.R`): the EBM covariance of each pair of combined callers
  is estimated from the elements both tested. Before, it came only from the elements tested by
  every combined caller, so a caller that tests few elements (OncodriveCLUSTL when it is named in
  `--consensus_callers`) changed the combined p-value of elements it did not test, and with one or
  two such elements `ebm_p` was the first caller's p-value without a warning. Two combined callers
  with one or two elements in common now stop `--combination_method ebm` with a message (`acat`
  writes `ebm_p` NA). A caller with identical p-values no longer stops the combination (covariance
  0 for its pairs), and a table with one tested element no longer stops in the rank aggregation.
  Results with the default callers are unchanged.
- MultiQC overview: an element with a consensus q of exactly 0 is counted as significant.
- `--run_oncodrivefml` or `--run_oncodriveclustl` without the bgdata genome (`--oncodrivefml_genome`
  or `--reference_base`) stops the run before any task (`ONCODRIVEFML_GENOME_MISSING`).
- OncodriveCLUSTL prefilter: contig names are compared without a leading `chr`, so a catalogue named
  `1, 2, ...` is tested (before, no element was kept).
- Evidence table, scope `nominal`: every element below `--fdr_threshold` is written when the
  threshold is above 0.25.
- A cohort with fewer caller tables than callers stops the run (`CALLER_TABLE_MISSING`) instead of
  being dropped from the consensus.
- Samplesheet message for `assembly`: GRCh37/hg19 rows are accepted with `--allow_hg19_liftover`.

- `benchmarks/validate_liver_hcc.py --layer full` reads `candidates/<cohort>.candidates.tsv`, the
  current name of the candidate table.
- ActiveDriverWGS element boundaries: the module passes BED start + 1 (ActiveDriverWGS reads closed
  1-based ranges), so it tests the same bases as the other callers; before, the base 5' of each
  fragment was counted too (46-386 elements per validation cohort counted more patients). The
  wrapper keeps one-base elements (start == end).

### `Dependencies`

| Tool                  | Version |
| --------------------- | ------- |
| ActiveDriverWGS       | 1.2.1   |
| OncodriveFML          | 2.5.0   |
| OncodriveCLUSTL       | 1.2.0   |
| MutEnricher           | 1.3.3   |
| EmpiricalBrownsMethod | 1.34.0  |
| ACAT                  | 0.91    |
| RobustRankAggreg      | 1.2.1   |
| bcftools              | 1.25    |
| bedtools              | 2.31.1  |
| csvtk                 | 0.37.0  |
| echtvar               | 0.2.4   |
| gawk                  | 5.3.1   |
| Picard                | 3.5.0   |
| vcf2maf               | 1.6.22  |
| vcf-validator         | 0.10.2  |
| Ensembl VEP           | 116.3   |
| motifbreakR           | 2.24.0  |
| universalmotif        | 1.28.0  |
| VEP AVI plugin        | 116     |
| OpenCRAVAT            | 3.2.4   |
| SigProfilerExtractor  | 1.6.1   |
| SigProfilerAssignment | 1.1.6   |
| MultiQC               | 1.35    |
