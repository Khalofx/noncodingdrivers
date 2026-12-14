# Pooled cohorts (`--pooled_cohorts`) test data

- `SYNTH-ALL.mutations.tsv`: the SYNTH-TERT cohort table of the test profile (30 donors, 463 rows;
  `data/synthetic_tert/mutations.tsv` of Khalofx/noncodingdrivers-test-datasets).
- `SYNTH-A.mutations.tsv`, `SYNTH-B.mutations.tsv`: its rows of donors D01-D15 and D16-D30, so the
  pool of A and B holds the rows of SYNTH-ALL.
- `donor_map.tsv`: D01 (SYNTH-A) and D16 (SYNTH-B) share a donor, so the donor rule removes D16 in
  SYNTH-ALL and in the pool, and in neither half.
- `pools.csv`: the pool SYNTH-AB, selected by cancer type and, a second time, by cohort.
- `pools_*.csv`: one table per `POOL_*` error.

The samplesheets are written by `tests/pooled_cohorts.nf.test` with the absolute paths of these
tables.
