# Review-only caller diagnostics

These test probes are isolated from the discovery workflow. All reports have `publication_qualified=false`. Ordinary input, score estimation, exclusions, result tables, multiple testing and ranking are unchanged. No reference or catalogue is activated. The examples describe synthetic engineering checks only.

## Run the portable status example

Use Python 3.11 from the repository root. The input is a [fabricated two-ID fixture](../tests/data/caller_audit/README.md) under the project licence. Choose a new output directory each time.

```bash
python3 bin/caller_audit.py \
    --bundle tests/data/caller_audit \
    --plan-sha256 232609dac5c878b3eb14776b17e275eb29ceb2bf6343465f6f2830285a4fd034 \
    --out review-demo
```

The equivalent isolated DSL2 test is `nf-test test --ci tests/caller_audit.nf.test`. A fitted one on X is nonsignificant at the illustrative 0.05 comparison. Y has no target event. Its formatted ones must produce no valid decision. These are fabricated observations. The probe does not run a caller.

## Contract

Freeze [plan.json](../assets/caller_audit.schema.json) before dispatch. The key is cohort, caller, arm including presentation and element ID. Preserve donor labels, including donors with no events. BED0 [a,b) includes POS1 a+1 through b. Multiple nonoverlapping fragments of one ID define one test. Count a shared mutation separately for each overlapping ID.

The finalizer takes a trusted external plan digest and an independently collected `results.json` with that digest, numeric process exit and one record per declared ID. [Example](../tests/data/caller_audit/results.json). Keep the native files, ordered events, opportunity and assignment records, launcher, configuration and hashes separately. The finalizer checks supplied metadata. It cannot authenticate the observation source by itself. Compare against original records and validate all parent digests independently before relying on it.

- `hypotheses.tsv` distinguishes BLOCKED, UNTESTED, UNAVAILABLE, FAILED, UNRESOLVED and TESTED. Absent probabilities remain empty. Score availability, fitted status and adjustment eligibility are separate. Missing QC is unknown. Partial scores and order-sensitive results retain the original numbers.
- `families.tsv` separates the native invocation from pooled wrapper adjustment. A placeholder can occupy a denominator slot without a usable test. For FML, at least two scored donors and an available p are required for eligibility. If at most one row qualifies the caller emits no q. No new adjustment occurs.
- `run.json` records plan, result and output hashes and completeness. A missing worker or nonzero exit invalidates the run even if a table exists. Check the exit and receipt. Never reuse an incomplete report. A complete report can document a scientific failure.

## Native review paths

These paths require separate private frozen synthetic fixtures, exact versions, reference checks and authorization. Do not put protected material in the repository.

**ActiveDriverWGS 1.2.1.** The optional paired argument `--audit-dir NEW_DIR` on the R runner requires a fresh single-worker hg38 session, synthetic mode, a pinned 22-contig identity table and the matching first-party helper. The diagnostic launcher supplies `D82_AUDIT=synthetic` and `D82_GENOME_LOCK`. These settings alone cannot authorize an input. An optional full-sequence receipt is reusable only inside the same verified image and job. Sequence identity is still checked for the exercised chromosome. The upstream element adapter supplies closed 1-based ranges. The helper attaches the genome before lookup. Cold first access also showed R stack imbalances without the caller. The cause and portability of the workaround remain unresolved. Capture stderr outside R and stop on stack, fit or unclassified warnings.

Before loading the caller or creating an audit directory, the runner takes a bounded snapshot of each local file and compares its SHA256 against the fixed list of permitted input pairs. It parses the authenticated bytes. Six ordered synthetic mutation tables share a panel at shard size 5000 and hypermutator setting 30 or Inf. Only one presentation is also permitted with a singleton shard or the expanded empty-window panel, both at setting 30. Altering a row, reordering to an unlisted presentation or combining otherwise valid files outside these 14 configurations stops the audit. This check assumes a trusted checkout, executable environment and `sha256sum`. It protects the audit input contract only.

Run `Rscript --vanilla tests/audit_fixture_gate.R` from the repository root with base R and `sha256sum` to verify rejection of a fabricated mutation table of the expected shape. This check needs no genome or native package. A positive audit replay requires the separately authorized frozen inputs. The ordinary pipeline does not invoke the audit.

Track admission, each attempt and its parent, full native rows before pooling, direct replay through the [exported interface](https://cran.rstudio.org/web/packages/ActiveDriverWGS/vignettes/ActiveDriverWGSR.html), conditions and the unmodified wrapper output. A direct replay is a separate call. Its p-value does not replace a top-level result or recover an absent adjusted statistic. Native BH uses the individual invocation. The existing wrapper pools formatted rows across successful invocations. Multiple distinct target channels in one donor can change the retained channel under input reversal. Preserve the disagreement. No sorting or thinning remedy is provided.

**OncodriveFML 2.5.0.** The standalone `audit_signature.py` restricts file mode to digest-pinned synthetic SNV fixtures. The [native file interface](https://oncodrivefml.readthedocs.io/en/latest/inside.html) accepts a directional weight file. The probe requires exactly 192 forward trimer-to-ALT weights, verified support, an explicit arm and a fresh working directory. File arms use `--audit_signature` and pass exactly one native `--signature`. Pooled arms forbid that option. The test process SIGNATURE_PREFLIGHT only stages inputs and validates a command. A separate authorized execution requires both explicit execution and licensing flags. No caller image, score distribution or patient-level opportunity evidence is supplied here.

In the frozen single-worker diagnostic, unscoreable upstream assignments could consume a seed before exclusion. This limitation persists. Coordinate mapping, score queries, the statistical implementation and the exploratory pooled default are unmodified. Neither these observations nor the external signature establish caller calibration, a correct real-cohort background or detection sensitivity.
