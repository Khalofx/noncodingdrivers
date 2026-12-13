#!/usr/bin/env python3
"""Turn the pipeline's own result tables into MultiQC custom-content sections.

WHY THIS EXISTS. MultiQC summarises recognised QC logs (fastp, samtools, Picard).
noncodingdrivers starts from called variants, so no aligner or trimmer runs and its
outputs are tables. MultiQC would find nothing and emit an empty report, so the
run-level summary is generated from the tables themselves and handed to MultiQC as
custom content.

WHAT IT REPORTS, and what it deliberately does not.
  It reports counts that describe THE RUN: how many elements were tested, how many
  callers tested each, how many reached the combined-q threshold, and how many rows
  each caller wrote. When a caller is reported alongside (its p-values are carried in
  the consensus table but not combined; --consensus-callers names the combined ones),
  a caller-roles table labels every caller combined or reported alongside. With every
  caller combined (the default) that section is not written. When the q-values were
  computed within element classes (fdr_scope = class in the consensus table), a table
  gives the tested and significant elements per class.

  It does NOT rank candidates, does not name a "top hit", and does not describe any
  element as a driver. A QC report answers "did this run behave sensibly?", not
  "what did we find"; the consensus table and the explanation layer answer that.
  Putting a candidate list in a QC report invites it to be read as a result summary.

HONESTY RULES
  * an absent or unparseable value is None, never 0
  * a caller file that is absent yields an omitted section with a stated reason on
    stderr, never a zero
  * a header-only consensus table is a hard error, never an empty report

Usage
-----
    run_summary_mqc.py --consensus X.consensus.tsv \
        --caller-table X.activedriverwgs.tsv --caller-table X.oncodrivefml.tsv \
        --sample X --fdr 0.1 --outdir .
"""
import argparse
import csv
import gzip
import os
import sys

TAB = "\t"


def _open(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def read_tsv(path):
    with _open(path) as fh:
        return list(csv.DictReader(fh, delimiter=TAB))


def fnum(row, key):
    """float or None -- an unparseable or absent value is None, never 0."""
    v = row.get(key)
    if v is None or v == "" or v in ("NA", "nan", "NaN"):
        return None
    try:
        return float(v)
    except ValueError:
        return None


def esc(s):
    return str(s).replace('"', "'")


# Filename tokens that are NOT the caller name. Two conventions reach this script:
#   raw caller output   <sample>.<caller>.tsv             -> 3 fields
#   harmonised output   <sample>.<caller>.harmonized.tsv  -> 4 fields
# A fixed position is wrong for one of them: on the harmonised name the
# second-to-last field is "harmonized" for EVERY caller, which would collapse all
# callers into one map key and silently report a single row count.
_SUFFIX_TOKENS = {"harmonized", "harmonised", "tsv", "txt", "gz", "csv"}


def caller_name_from_path(path):
    """Derive a caller name from a table filename, suffix-convention agnostic.

    Strips trailing known suffix tokens, then returns the last remaining field --
    which is the caller under both conventions. A name with no caller field falls
    back to the first field so an unexpected file is visible rather than mislabelled.
    """
    parts = os.path.basename(path).split(".")
    while len(parts) > 1 and parts[-1].lower() in _SUFFIX_TOKENS:
        parts = parts[:-1]
    return parts[-1] if len(parts) >= 2 else parts[0]


def write_section(path, sid, name, description, plot_type, data, headers=None,
                  extra=None):
    """Emit one MultiQC custom-content YAML section."""
    out = []
    out.append('id: "%s"' % sid)
    out.append('section_name: "%s"' % esc(name))
    out.append('description: "%s"' % esc(description))
    out.append('plot_type: "%s"' % plot_type)
    out.append("pconfig:")
    out.append('    id: "%s_plot"' % sid)
    out.append('    title: "%s"' % esc(name))
    for k, v in (extra or {}).items():
        out.append('    %s: "%s"' % (k, esc(v)))
    if headers:
        out.append("headers:")
        for key, cfg in headers.items():
            out.append("    %s:" % key)
            for hk, hv in cfg.items():
                out.append('        %s: "%s"' % (hk, esc(hv)))
    out.append("data:")
    for sample, vals in data.items():
        out.append('    "%s":' % esc(sample))
        for k, v in vals.items():
            out.append("        %s: %s" % (k, v))
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--consensus", required=True)
    ap.add_argument("--caller", action="append", default=[],
                    help="name=path, repeatable")
    ap.add_argument("--caller-table", action="append", default=[],
                    help="path only; the caller name is derived from the filename "
                         "(repeatable). Preferred over --caller from Nextflow, so the "
                         "name-derivation rule lives in tested Python rather than in "
                         "an untested Groovy expression.")
    ap.add_argument("--fdr", type=float, default=0.1,
                    help="combined-q threshold reported as significant (the pipeline's --fdr_threshold)")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--consensus-callers", default=None,
                    help="comma-separated callers whose p-values are combined (the pipeline's "
                         "--consensus_callers); default: every caller of the consensus table")
    a = ap.parse_args()

    rows = read_tsv(a.consensus)
    if not rows:
        sys.exit("ERROR: %s has no data rows" % a.consensus)
    S = a.sample
    os.makedirs(a.outdir, exist_ok=True)
    written = []

    # ---------------- 1. run overview ----------------------------------------
    n_total = len(rows)
    has_q = any(fnum(r, "consensus_q") is not None for r in rows)
    # "q is not None", not "q or 1.0": a q of exactly 0 is significant
    qs = [(r, fnum(r, "consensus_q")) for r in rows]
    sig = [r for r, q in qs if q is not None and q < a.fdr] if has_q else []
    methods = sorted({r.get("combination_method", "") for r in rows} - {""})
    method = methods[0] if len(methods) == 1 else "unknown"
    votes = [fnum(r, "vote_count") for r in rows]
    vote2 = sum(1 for v in votes if v is not None and v >= 2)
    tested = [t for t in (fnum(r, "n_tested_callers") for r in rows) if t is not None]

    overview = {
        "elements_tested": n_total,
        "significant": len(sig) if has_q else 0,
        "multi_caller_agreement": vote2,
        "callers_run": int(max(tested)) if tested else 0,
    }
    support_headers = {}
    if "caller_support" in rows[0]:
        # caller support of the significant elements (COMBINEPVALUES; absent in older tables)
        overview["significant_all_callers"] = sum(1 for r in sig if r.get("caller_support") == "all_callers")
        overview["significant_one_caller"] = sum(1 for r in sig if r.get("caller_support") == "one_caller")
        support_headers = {
            "significant_all_callers": {"title": "Significant, all callers p<0.05", "format": "{:,.0f}",
                                        "description": "significant elements at which every combined caller has p < 0.05 on its own"},
            "significant_one_caller": {"title": "Significant, one caller p<0.05", "format": "{:,.0f}",
                                       "description": "significant elements carried by a single combined caller (the others p >= 0.05 or not tested)"},
        }
    # scope of the Benjamini-Hochberg correction (COMBINEPVALUES; absent in older tables = cohort)
    scopes = sorted({r.get("fdr_scope", "") for r in rows} - {"", "NA"})
    class_scope = scopes == ["class"]
    p = os.path.join(a.outdir, "%s_noncodingdrivers_overview_mqc.yaml" % S)
    write_section(
        p, "noncodingdrivers_overview", "noncodingdrivers: run overview",
        ("Counts describing this run. 'Significant' means combined q (%s) below %g within the "
         "element's class (Benjamini-Hochberg per element class) -- a statistical threshold, not a driver call."
         if class_scope else
         "Counts describing this run. 'Significant' means combined q (%s) below %g across the "
         "full element catalogue -- a statistical threshold, not a driver call.") % (method, a.fdr),
        "table", {S: overview},
        headers={
            "elements_tested": {"title": "Elements tested", "format": "{:,.0f}"},
            "significant": {"title": "Significant (q<%g)" % a.fdr, "format": "{:,.0f}"},
            "multi_caller_agreement": {"title": "Multi-caller agreement", "format": "{:,.0f}"},
            "callers_run": {"title": "Callers run", "format": "{:,.0f}"},
            **support_headers,
        })
    written.append(p)

    # ---------------- 1b. per element class (class-scoped FDR only) -----------
    # One Benjamini-Hochberg list per class: how long each list is and how many of its
    # elements are below the threshold. Counts only, no element is named.
    if class_scope and has_q:
        per = {}
        for r, q in qs:
            c = per.setdefault(r.get("element_class", "NA"), {"elements_tested": 0, "significant": 0})
            if q is not None:
                c["elements_tested"] += 1
                c["significant"] += 1 if q < a.fdr else 0
        p = os.path.join(a.outdir, "%s_noncodingdrivers_fdr_classes_mqc.yaml" % S)
        write_section(
            p, "noncodingdrivers_fdr_classes", "noncodingdrivers: elements per class",
            "The q-values of this run are Benjamini-Hochberg within each element class (--fdr_scope class). "
            "Elements with a combined q-value and elements below %g per class. Each class is its own list at this "
            "threshold, so a run can hold more false elements than under one cohort-wide list "
            "(consensus_q_pooled in the consensus table)." % a.fdr,
            "table", {"%s: %s" % (S, c): per[c] for c in sorted(per)},
            headers={
                "elements_tested": {"title": "Elements with a q-value", "format": "{:,.0f}"},
                "significant": {"title": "Significant (q<%g)" % a.fdr, "format": "{:,.0f}"},
            })
        written.append(p)

    # ---------------- 2. per-caller coverage ----------------------------------
    # The most useful QC number the pipeline has: a caller that silently tested far
    # fewer elements than its peers is the failure mode that has recurred here.
    pcols = sorted(c for c in rows[0] if c.startswith("p_"))
    if pcols:
        cov = {c.replace("p_", ""): sum(1 for r in rows if fnum(r, c) is not None)
               for c in pcols}
        p = os.path.join(a.outdir, "%s_noncodingdrivers_caller_coverage_mqc.yaml" % S)
        write_section(
            p, "noncodingdrivers_caller_coverage", "noncodingdrivers: per-caller coverage",
            "Elements for which each caller returned a p-value. Large differences are "
            "expected -- impact-based callers only score elements containing at least "
            "one mutation -- but a caller far below its peers indicates a truncated run.",
            "bargraph", {S: cov}, extra={"ylab": "elements with a p-value"})
        written.append(p)

        # ------------ 2b. caller roles (only when a caller is reported alongside) ----
        named = (cov.keys() if a.consensus_callers is None
                 else [c for c in a.consensus_callers.split(",") if c])
        roles = {c: ("combined" if c in named else "reported alongside") for c in cov}
        if any(r != "combined" for r in roles.values()):
            p = os.path.join(a.outdir, "%s_noncodingdrivers_caller_roles_mqc.yaml" % S)
            write_section(
                p, "noncodingdrivers_caller_roles", "noncodingdrivers: caller roles",
                "Combined callers enter the p-value combination (consensus_q, vote_count, "
                "n_tested_callers); callers reported alongside keep their own p- and q-values "
                "in the consensus table and are not combined.",
                "table",
                {"%s: %s" % (S, c): {"role": '"%s"' % roles[c], "elements_with_p": cov[c]}
                 for c in cov},
                headers={
                    "role": {"title": "Role"},
                    "elements_with_p": {"title": "Elements with a p-value", "format": "{:,.0f}"},
                })
            written.append(p)

    # ---------------- 3. raw caller output rows -------------------------------
    # Straight from the caller files, so a caller whose output never reached the
    # consensus join is visible even when its p-column is absent above.
    if a.caller or a.caller_table:
        pairs = []
        for arg in a.caller:
            if "=" not in arg:
                sys.exit("ERROR: --caller expects name=path, got %r" % arg)
            name, path = arg.split("=", 1)
            pairs.append((name, path))
        for path in a.caller_table:
            pairs.append((caller_name_from_path(path), path))

        sizes = {}
        for name, path in pairs:
            if not os.path.exists(path):
                sys.stderr.write("[run_summary_mqc] %s: %s absent, section omitted\n"
                                 % (name, path))
                continue
            if name in sizes:
                # Refuse to overwrite. A collision means the name-derivation rule did
                # not separate two callers, and reporting one count under a shared
                # label would understate coverage silently.
                sys.exit("ERROR: two caller tables resolve to the same name %r; "
                         "refusing to overwrite one caller's row count with another's"
                         % name)
            with _open(path) as fh:
                sizes[name] = max(sum(1 for _ in fh) - 1, 0)
        if sizes:
            p = os.path.join(a.outdir, "%s_noncodingdrivers_caller_rows_mqc.yaml" % S)
            write_section(
                p, "noncodingdrivers_caller_rows", "noncodingdrivers: raw caller output rows",
                "Rows in each caller's own output before harmonisation. Compare against "
                "per-caller coverage above: a caller with many raw rows but few "
                "p-values in the consensus lost records in the join.",
                "bargraph", {S: dict(sorted(sizes.items()))},   # caller order fixed, not arrival order
                extra={"ylab": "rows in caller output"})
            written.append(p)

    for w in written:
        sys.stderr.write("[run_summary_mqc] wrote %s\n" % os.path.basename(w))
    sys.stderr.write("[run_summary_mqc] %d section(s) from %d elements\n"
                     % (len(written), n_total))


if __name__ == "__main__":
    main()
