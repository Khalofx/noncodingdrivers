#!/usr/bin/env python3
"""CROSSCOHORTSUMMARY: where is each significant element significant? (in-house, D69)

A run with two or more cohorts (pooled cohorts of --pooled_cohorts included) gets one summary
across them, read from the consensus tables only. Descriptive: no p-value, q-value or call of any
cohort is changed, and nothing is tested again.

Inputs
  --consensus      <cohort>.consensus.tsv of every cohort and pool (COMBINEPVALUES); the cohort
                   name is the file name without .consensus.tsv
  --pool-members   <pool>.pool_members.tsv files (columns pool, cohort, cancer_type, selected_by);
                   a name listed there as pool is a pool, every other name is a cohort

Outputs (in --outdir)
  cross_cohort_elements.tsv   one row per element that is significant (is_consensus) in at least
                              one cohort or pool: the cohorts and pools in which it is tested and
                              significant, its smallest consensus_q and where, and pooling_status:
                                not_pooled        the run has no pool
                                cohort_only       significant in a cohort, in no pool
                                pool_only         significant in a pool, in no cohort
                                cohort_and_pool   both
  cross_cohort_long.tsv       those elements x every cohort and pool: tested, the p-value of the
                              deciding combination, consensus_q, is_consensus, caller_support; for
                              a pool also the number of its member cohorts in which the element
                              is tested and significant
  noncodingdrivers_cross_cohort_mqc.yaml   MultiQC table, one row per cohort and pool (counts only)

"Tested" = the element has a row with a p-value of the deciding combination in that table.
An absent value is NA, never 0. Values are written as they were read (no re-formatting).
"""
import argparse
import csv
import os
import sys

TAB = "\t"
NA = "NA"
SUFFIX = ".consensus.tsv"
REQUIRED = ("element_id", "combination_method", "consensus_q", "is_consensus")
ELEMENT_COLUMNS = ["element_id", "element_class", "n_cohorts", "n_cohorts_tested", "n_cohorts_significant",
                   "cohorts_significant", "n_pools", "n_pools_tested", "n_pools_significant", "pools_significant",
                   "pooling_status", "min_consensus_q", "min_consensus_q_in"]
LONG_COLUMNS = ["element_id", "cohort", "cohort_type", "pool_members", "tested", "combination_method",
                "combination_p", "consensus_q", "is_consensus", "caller_support", "n_members_tested",
                "n_members_significant"]


def missing(value):
    return value is None or value == "" or value in ("NA", "nan", "NaN")


def fnum(value):
    """float or None: an absent or unparseable value is None, never 0."""
    if missing(value):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def truthy(value):
    return str(value).strip().lower() == "true"


def cohort_name(path):
    name = os.path.basename(path)
    if not name.endswith(SUFFIX):
        sys.exit(f"CROSSCOHORTSUMMARY: {name} is not named <cohort>{SUFFIX}")
    return name[: -len(SUFFIX)]


def read_consensus(path):
    """element_id -> row of one consensus table (insertion order = table order)."""
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter=TAB)
        absent = [c for c in REQUIRED if c not in (reader.fieldnames or [])]
        if absent:
            sys.exit(f"CROSSCOHORTSUMMARY: {os.path.basename(path)} lacks the column(s) {', '.join(absent)}")
        rows = {}
        for row in reader:
            if row["element_id"] in rows:
                sys.exit(f"CROSSCOHORTSUMMARY: {os.path.basename(path)} holds element {row['element_id']} twice")
            rows[row["element_id"]] = row
    if not rows:
        sys.exit(f"CROSSCOHORTSUMMARY: {os.path.basename(path)} has no rows")
    return rows


def read_pools(paths):
    """pool -> sorted member cohorts."""
    pools = {}
    for path in paths:
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh, delimiter=TAB)
            absent = [c for c in ("pool", "cohort") if c not in (reader.fieldnames or [])]
            if absent:
                sys.exit(f"CROSSCOHORTSUMMARY: {os.path.basename(path)} lacks the column(s) {', '.join(absent)}")
            for row in reader:
                pools.setdefault(row["pool"], set()).add(row["cohort"])
    return {pool: sorted(members) for pool, members in pools.items()}


def combination_p(row):
    return row.get(f"{row['combination_method']}_p") if not missing(row.get("combination_method")) else None


def tested(row):
    return row is not None and fnum(combination_p(row)) is not None


def significant(row):
    return row is not None and truthy(row.get("is_consensus"))


def summarise(tables, pools):
    """tables: name -> {element_id -> row}; pools: pool -> members. Returns (element rows, long rows, per-cohort counts)."""
    absent = sorted(p for p in pools if p not in tables)
    if absent:
        sys.exit(f"CROSSCOHORTSUMMARY: no consensus table for the pool(s) {', '.join(absent)}")
    for pool, members in pools.items():
        lost = [m for m in members if m not in tables]
        if lost:
            sys.exit(f"CROSSCOHORTSUMMARY: pool {pool} names the cohort(s) {', '.join(lost)}, which have no consensus table")
    cohorts = sorted(name for name in tables if name not in pools)
    pool_names = sorted(pools)
    order = cohorts + pool_names

    sig = {name: {e for e, row in rows.items() if significant(row)} for name, rows in tables.items()}
    elements = set().union(*sig.values()) if sig else set()

    element_rows = []
    for element in elements:
        best = None
        for name in order:
            row = tables[name].get(element)
            q = fnum(row.get("consensus_q")) if row is not None else None
            if q is not None and (best is None or q < best[0]):
                best = (q, row["consensus_q"], name)
        classes = [tables[name][element].get("element_class") for name in order if element in tables[name]]
        classes = [c for c in classes if not missing(c)]
        c_sig = [name for name in cohorts if element in sig[name]]
        p_sig = [name for name in pool_names if element in sig[name]]
        if not pool_names:
            status = "not_pooled"
        elif c_sig and p_sig:
            status = "cohort_and_pool"
        elif p_sig:
            status = "pool_only"
        else:
            status = "cohort_only"
        element_rows.append({
            "element_id": element,
            "element_class": classes[0] if classes else NA,
            "n_cohorts": len(cohorts),
            "n_cohorts_tested": sum(tested(tables[name].get(element)) for name in cohorts),
            "n_cohorts_significant": len(c_sig),
            "cohorts_significant": ",".join(c_sig) if c_sig else NA,
            "n_pools": len(pool_names),
            "n_pools_tested": sum(tested(tables[name].get(element)) for name in pool_names),
            "n_pools_significant": len(p_sig),
            "pools_significant": ",".join(p_sig) if p_sig else NA,
            "pooling_status": status,
            "min_consensus_q": best[1] if best else NA,
            "min_consensus_q_in": best[2] if best else NA,
            "_sort": (best[0] if best else float("inf"), element),
        })
    element_rows.sort(key=lambda r: r["_sort"])

    long_rows = []
    for erow in element_rows:
        element = erow["element_id"]
        for name in order:
            row = tables[name].get(element)
            is_pool = name in pools
            p = combination_p(row) if row is not None else None
            long_rows.append({
                "element_id": element,
                "cohort": name,
                "cohort_type": "pool" if is_pool else "cohort",
                "pool_members": ",".join(pools[name]) if is_pool else NA,
                "tested": "True" if tested(row) else "False",
                "combination_method": row["combination_method"] if row is not None and not missing(row.get("combination_method")) else NA,
                "combination_p": p if not missing(p) else NA,
                "consensus_q": row["consensus_q"] if row is not None and not missing(row.get("consensus_q")) else NA,
                "is_consensus": row["is_consensus"] if row is not None and not missing(row.get("is_consensus")) else NA,
                "caller_support": row["caller_support"] if row is not None and not missing(row.get("caller_support")) else NA,
                "n_members_tested": sum(tested(tables[m].get(element)) for m in pools[name]) if is_pool else NA,
                "n_members_significant": sum(element in sig[m] for m in pools[name]) if is_pool else NA,
            })

    counts = {}
    for name in order:
        others = set().union(*[sig[o] for o in order if o != name]) if len(order) > 1 else set()
        entry = {
            "type": "pool" if name in pools else "cohort",
            "members": ",".join(pools[name]) if name in pools else NA,
            "elements_tested": sum(tested(row) for row in tables[name].values()),
            "significant": len(sig[name]),
            "significant_elsewhere": len(sig[name] & others),
            "significant_only_here": len(sig[name] - others),
        }
        if name in pools:
            in_members = set().union(*[sig[m] for m in pools[name]])
            entry["pool_only"] = len(sig[name] - in_members)
        counts[name] = entry
    return element_rows, long_rows, counts


def write_table(path, columns, rows):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter=TAB, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def esc(text):
    return str(text).replace('"', "'")


def write_mqc(path, counts):
    headers = [
        ("type", "Type", "cohort, or pool (a pooled cohort of --pooled_cohorts)"),
        ("members", "Members", "Member cohorts of a pool"),
        ("elements_tested", "Elements tested", "Elements with a combined p-value"),
        ("significant", "Significant", "Elements with is_consensus true"),
        ("significant_elsewhere", "Also significant elsewhere", "Significant here and in at least one other cohort or pool of the run"),
        ("significant_only_here", "Significant only here", "Significant here and in no other cohort or pool of the run"),
        ("pool_only", "Pool only", "Pools: significant in the pool and in none of its member cohorts"),
    ]
    out = ['id: "noncodingdrivers_cross_cohort"',
           'section_name: "Cross-cohort summary"',
           'description: "Significant elements of each cohort and pooled cohort of the run and how many are significant in '
           "another one. Counts only, read from the consensus tables; no value of any cohort is changed. The elements are "
           'listed in cross_cohort/cross_cohort_elements.tsv."',
           'plot_type: "table"',
           "pconfig:",
           '    id: "noncodingdrivers_cross_cohort_plot"',
           '    title: "Cross-cohort summary"',
           "headers:"]
    for key, title, description in headers:
        out += [f"    {key}:", f'        title: "{esc(title)}"', f'        description: "{esc(description)}"']
        if key not in ("type", "members"):
            out += ['        format: "{:,.0f}"']
    out.append("data:")
    for name, entry in counts.items():
        out.append(f'    "{esc(name)}":')
        for key, value in entry.items():
            if key == "members" and value == NA:
                continue
            out.append(f"        {key}: " + (f'"{esc(value)}"' if isinstance(value, str) else str(value)))
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--consensus", nargs="+", required=True, help="<cohort>.consensus.tsv of every cohort and pool")
    ap.add_argument("--pool-members", nargs="*", default=[], help="<pool>.pool_members.tsv files")
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()

    names = [cohort_name(path) for path in args.consensus]
    twice = sorted({n for n in names if names.count(n) > 1})
    if twice:
        sys.exit(f"CROSSCOHORTSUMMARY: more than one consensus table for {', '.join(twice)}")
    if len(names) < 2:
        sys.exit("CROSSCOHORTSUMMARY: a cross-cohort summary needs the consensus tables of at least two cohorts")
    tables = {name: read_consensus(path) for name, path in zip(names, args.consensus)}
    pools = read_pools(args.pool_members)

    element_rows, long_rows, counts = summarise(tables, pools)
    write_table(os.path.join(args.outdir, "cross_cohort_elements.tsv"), ELEMENT_COLUMNS, element_rows)
    write_table(os.path.join(args.outdir, "cross_cohort_long.tsv"), LONG_COLUMNS, long_rows)
    write_mqc(os.path.join(args.outdir, "noncodingdrivers_cross_cohort_mqc.yaml"), counts)


if __name__ == "__main__":
    main()
