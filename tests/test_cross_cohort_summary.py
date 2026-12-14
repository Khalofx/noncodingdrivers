"""bin/cross_cohort_summary.py (CROSSCOHORTSUMMARY, D69): where each significant element is significant.

The summary is descriptive, so the properties under test are that it reports the consensus tables
as they are: values are passed through unchanged, an absent value is NA and never 0, a pool is told
apart from a cohort only by the pool-members tables, and a pool hit is compared with the pool's own
members.
"""
import csv
import os
import subprocess
import sys

_PATH = os.path.join(os.path.dirname(__file__), "..", "bin", "cross_cohort_summary.py")
HDR = ["element_id", "p_activedriverwgs", "ebm_p", "acat_p", "combination_method", "consensus_q", "is_consensus",
       "caller_support", "element_class"]


def _consensus(tmp_path, cohort, rows, header=HDR):
    path = tmp_path / f"{cohort}.consensus.tsv"
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(h, "NA")) for h in header) + "\n")
    return str(path)


def _row(element, q, sig, p="1e-5", method="ebm", **extra):
    row = {"element_id": element, "p_activedriverwgs": p, "ebm_p": p, "acat_p": "0.5", "combination_method": method,
           "consensus_q": q, "is_consensus": "True" if sig else "False", "caller_support": "all_callers",
           "element_class": element.split("_")[0]}
    row.update(extra)
    return row


def _pool(tmp_path, pool, members):
    path = tmp_path / f"{pool}.pool_members.tsv"
    with open(path, "w") as fh:
        fh.write("pool\tcohort\tcancer_type\tselected_by\n")
        for member in members:
            fh.write(f"{pool}\t{member}\tNA\tcohort\n")
    return str(path)


def _run(tmp_path, consensus, pools=()):
    out = tmp_path / "out"
    out.mkdir(exist_ok=True)
    cmd = [sys.executable, _PATH, "--consensus", *consensus, "--outdir", str(out)]
    if pools:
        cmd += ["--pool-members", *pools]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    tables = {}
    for name in ("cross_cohort_elements.tsv", "cross_cohort_long.tsv"):
        if (out / name).exists():
            with open(out / name, newline="") as fh:
                tables[name] = list(csv.DictReader(fh, delimiter="\t"))
    mqc = (out / "noncodingdrivers_cross_cohort_mqc.yaml").read_text() if (out / "noncodingdrivers_cross_cohort_mqc.yaml").exists() else None
    return proc, tables.get("cross_cohort_elements.tsv"), tables.get("cross_cohort_long.tsv"), mqc


def test_two_cohorts_without_pool(tmp_path):
    a = _consensus(tmp_path, "A", [_row("enhancer_1", "1.50e-03", True), _row("promCore_2", "0.5", False), _row("ss_3", "0.02", True)])
    b = _consensus(tmp_path, "B", [_row("enhancer_1", "0.0400", True), _row("promCore_2", "0.9", False)])
    proc, elements, long, mqc = _run(tmp_path, [b, a])
    assert proc.returncode == 0, proc.stderr
    assert [e["element_id"] for e in elements] == ["enhancer_1", "ss_3"]          # by smallest q; promCore_2 is significant nowhere
    first = elements[0]
    assert first["cohorts_significant"] == "A,B" and first["n_cohorts_significant"] == "2" and first["n_cohorts_tested"] == "2"
    assert first["pooling_status"] == "not_pooled" and first["n_pools"] == "0" and first["pools_significant"] == "NA"
    assert first["min_consensus_q"] == "1.50e-03" and first["min_consensus_q_in"] == "A"     # written as read
    assert first["element_class"] == "enhancer"
    second = elements[1]
    assert second["cohorts_significant"] == "A" and second["n_cohorts_tested"] == "1"
    # long table: 2 elements x 2 cohorts; ss_3 has no row in B
    assert len(long) == 4
    absent = [r for r in long if r["element_id"] == "ss_3" and r["cohort"] == "B"][0]
    assert absent["tested"] == "False" and absent["consensus_q"] == "NA" and absent["is_consensus"] == "NA" and absent["combination_p"] == "NA"
    assert all(r["cohort_type"] == "cohort" and r["pool_members"] == "NA" and r["n_members_significant"] == "NA" for r in long)
    assert '"A":' in mqc and "significant: 2" in mqc and "significant_only_here: 1" in mqc and "pool_only" not in mqc.split("data:")[1]


def test_pool_statuses_and_member_counts(tmp_path):
    a = _consensus(tmp_path, "A", [_row("e_both", "0.01", True), _row("e_cohort", "0.02", True), _row("e_pool", "0.3", False)])
    b = _consensus(tmp_path, "B", [_row("e_both", "0.2", False), _row("e_cohort", "0.6", False), _row("e_pool", "0.4", False)])
    c = _consensus(tmp_path, "C", [_row("e_both", "0.03", True)])                                  # not a member of the pool
    ab = _consensus(tmp_path, "AB", [_row("e_both", "0.001", True), _row("e_cohort", "0.15", False), _row("e_pool", "0.05", True)])
    proc, elements, long, mqc = _run(tmp_path, [a, b, c, ab], [_pool(tmp_path, "AB", ["B", "A"])])
    assert proc.returncode == 0, proc.stderr
    status = {e["element_id"]: e for e in elements}
    assert status["e_both"]["pooling_status"] == "cohort_and_pool" and status["e_both"]["cohorts_significant"] == "A,C"
    assert status["e_both"]["min_consensus_q_in"] == "AB" and status["e_both"]["pools_significant"] == "AB"
    assert status["e_cohort"]["pooling_status"] == "cohort_only" and status["e_cohort"]["n_pools_tested"] == "1"
    assert status["e_pool"]["pooling_status"] == "pool_only" and status["e_pool"]["n_cohorts_significant"] == "0"
    assert all(e["n_cohorts"] == "3" and e["n_pools"] == "1" for e in elements)
    pool_rows = {r["element_id"]: r for r in long if r["cohort"] == "AB"}
    assert all(r["cohort_type"] == "pool" and r["pool_members"] == "A,B" for r in pool_rows.values())
    assert pool_rows["e_both"]["n_members_significant"] == "1" and pool_rows["e_both"]["n_members_tested"] == "2"   # C is not a member
    assert pool_rows["e_pool"]["n_members_significant"] == "0"
    # cohorts first, then pools, each by name
    assert [r["cohort"] for r in long[:4]] == ["A", "B", "C", "AB"]
    data = mqc.split("data:")[1]
    assert 'type: "pool"' in data and 'members: "A,B"' in data and "pool_only: 1" in data


def test_combination_p_follows_the_method(tmp_path):
    a = _consensus(tmp_path, "A", [_row("e_1", "0.01", True, method="acat")])
    b = _consensus(tmp_path, "B", [_row("e_1", "0.01", True, p="3e-7")])
    proc, _elements, long, _mqc = _run(tmp_path, [a, b])
    assert proc.returncode == 0, proc.stderr
    by = {r["cohort"]: r for r in long}
    assert by["A"]["combination_p"] == "0.5" and by["A"]["combination_method"] == "acat"
    assert by["B"]["combination_p"] == "3e-7" and by["B"]["combination_method"] == "ebm"


def test_untested_row_and_missing_optional_columns(tmp_path):
    header = [h for h in HDR if h not in ("caller_support", "element_class")]
    a = _consensus(tmp_path, "A", [_row("e_1", "0.01", True)], header)
    b = _consensus(tmp_path, "B", [_row("e_1", "NA", False, ebm_p="NA")], header)
    proc, elements, long, _mqc = _run(tmp_path, [a, b])
    assert proc.returncode == 0, proc.stderr
    assert elements[0]["element_class"] == "NA" and elements[0]["n_cohorts_tested"] == "1"
    row_b = [r for r in long if r["cohort"] == "B"][0]
    assert row_b["tested"] == "False" and row_b["consensus_q"] == "NA" and row_b["caller_support"] == "NA" and row_b["is_consensus"] == "False"


def test_no_significant_element_gives_header_only_tables(tmp_path):
    a = _consensus(tmp_path, "A", [_row("e_1", "0.6", False)])
    b = _consensus(tmp_path, "B", [_row("e_1", "0.7", False)])
    proc, elements, long, mqc = _run(tmp_path, [a, b])
    assert proc.returncode == 0, proc.stderr
    assert elements == [] and long == [] and "significant: 0" in mqc and "elements_tested: 1" in mqc


def test_errors(tmp_path):
    a = _consensus(tmp_path, "A", [_row("e_1", "0.01", True)])
    b = _consensus(tmp_path, "B", [_row("e_1", "0.01", True)])
    proc, *_ = _run(tmp_path, [a])
    assert proc.returncode != 0 and "at least two cohorts" in proc.stderr
    proc, *_ = _run(tmp_path, [a, a])
    assert proc.returncode != 0 and "more than one consensus table for A" in proc.stderr
    proc, *_ = _run(tmp_path, [a, b], [_pool(tmp_path, "AB", ["A", "B"])])
    assert proc.returncode != 0 and "no consensus table for the pool(s) AB" in proc.stderr
    ab = _consensus(tmp_path, "AB", [_row("e_1", "0.01", True)])
    proc, *_ = _run(tmp_path, [a, ab], [_pool(tmp_path, "AB", ["A", "B"])])
    assert proc.returncode != 0 and "names the cohort(s) B" in proc.stderr
    bad = _consensus(tmp_path, "C", [{"element_id": "e_1"}], ["element_id", "consensus_q"])
    proc, *_ = _run(tmp_path, [a, bad])
    assert proc.returncode != 0 and "lacks the column(s) combination_method, is_consensus" in proc.stderr
    empty = _consensus(tmp_path, "D", [])
    proc, *_ = _run(tmp_path, [a, empty])
    assert proc.returncode != 0 and "has no rows" in proc.stderr
    wrong = tmp_path / "x.tsv"
    wrong.write_text("element_id\n")
    proc, *_ = _run(tmp_path, [a, str(wrong)])
    assert proc.returncode != 0 and "is not named <cohort>.consensus.tsv" in proc.stderr
