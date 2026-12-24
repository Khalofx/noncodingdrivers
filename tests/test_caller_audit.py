"""Fabricated examples for the review-only hypothesis ledger."""
import csv
import json
import sys
from pathlib import Path

import jsonschema
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
import caller_audit as audit  # noqa: E402


@pytest.fixture
def plan():
    data = audit.read_json(ROOT / "tests/data/caller_audit/plan.json")
    jsonschema.validate(data, audit.read_json(ROOT / "assets/caller_audit.schema.json"))
    return data


def hit(p=1.0, q=1.0):
    return dict(id="X", attempt="one", returned=True, raw_p=p, native_p=p,
                native_q=q, wrapper_p=p, wrapper_q=q)


ZERO = dict(id="Y", attempt="one", skip="NO_TARGET", raw_p=None,
            native_p=1, native_q=1, wrapper_p=1, wrapper_q=1)


@pytest.mark.parametrize("p,q,label", [(1, 1, "NONSIGNIFICANT"), (0.04, 0.05, "NONSIGNIFICANT"),
                                       (0.01, 0.02, "BELOW_0.05")])
def test_available_and_placeholder(plan, p, q, label):
    (x, y), families = audit.reconcile(plan, [hit(p, q), ZERO])
    assert x["fragments"] == 2 and x["bases"] == 3 and x["roster"] == 2
    assert x["native_decision"] == label
    assert y["state"] == "UNTESTED" and y["native_decision"] == "NO_VALID_TEST"
    assert y["raw_p"] is None and y["native_p"] == 1
    nx, wx, ny, wy = families
    assert nx["n_adjusted"] == 2 and nx["q_usable"]
    assert not ny["p_numeric"] and wy["p_numeric"] and wy["placeholder"]
    assert not wy["q_usable"] and not ny["q_usable"]


def test_zero_floor_and_shards(plan):
    first = dict(hit(1e-300, 1e-300), raw_p=0, wrapper_q=2e-300)
    rows, (n, w, *_) = audit.reconcile(plan, [first, dict(ZERO, attempt="two")])
    assert n["n_adjusted"] == 1 and w["n_adjusted"] == 2
    assert rows[0]["raw_p"] == 0 and rows[0]["wrapper_q"] != rows[0]["native_q"]


@pytest.mark.parametrize("extra,status", [
    (dict(blocked="NO_SUPPORT"), "BLOCKED"), (dict(failed="FIT_ERROR"), "FAILED"),
    (dict(skip="UNCALLABLE"), "UNTESTED"), (dict(skip="EMPTY_WINDOW"), "UNTESTED"),
    (dict(returned=True, raw_p=None, native_p=1, attempt="one"), "UNAVAILABLE"),
    (dict(returned=True), "UNRESOLVED"), (dict(), "UNRESOLVED"),
])
def test_absent_statistics(plan, extra, status):
    rows, _ = audit.reconcile(plan, [dict(id="X", **extra)])
    assert rows[0]["state"] == status
    assert rows[1]["state"] == "UNRESOLVED"


def test_scoreability_and_small_families(plan):
    plan["caller"] = "FML"
    x = dict(id="X", attempt="global", score="PARTIAL", native_p=0.2, raw_p=0.2,
             returned=True, donors=2, raw=3, inside=3, scored=2)
    y = dict(id="Y", score="NONE", skip="MISSING_SCORE")
    rows, families = audit.reconcile(plan, [x, y])
    assert rows[0]["native_decision"] == "NO_ADJUSTED_DECISION"
    assert families[0]["eligible"] and not families[0]["adjusted"]
    assert rows[1]["reason"] == "MISSING_SCORE"
    two = [dict(x, id=name, native_q=0.2) for name in "XY"]
    assert all(f["adjusted"] for f in audit.reconcile(plan, two)[1])
    with pytest.raises(ValueError):
        audit.reconcile(plan, [dict(x, native_q=0.2)])
    with pytest.raises(ValueError):
        audit.reconcile(plan, [dict(x, score="NONE")])


@pytest.mark.parametrize("change", [
    dict(publication_qualified=True), dict(scope="patient"), dict(donors=["D", "D"]),
    dict(parents={"file": "bad"}), dict(fragments=[["X", "c", 1, 1]]),
    dict(fragments=[["X", "c", 1, 2], ["X", "d", 3, 4]]),
    dict(fragments=[["X", "c", 1, 3], ["X", "c", 2, 4]]),
])
def test_plan_fail_closed(plan, change):
    with pytest.raises(ValueError):
        audit.freeze(dict(plan, **change))


@pytest.mark.parametrize("records", [
    [hit(), hit()], [dict(hit(), id="Z")], [dict(hit(), raw_p=None, publication_qualified=True)],
    [hit(float("nan"))], [hit(-0.1)], [hit(2)], [dict(hit(), native_p=0.5)],
    [dict(hit(), wrapper_p=0.5)], [dict(hit(), attempt=None)], [dict(ZERO, raw_p=1)],
])
def test_bad_rows(plan, records):
    with pytest.raises(ValueError):
        audit.reconcile(plan, records)


def test_failed_parent_and_singletons():
    def call(i, name, outcome, parent=None):
        return [dict(attempt=i, id=name, role="TOP", parent=parent, state=s) for s in ("START", outcome)]

    records = call("1", "X", "ERROR") + call("1", "Y", "ERROR")
    records += call("2", "X", "ERROR", "1") + call("3", "Y", "OK", "1") + call("4", "X", "OK", "2")
    assert len(audit.attempts(records, {"X", "Y"})) == 5
    for broken in (records[:-1], records[1:], records[4:], records + records):
        with pytest.raises(ValueError):
            audit.attempts(broken, {"X", "Y"})


def test_exit_and_tampering(tmp_path, plan):
    path = tmp_path / "plan.json"
    path.write_text(json.dumps(plan))
    h = audit.digest(path)
    for rc in (None, 137, 0):
        if rc is not None:
            (tmp_path / "results.json").write_text(json.dumps(dict(plan_sha256=h, records=[hit()], exit=rc)))
        out = tmp_path / str(rc)
        with pytest.raises(ValueError, match="incomplete"):
            audit.finalize(tmp_path, h, out)
        assert not audit.read_json(out / "run.json")["complete"]
        rows = list(csv.DictReader((out / "hypotheses.tsv").open(), delimiter="\t"))
        assert len(rows) == 2 and rows[-1]["state"] == ("UNRESOLVED" if rc == 0 else "FAILED")
    path.write_text(json.dumps(dict(plan, arm="swapped")))
    with pytest.raises(ValueError, match="digest"):
        audit.finalize(tmp_path, h, tmp_path / "stale")
