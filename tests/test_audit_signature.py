"""Public synthetic contract checks, without importing a licensed caller."""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import audit_signature as probe  # noqa: E402


def weights():
    return dict.fromkeys(probe.CHANNELS, 1.0 / 192)


def test_complete_repeated_opportunities():
    w = weights()
    assert len(w) == 192
    assert probe.validate_weights(json.dumps(w), ["AAA>C"], [["AAA>C"] * 2, ["GCG>T"]]) == w


@pytest.mark.parametrize("bad", [True, -1, 2, None, "0.1", float("nan"), float("inf"), [], {}])
def test_invalid_mass(bad):
    w = weights()
    w["AAA>C"] = bad
    with pytest.raises(ValueError):
        probe.validate_weights(json.dumps(w), [], [["AAA>T"]])


def test_zero_challenges():
    w = weights()
    w["AAA>C"] += w["AAA>T"]
    w["AAA>T"] = 0
    raw = json.dumps(w)
    assert probe.validate_weights(raw, ["AAA>C"], [["AAA>C", "AAA>T"]]) == w
    for observed, pools in ((["AAA>T"], [["AAA>C"]]), ([], [[]]), ([], []), ([], [["AAA>T"]])):
        with pytest.raises(ValueError):
            probe.validate_weights(raw, observed, pools)


def test_invalid_signature_shape():
    w = weights()
    raw = json.dumps(w)
    for invalid in (
        raw[:-1] + ', "AAA>C": 0}',
        json.dumps(dict.fromkeys(sorted(w)[:96], 1 / 96)),
        json.dumps({"group": w}),
        json.dumps({**w, "AAA>A": 0}),
        json.dumps(dict.fromkeys(w, 0)),
        json.dumps(dict.fromkeys(w, 0.01)),
    ):
        with pytest.raises(ValueError):
            probe.validate_weights(invalid, [], [["AAA>C"]])


def test_conflicts_and_drift(tmp_path):
    bad = tmp_path / "elements.tsv"
    bad.write_text("mutated")
    for mode, signature in (("real", None), ("ghost_file", None), ("ghost_pooled", bad), ("ghost_file", bad)):
        with pytest.raises(ValueError):
            probe.plan(tmp_path, mode, signature, tmp_path / "native")
    with pytest.raises(FileNotFoundError):
        probe.frozen(tmp_path / "absent", "positive.json")
    assert not (tmp_path / "native").exists()


@pytest.mark.parametrize(
    "args",
    [
        ["--execute"],
        ["--arm", "existing_file"],
        ["--audit_signature", "one", "--audit_signature", "two"],
        ["--classifier", "group"],
        ["--signature", "unknown"],
        ["--audit_signature", "--help"],
    ],
)
def test_stops_before_reading_fixture(args):
    with pytest.raises(SystemExit) as error:
        probe.main(["--fixture", "/no_fixture", "--arm", "ghost_file", *args])
    assert error.value.code == 2
