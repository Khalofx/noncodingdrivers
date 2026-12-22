import json

import jsonschema
import pytest

from test_strict_snvs import BUNDLE, ROOT, check, sha
from validate_qualification import seal, verify, evidence


def manifest(tmp_path):
    audit = tmp_path / "audit"

    def schema(name):
        return json.loads((ROOT / "assets" / f"schema_{name}.json").read_text())

    images = json.loads((BUNDLE / "lock.json").read_text())["images"]
    jsonschema.validate(json.loads((BUNDLE / "lock.json").read_text()), schema("strict_lock"))
    check(BUNDLE, audit, images=images, source_sha256={"module": "a" * 64}, active_driver=False)
    report = tmp_path / "report"
    seal(audit, report)
    file = report / "qualification.json"
    jsonschema.validate(json.loads(file.read_text()), schema("qualification"))
    run = sha(audit / "reference_lock.json")
    verify(audit, report, run)
    return audit, report, file, run


def test_cannot_promote(tmp_path):
    audit, report, file, run = manifest(tmp_path)
    with pytest.raises(ValueError, match="disabled"):
        verify(audit, report, run, publication=True)
    with pytest.raises(ValueError, match="wrong run"):
        verify(audit, report, "0" * 64)
    data = json.loads(file.read_text())
    data["publication_qualified"] = True
    file.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="contradictory"):
        verify(audit, report, run)
    file.unlink()
    with pytest.raises(FileNotFoundError):
        verify(audit, report, run)


def test_wrong_data(tmp_path):
    audit, report, file, run = manifest(tmp_path)
    (report / "native.tsv").write_text("id\n")
    with pytest.raises(ValueError, match="unexpected caller"):
        verify(audit, report, run)
    (audit / "mutations.tsv").write_text("altered")
    with pytest.raises(ValueError, match="stale audit"):
        verify(audit, report, run)


def test_incomplete_native(tmp_path):
    audit, report, file, run = manifest(tmp_path)
    path = audit / "reference_lock.json"
    info = json.loads(path.read_text())
    info["params"]["active_driver"] = True
    info["caller_sequence_verified"] = True
    path.write_text(json.dumps(info))
    with pytest.raises(ValueError, match="missing or unexpected"):
        evidence(audit, None)
    native = tmp_path / "native"
    native.write_text("id\tpp_element\tfdr_element\nA\t0.1\t0.2\n")
    with pytest.raises(ValueError, match="incomplete demo"):
        evidence(audit, native)
