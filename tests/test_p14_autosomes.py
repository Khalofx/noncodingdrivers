"""Offline tests for an opt-in autosomal reference projection."""

import hashlib
import importlib.util
from io import BytesIO
from pathlib import Path

import pytest


spec = importlib.util.spec_from_file_location(
    "p14", Path(__file__).resolve().parents[1] / "assets/recipes/build_p14_autosomes.py"
)
p14 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p14)


def test_uppercase_and_wrapping():
    out = BytesIO()
    info = p14.emit(out, "chr1", "a" * 60 + "cn")
    assert out.getvalue() == b">chr1\n" + b"A" * 60 + b"\nCN\n"
    assert info["length"] == 62
    assert info["sha256"] == hashlib.sha256(b"A" * 60 + b"CN").hexdigest()
    assert p14.CONTIGS == tuple("chr" + str(i) for i in range(1, 23))


@pytest.mark.parametrize(
    "name,bases",
    [("chrX", "A"), ("chr1", ""), ("chr1", "AGRY"), ("1", "T"), ("chr1_alt", "AC")],
)
def test_reject_unexpected(name, bases):
    with pytest.raises(ValueError):
        p14.emit(BytesIO(), name, bases)


def test_no_overwrite_or_unauthorized_input(tmp_path):
    altered = tmp_path / "source"
    altered.write_bytes(b"corruption")
    with pytest.raises(FileExistsError):
        p14.build(altered, tmp_path)
    with pytest.raises(ValueError, match="identity"):
        p14.build(altered, tmp_path / "new")
    assert not (tmp_path / "new").exists()
