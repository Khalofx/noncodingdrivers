import importlib.util
from pathlib import Path

import pytest

SPEC = importlib.util.spec_from_file_location(
    "recipe", Path(__file__).parents[1] / "assets/recipes/build_strict_catalogue.py"
)
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


def test_both_strands_and_utr(tmp_path):
    path = tmp_path / "genes.gtf"
    lines = [
        f'chr1\t.\t{kind}\t{a}\t{b}\t.\t{s}\t.\tgene_id "G";\n'
        for a, b, kind, s in [
            (1, 100, "gene", "+"),
            (1, 12, "UTR", "+"),
            (13, 15, "start_codon", "+"),
            (13, 30, "CDS", "+"),
            (31, 33, "stop_codon", "+"),
            (55, 57, "stop_codon", "-"),
            (58, 82, "CDS", "-"),
            (80, 82, "start_codon", "-"),
        ]
    ]
    empty = tmp_path / "e"
    empty.touch()
    for order in [lines, lines[::-1]]:
        path.write_text("".join(order))
        _, mask, counts = MOD.annotations(path, empty, empty, empty)
        assert mask["chr1"] == [(12, 33), (54, 82)] and len(counts) == 6
        assert list(MOD.subtract(0, 100, mask["chr1"])) == [(0, 12), (33, 54), (82, 100)]
        assert not list(MOD.subtract(12, 33, mask["chr1"]))
    with pytest.raises(ValueError):
        MOD.merge([(10, 9)])


def test_parentage():
    p = {"M": [("chr1", 1, 18, "+", "miRBase", "MI1"), ("chr1", 42, 70, "-", "miRBase", "MI2")]}

    def name(a):
        return MOD.resolve("rna__n__M", "mirnaMature", "chr1", a, a + 1, p)[0]

    assert name(3) == name(8) and name(3) != name(50) and name(20) == ""
    p["M"].append(("chr1", 1, 18, "+", "miRBase", "MI3"))
    assert name(8) == ""
    p["M"].reverse()
    assert name(50).endswith("MI2__chr1_42_70_m")
