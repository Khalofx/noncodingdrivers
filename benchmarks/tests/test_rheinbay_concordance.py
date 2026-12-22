import importlib.util
import zipfile

import pytest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("rheinbay_concordance", ROOT / "rheinbay_concordance.py")
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


class FakeLifter:
    def convert_coordinate(self, chrom, pos):
        return [(chrom, pos + 1000, "+", 1)]


def test_bed12_blocks_and_lift_preserve_half_open_intervals():
    fields = ["chr1", "100", "250", "element", "0", "+", "100", "250", "0", "2", "10,20,", "0,100,"]
    blocks = MOD.bed12_blocks(fields)
    assert blocks == [("chr1", 100, 110), ("chr1", 200, 220)]
    lifted, status = MOD.lift_blocks(blocks, FakeLifter())
    assert status == "lifted"
    assert lifted == [("chr1", 1100, 1110), ("chr1", 1200, 1220)]


def test_overlap_uses_bed_half_open_boundaries():
    assert MOD.overlaps(("chr1", 10, 20), ("chr1", 19, 21))
    assert not MOD.overlaps(("chr1", 10, 20), ("chr1", 20, 21))
    assert not MOD.overlaps(("chr1", 10, 20), ("chr2", 10, 20))


def test_published_status_separates_filtering_from_significance():
    assert (
        MOD.published_status({"Post-filter q-value": "0.01", "Final filter judgement": "1"})
        == "retained_significant"
    )
    assert (
        MOD.published_status({"Post-filter q-value": "0.5", "Final filter judgement": "1"})
        == "retained_not_significant"
    )
    assert MOD.published_status({"Post-filter q-value": "0.01", "Final filter judgement": "0"}) == "filtered"


def test_read_table5_without_openpyxl(tmp_path):
    shared = """<?xml version='1.0' encoding='UTF-8'?>
    <sst xmlns='http://schemas.openxmlformats.org/spreadsheetml/2006/main'>
      <si><t>ID</t></si><si><t>tissue</t></si><si><t>gene</t></si>
      <si><t>elt1</t></si><si><t>Liver-HCC</t></si><si><t>TERT</t></si>
      <si><t>Other</t></si>
    </sst>"""
    sheet = """<?xml version='1.0' encoding='UTF-8'?>
    <worksheet xmlns='http://schemas.openxmlformats.org/spreadsheetml/2006/main'><sheetData>
      <row r='1'><c r='A1' t='s'><v>0</v></c><c r='C1' t='s'><v>1</v></c><c r='D1' t='s'><v>2</v></c></row>
      <row r='2'><c r='A2' t='s'><v>3</v></c><c r='C2' t='s'><v>4</v></c><c r='D2' t='s'><v>5</v></c></row>
      <row r='3'><c r='A3' t='s'><v>3</v></c><c r='C3' t='s'><v>6</v></c><c r='D3' t='s'><v>5</v></c></row>
    </sheetData></worksheet>"""
    book = tmp_path / "table.xlsx"
    with zipfile.ZipFile(book, "w") as archive:
        archive.writestr("xl/sharedStrings.xml", shared)
        archive.writestr("xl/worksheets/sheet5.xml", sheet)
    assert MOD.read_table5(book, "Liver-HCC") == [{"ID": "elt1", "tissue": "Liver-HCC", "gene": "TERT"}]


def test_fragments_and_scoring(tmp_path):
    path = tmp_path / "f.bed"
    path.write_text("chr1\t10\t20\tA\nchr1\t30\t40\tA\nchr1\t16\t20\tA\nchr1\t20\t30\tB\n")
    target = dict(
        stable_id="",
        reviewed_ids="A",
        element_class="enhancer",
        tier="clean",
        coordinate_status="lifted",
        blocks=[("chr1", 10, 20), ("chr1", 30, 40)],
    )
    parts = MOD.near_targets(path, [target])
    assert list(parts) == ["A"] and parts["A"] == target["blocks"]
    edges = MOD.geometry({"t": target}, MOD.read_elements(path), {"A": "enhancer", "B": "enhancer"})
    assert len(edges["t"]["edges"]) == 1 and edges["t"]["edges"][0]["intersection_bp"] == 20
    rows = [dict(element_id="A", ebm_q="0.2"), dict(element_id="B", ebm_q="0.01")]
    candidates = [
        dict(element_id="A", chrom="chr1", pos=p, ref="A", alt="C", sample="D") for p in [11, 11, 25]
    ]
    r = MOD.score(edges, rows, candidates=candidates)[0]
    assert not r["recovered"] and r["overlap_events"] == 1
    assert MOD.score(edges, [])[0]["recovered"] is None
    with pytest.raises(ValueError):
        MOD.score(edges, rows + rows)


def test_reciprocal_and_identity():
    t = dict(stable_id="ENSG01", element_class="promCore", anchors=[("chr1", 5)])

    def why(a, b, key="prom__ENSG01.7"):
        return MOD.edge(t, [("chr1", 0, 10)], key, [("chr1", a, b)], "promCore")["reason"]

    assert why(5, 15) == "eligible"
    assert why(9, 12) == "coverage"
    assert why(0, 30) == "coverage"
    assert why(0, 5) == "promoter_anchor"
    assert why(0, 10, "other__ENSG02.8") == "unverified_parent"


def test_assignment_is_deterministic():
    def e(name, n):
        return dict(element_id=name, jaccard=n, reason="eligible")

    edges = {"A": [e("one", 1), e("two", 0.9)], "B": [e("one", 1)]}
    assert MOD.assign(edges) == MOD.assign(dict(reversed(list(edges.items())))) == {"A": "two", "B": "one"}


def test_chain_gaps_reverse_and_duplicates(tmp_path):
    p = tmp_path / "chain"
    header = "chain 1 chr1 50 + 0 10 chr2 50 - 10 22 3\n5 0 2\n5\n"
    p.write_text(header)
    chain = MOD.Chain(p)
    assert MOD.lift_blocks([("chr1", 0, 10)], chain) == ([("chr2", 28, 33), ("chr2", 35, 40)], "lifted")
    assert MOD.lift_snv(chain, "chr1", 1, "C", "T", lambda *_: "C", lambda *_: "G") == ("chr2", 40, "G", "A")
    with pytest.raises(ValueError, match="REF"):
        MOD.lift_snv(chain, "chr1", 1, "C", "T", lambda *_: "C", lambda *_: "C")
    p.write_text(header + header)
    assert MOD.lift_blocks([("chr1", 0, 10)], MOD.Chain(p))[0] == []
    p.write_text(header.replace("0 10 chr2", "0 12 chr2").replace("5 0 2", "5 2 2"))
    assert MOD.lift_blocks([("chr1", 0, 12)], MOD.Chain(p))[0] == []
    assert MOD.translate([dict(published_id="x")], {}, chain)["x"]["coordinate_status"] == "missing_source"
