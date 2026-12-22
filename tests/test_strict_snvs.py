"""Independent input and callable-territory fixtures. No historical cohort is a truth label."""

import csv
import gzip
import itertools
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from callable_regions import contexts, sha  # noqa: E402
from resolve_donors import variants  # noqa: E402
from validate_canonical_snvs import run, validate  # noqa: E402

SHEET = ROOT / "assets/references/GRCh38.yml"
BUNDLE = ROOT / "tests/data/strict"
CFG = dict(cohort="demo", rule="intogen", minimum=10000, factor=1.5)


def check(bundle, out, entry="mutations", name="events.tsv", caller=None, **changes):
    config = dict(CFG, **changes)
    meta = dict(cohort="demo", assembly="GRCh38", entry=entry)
    run(bundle, out, [(bundle / name, meta)], SHEET, config, caller)


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def relock(bundle, *names):
    lock = json.loads((bundle / "lock.json").read_text())
    for name in names:
        lock["assets"][name]["sha256"] = sha(bundle / name)
    (bundle / "lock.json").write_text(json.dumps(lock))


def test_demo_and_zero(tmp_path):
    out = tmp_path / "out"
    check(BUNDLE, out)
    qc = read(out / "sample_mutation_qc.tsv")
    assert len(qc) == 8
    assert qc[-1]["eligible"] == qc[-1]["validated"] == "0"
    assert {r["sample"] for r in read(out / "mutations.tsv")} == {f"S__D{i}" for i in range(1, 8)}
    lock = json.loads((out / "reference_lock.json").read_text())
    assert (lock["common_bp"], lock["excluded_by_mask"], lock["eligible"]) == (58400, 7, 42)
    assert lock["native_expectation_mask_aware"] is False
    assert lock["untestable"] == 1
    assert any(r["pos"] == "32001" for r in read(out / "mutations.tsv"))  # coding passenger


@pytest.fixture
def tiny(tmp_path):
    b = tmp_path / "bundle"
    shutil.copytree(BUNDLE, b)
    (b / "genome.fa").write_text(">chr5\n" + "ACGT" * 25 + "\n")
    (b / "genome.fa.fai").write_text("chr5\t100\t6\t100\t101\n")
    (b / "elements.bed").write_text("chr5\t0\t22\tA\nchr5\t18\t25\tA\nchr5\t17\t29\tB\nchr5\t45\t66\tC\n")
    (b / "cds.bed").write_text("chr5\t90\t95\n")
    (b / "lowmap.bed").write_text("chr5\t15\t16\n")
    rows = (b / "manifest.tsv").read_text().splitlines()[:4]
    (b / "manifest.tsv").write_text("\n".join(rows) + "\n")
    for i, (a, end) in enumerate([(5, 40), (10, 35), (15, 30)], 1):
        (b / f"d{i}.bed").write_text(f"chr5\t{a}\t{end}\n")
    (b / "events.tsv").write_text(
        "sample\tchrom\tpos\tref\talt\tvtype\n"
        "T1\tchr5\t16\tT\tA\tSNP\nT1\tchr5\t16\tT\tA\tSNP\nT1\tchr5\t22\tC\tT\tSNP\n"
        "T1\tchr5\t15\tG\tT\tSNP\nT2\tchr5\t30\tC\tG\tSNP\nT2\tchr5\t31\tG\tA\tSNP\n"
        "T2\tchr5\t16\tTA\tCG\tDNP\nT2\tchr5\t16\tT\t-\tDEL\n"
    )
    lock = json.loads((b / "lock.json").read_text())
    lock.update(lengths={"chr5": 100}, catalogue_sha256=sha(b / "elements.bed"))
    (b / "lock.json").write_text(json.dumps(lock))
    relock(b, *lock["assets"])
    return b


def test_hand_counted_territory(tiny, tmp_path):
    out = tmp_path / "out"
    check(tiny, out)
    rows = read(out / "element_opportunities.tsv")
    assert [(r["callable_bp"], r["alternate_opportunities_per_donor"], r["n_mutations"]) for r in rows] == [
        ("10", "30", "2"),
        ("12", "36", "1"),
        ("0", "0", "0"),
    ]
    assert rows[0]["frac_in_low_mappability"] == "0.5"
    assert rows[2]["status"] == "no_callable_opportunity" and rows[2]["frac_in_low_mappability"] == "NA"
    qc = read(out / "sample_mutation_qc.tsv")
    assert [(q["outside"], q["duplicate"], q["not_snv"]) for q in qc] == [
        ("1", "1", "0"),
        ("1", "0", "2"),
        ("0", "0", "0"),
    ]
    assert [x["pos"] for x in read(out / "mutations.tsv")] == ["16", "22", "30"]
    assert gzip.open(out / "cohort_territory.bed.gz", "rt").read() == "chr5\t15\t30\n"
    opp = read(out / "sbs_opportunities.tsv")
    for name, n in zip(["S__D1", "S__D2", "S__D3", "intersection"], [35, 25, 15, 15]):
        assert sum(int(r["opportunities"]) for r in opp if r["sample"] == name) == 3 * n
    assert {
        r["channel"]: int(r["opportunities"])
        for r in opp
        if r["sample"] == "intersection" and int(r["opportunities"])
    } == {"A[C>A]G": 7, "A[C>G]G": 7, "A[C>T]G": 7, "G[T>A]A": 8, "G[T>C]A": 8, "G[T>G]A": 8}
    # A mathematical fixture only. Validate fixed-rate units and exact tail by enumeration.
    rates = [0.001, 0.002, 0]
    lam = [int(rows[0]["alternate_opportunities_per_donor"]) * r for r in rates]
    assert lam == [0.03, 0.06, 0.0]
    ps = [-math.expm1(-x) for x in lam]
    tail = sum(
        math.prod(p if y else 1 - p for y, p in zip(state, ps))
        for state in itertools.product([0, 1], repeat=3)
        if sum(state) >= 2
    )
    assert tail == pytest.approx((1 - math.exp(-0.03)) * (1 - math.exp(-0.06)))
    assert sum(contexts({"chr5": [(15, 35)]}, {"chr5": b"ACGT" * 25}).values()) * 0.001 == 2 * lam[0]


def test_masked_null(tiny, tmp_path):
    out = tmp_path / "out"
    check(tiny, out)
    cmd = [
        sys.executable,
        str(ROOT / "bin/simulate_null.py"),
        "--mutations",
        str(out / "mutations.tsv"),
        "--fasta",
        str(tiny / "genome.fa"),
        "--fai",
        str(tiny / "genome.fa.fai"),
        "--summary",
        str(tmp_path / "summary"),
        "--output",
        str(tmp_path / "null"),
        "--callable-bed",
        str(out / "cohort_territory.bed.gz"),
        "--seed",
        "92",
    ]
    subprocess.run(cmd, check=True)
    events = read(tmp_path / "null")
    assert events and all(15 < int(x["pos"]) <= 30 for x in events)
    cmd[3] = str(out / "validated.tsv")
    assert "outside callable" in subprocess.run(cmd, capture_output=True, text=True).stderr


def test_gt_and_certification(tmp_path):
    path = tmp_path / "x.vcf"
    hdr = "#CHROM POS ID REF ALT QUAL FILTER INFO".replace(" ", "\t")
    cases = ["0/0", "0/2", "1|2", "./.", "0/.", "0/1", "0/1"]
    path.write_text(
        hdr
        + "\tFORMAT\tT\tN\tOTHER\n"
        + "".join(
            f"chr5\t16\t.\tT\tA,G\t.\tPASS\t{'AS_FilterStatus=fail|PASS' if i == 6 else '.'}\tGT\t{gt}\t"
            f"{'0/1' if i == 5 else '0/0'}\t1/1\n"
            for i, gt in enumerate(cases)
        )
    )
    row = {"T": {"source_profile": "paired_gt", "normal_id": "N"}}
    result = list(variants(path, row, "sarek", "T"))
    assert [r[4] for r in result if not r[-1]] == ["G", "A", "G"]
    assert [r[-1] for r in result[::2]] == [
        "reference_only",
        "other_alt",
        "",
        "missing_gt",
        "missing_gt",
        "normal_alt",
        "allele_filter",
    ]
    path.write_text(hdr + "\nchr5\t16\t.\tT\tA\tPASS\t.\n")
    with pytest.raises(ValueError, match="truncated"):
        list(variants(path, {"T": {"source_profile": "certified_sites"}}, "vcf"))
    path.write_text(hdr + "\nchr5\t16\t.\tT\tA\t.\tPASS\t.\nchr5\t17\t.\tA\tC\t.\t.\t.\n")
    with pytest.raises(ValueError, match="uncertified"):
        list(variants(path, row, "vcf"))
    assert [v[-1] for v in variants(path, {"T": {"source_profile": "certified_sites"}}, "vcf")] == [
        "",
        "site_filter",
    ]


@pytest.mark.parametrize(
    "name",
    ["genome.fa", "genome.fa.fai", "elements.bed", "manifest.tsv", "events.tsv", "classes.tsv", "d1.bed"],
)
def test_changed_byte(tiny, tmp_path, name):
    with (tiny / name).open("a") as stream:
        stream.write("x")
    with pytest.raises(ValueError, match="checksum"):
        check(tiny, tmp_path / "out")


@pytest.mark.parametrize(
    "name,old,new,error",
    [
        ("genome.fa.fai", "100", "101", "length"),
        ("classes.tsv", "A\t", "Z\t", "IDs"),
        ("cds.bed", "90", "18", "CDS"),
        ("manifest.tsv", "T2", "T1", "duplicate"),
        ("manifest.tsv", "GRCh38", "hg19", "native"),
        ("manifest.tsv", "synthetic", "unknown_proxy", "synthetic"),
        ("manifest.tsv", "matched_signed_PASS", "missing", "certification"),
        ("manifest.tsv", "yes", "no", "select"),
        ("events.tsv", "16\tT\t", "16\tG\t", "REF"),
        ("events.tsv", "\t16\t", "\t101\t", "bounds"),
        ("events.tsv", "T1", "absent", "unregistered"),
        ("d1.bed", "40", "104", "bounds"),
    ],
)
def test_fail_closed(tiny, tmp_path, name, old, new, error):
    path = tiny / name
    path.write_text(path.read_text().replace(old, new, 1))
    relock(tiny, name)
    with pytest.raises(ValueError, match=error):
        check(tiny, tmp_path / "out")


def test_caller_identity_and_contig_boundaries(tiny, tmp_path):
    identity = tmp_path / "identity"
    identity.write_text("chr5 100 wrong\n")
    with pytest.raises(ValueError, match="BSgenome"):
        check(tiny, tmp_path / "out", caller=identity)
    seq = {"chr5": b"ACGT"}
    assert validate(seq, "chr5", "4", "T", "A", "SNP") == ""
    assert validate(seq, "chrX", "1", "A", "C", "SNP") == "excluded_contig"
    assert validate(seq, "chr5", "1", "A", "<DEL>", "SNP") == "not_snv"


def test_study_identity_and_hyper(tiny, tmp_path):
    path = tiny / "manifest.tsv"
    path.write_text(path.read_text().replace("S\tD2", "Z\tD1"))
    relock(tiny, path.name)
    out = tmp_path / "out"
    check(tiny, out, rule="cap", minimum=2)
    qc = read(out / "sample_mutation_qc.tsv")
    assert [(r["sample"], r["hypermutator"]) for r in qc] == [("S__D1", "3"), ("S__D3", "0"), ("Z__D1", "0")]
    assert len(read(out / "mutations.tsv")) == 1


def tier_fixture(folder, entry):
    """Serialize exactly the demo records, including a file with no ALT for the eighth donor."""
    b = folder / "bundle"
    shutil.copytree(BUNDLE, b)
    lock = json.loads((b / "lock.json").read_text())
    event = lock["assets"].pop("events.tsv")
    data = read(b / "events.tsv")
    m = (b / "manifest.tsv").read_text()
    sources = []
    if entry == "mutations":
        paths = [b / "events.tsv"]
    elif entry == "maf":
        paths = [b / "calls.maf"]
        paths[0].write_text(
            "Tumor_Sample_Barcode\tChromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\tVariant_Type\n"
            + "".join("\t".join(x.values()) + "\n" for x in data)
        )
        m = m.replace("events.tsv", "calls.maf")
    else:
        paths = []
        m = m.replace("certified_table", "paired_gt")
        for j in range(1, 9):
            path = b / f"calls{j}.vcf.gz"
            paths.append(path)
            text = (
                "##fileformat=VCFv4.2\n##contig=<ID=chr5,length=80000>\n"
                + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                + f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT{j}\tN{j}\n"
            )
            for x in sorted(data, key=lambda x: int(x["pos"])):
                if x["sample"] == f"T{j}":
                    text += f"chr5\t{x['pos']}\t.\t{x['ref']}\t{x['alt']}\t.\tPASS\t.\tGT\t0/1\t0/0\n"
            with gzip.open(path, "wt") as f:
                f.write(text)
            m = m.replace("events.tsv", path.name, 1)
    (b / "manifest.tsv").write_text(m)
    for j, path in enumerate(paths, 1):
        lock["assets"][path.name] = dict(event, format=path.suffix[1:], sha256=sha(path))
        sources.append(
            (
                path,
                dict(
                    cohort="demo", assembly="GRCh38", entry=entry, tumour=f"T{j}" if len(paths) > 1 else None
                ),
            )
        )
    (b / "lock.json").write_text(json.dumps(lock))
    relock(b, "manifest.tsv")
    return b, sources


def test_all_inputs_identical(tmp_path):
    outputs = []
    for entry in ["mutations", "maf", "vcf", "sarek"]:
        folder = tmp_path / entry
        folder.mkdir()
        b, sources = tier_fixture(folder, entry)
        out = folder / "output"
        run(b, out, sources, SHEET, CFG)
        outputs.append(
            tuple(
                (out / f).read_bytes()
                for f in ("mutations.tsv", "validated.tsv", "element_opportunities.tsv")
            )
        )
    assert len(set(outputs)) == 1


def test_no_opportunity_keeps_roster(tiny, tmp_path):
    (tiny / "d2.bed").write_text("")
    relock(tiny, "d2.bed")
    out = tmp_path / "out"
    check(tiny, out)
    assert (out / "tested.bed").read_bytes() == b""
    assert not read(out / "mutations.tsv")
    assert len(read(out / "sample_mutation_qc.tsv")) == 3


def test_read_fields_are_alt_specific(tmp_path):
    f = tmp_path / "data.vcf"
    f.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT\tN\n"
        "chr5\t16\t.\tT\tA,G\t.\tPASS\t.\tGT:DP:AD:AF\t0/2:20:16,1,3:0.05,0.15\t0/0:8:8,0,0:0,0\n"
    )
    records = list(variants(f, {"T": {"source_profile": "paired_gt", "normal_id": "N"}}, "vcf"))
    assert records[1][-2] == ("PASS", "NA", 2, "0/2", "20", "3", "0.15", "0/0", "8", "0", "0")


def test_image_digest(tiny, tmp_path):
    with pytest.raises(ValueError, match="container lock mismatch"):
        check(tiny, tmp_path / "out", images={"utils": "sha256:wrong"})


def test_vcf_reference_header(tmp_path):
    path = tmp_path / "in.vcf"
    path.write_text("##contig=<ID=chr5,length=101>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    with pytest.raises(ValueError, match="contig length"):
        list(variants(path, {"T": {"source_profile": "certified_sites"}}, "vcf", lengths={"chr5": 100}))


def test_tampered_static_proxy(tiny, tmp_path):
    path = tiny / "manifest.tsv"
    path.write_text(path.read_text().replace("d1.bed", "lowmap.bed"))
    relock(tiny, "manifest.tsv")
    with pytest.raises(ValueError, match="static reference"):
        check(tiny, tmp_path / "out")


def test_technical_denominators(tiny, tmp_path):
    path = tiny / "events.tsv"
    path.write_text(path.read_text() + "T2\tchr5\t16\tT\tA\tSNP\n")
    relock(tiny, path.name)
    out = tmp_path / "out"
    check(tiny, out)
    r = read(out / "element_opportunities.tsv")[0]
    assert r["n_mutations"] == "3"
    for field in (
        "recurrent_event_fraction",
        "distinct_donor_fraction",
        "frac_in_low_mappability",
        "max_sample_fraction",
    ):
        assert float(r[field]) == pytest.approx(2 / 3)
    assert r["frac_in_segdup"] == "NA"
