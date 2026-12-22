import json
import subprocess
import sys

import pytest

from test_strict_snvs import BUNDLE, ROOT, check, tiny  # noqa: F401
from callable_regions import check_policy, contexts, STRICT_PINS
from resolve_donors import variants


def test_strict_policy_cannot_be_relocked():
    lock = json.loads((BUNDLE / "lock.json").read_text())
    lock.update(scope="input_only", cds_policy="strict-grch38-v1")
    for k, v in STRICT_PINS.items():
        lock["assets"][k]["sha256"] = v
    check_policy(lock)
    lock["assets"]["cds.bed"]["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="unreviewed"):
        check_policy(lock)


def test_flanks():
    assert sum(contexts({"chr1": [(0, 7)]}, {"chr1": b"ACGNACG"}).values()) == 6


def test_shared_file_identity(tmp_path):
    f = tmp_path / "x.vcf"
    f.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT\tU\tN\n")
    records = {k: dict(normal_id="N", study_id=k, donor_id=k, source_profile="paired_gt") for k in "TU"}
    with pytest.raises(ValueError, match="ambiguous VCF"):
        list(variants(f, records, "vcf"))


@pytest.mark.parametrize("row", ["chr8\t0\t5", "chr5\t1\t200", "chr5\t12\t11", "chr5\t11\t13"])
def test_malformed_callable_mask(tiny, tmp_path, row):  # noqa: F811
    out = tmp_path / "out"
    check(tiny, out)
    mask = tmp_path / "mask"
    mask.write_text("chr5\t10\t80\n" + row + "\n")
    args = [
        sys.executable,
        ROOT / "bin/simulate_null.py",
        "--mutations",
        out / "mutations.tsv",
        "--callable-bed",
        mask,
        "--fasta",
        tiny / "genome.fa",
        "--fai",
        tiny / "genome.fa.fai",
        "--seed",
        "42",
        "--output",
        tmp_path / "null",
        "--summary",
        tmp_path / "summary",
    ]
    p = subprocess.run(args, capture_output=True, text=True)
    assert p.returncode and ("out-of-bounds BED" in p.stderr or "unsorted mask" in p.stderr)
