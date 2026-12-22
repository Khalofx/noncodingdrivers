"""Reproduce the strict test bundle offline from an indexed GRCh38 FASTA."""

import argparse
import hashlib
import json
from pathlib import Path

import pysam

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("fasta", type=Path)
parser.add_argument("out", type=Path)
args = parser.parse_args()
p = args.out
p.mkdir(exist_ok=False)
template = Path(__file__).resolve().parents[2] / "tests/data/strict"
with pysam.FastaFile(str(args.fasta)) as fa:
    seq = fa["chr5"][:80000].upper()


def put(name, text):
    (p / name).write_text(text)


put("genome.fa", ">chr5\n" + "".join(seq[j : j + 80] + "\n" for j in range(0, len(seq), 80)))
put("genome.fa.fai", "chr5\t80000\t6\t80\t81\n")
put(
    "elements.bed",
    "chr5\t27000\t27200\tA\nchr5\t27250\t27300\tA\nchr5\t27100\t27250\tB\nchr5\t73000\t73100\tC\n",
)
put("classes.tsv", "element_id\telement_class\nA\tpromoter\nB\tenhancer\nC\tpromoter\n")
put("cds.bed", "chr5\t32000\t32200\n")
put("lowmap.bed", "chr5\t27100\t27150\n")
put(
    "samplesheet.csv",
    "sample,entry,cohort,assembly,mutations\ninput1,mutations,demo,GRCh38,tests/data/strict/events.tsv\n",
)
manifest = "cohort_id study_id donor_id tumour_id normal_id selected assay assembly caller caller_version somatic_filter_provenance source_profile variant_uri callable_bed_uri callability_source sequencing_batch purity_if_available specimen_selection_reason".split()
m = ["\t".join(manifest)]
t = ["sample\tchrom\tpos\tref\talt\tvtype"]
for j in range(1, 9):
    put(f"d{j}.bed", f"chr5\t{12000 + 100 * j}\t{72000 - 100 * j}\n")
    m.append(
        "\t".join(
            f"demo S D{j} T{j} N{j} yes WGS GRCh38 Fixture 1 matched_signed_PASS certified_table events.tsv d{j}.bed synthetic batch1 NA baseline".split()
        )
    )
    if j == 8:
        continue
    for pos in [
        27100 + j * 7,
        27200 + j * 9,
        32000 + j,
        13000 + j * 111,
        45000 + j * 111,
        54000 + j * 99,
        71199 + j * 65,
    ]:
        r = seq[pos - 1]
        assert r in "ACGT", (pos, r)
        t.append(f"T{j}\tchr5\t{pos}\t{r}\t{'ACGT'[('ACGT'.index(r) + 1) % 4]}\tSNP")
put("manifest.tsv", "\n".join(m) + "\n")
put("events.tsv", "\n".join(t) + "\n")

lock = json.loads((template / "lock.json").read_text())
for k, entry in lock["assets"].items():
    if hashlib.sha256((p / k).read_bytes()).hexdigest() != entry["sha256"]:
        raise ValueError(f"Reviewed hash mismatch for {k}")
(p / "lock.json").write_bytes((template / "lock.json").read_bytes())
