"""bin/sbs96_matrix.py (SBS96MATRIX): the SigProfilerMatrixGenerator 1.6.0 rules on a synthetic genome."""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "bin", "sbs96_matrix.py")
COMP = str.maketrans("ACGT", "TGCA")


def _write_fasta(d, seqs, width=60):
    fa, fai = d / "g.fa", d / "g.fa.fai"
    offset = 0
    with open(fa, "w") as fh, open(fai, "w") as fx:
        for name, s in seqs.items():
            head = f">{name}\n"
            fh.write(head)
            offset += len(head)
            lines = [s[i:i + width] for i in range(0, len(s), width)]
            fh.write("\n".join(lines) + "\n")
            fx.write(f"{name}\t{len(s)}\t{offset}\t{width}\t{width + 1}\n")
            offset += sum(len(x) + 1 for x in lines)
    return fa, fai


def _run(d, rows, fa, fai):
    t = d / "m.tsv"
    pd.DataFrame(rows, columns=["sample", "chrom", "pos", "ref", "alt"]).to_csv(t, sep="\t", index=False)
    cmd = [sys.executable, SCRIPT, "--mutations", str(t), "--fasta", str(fa), "--fai", str(fai), "--prefix", str(d / "o"), "--summary", str(d / "s.tsv")]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p, d / "o.SBS96.tsv", d / "s.tsv", d / "o.sbs96_mutations.tsv"


def _ref_class(seq, pos, ref, alt):
    """Brute force: the pyrimidine-centred class of a 1-based SNV."""
    tri = seq[pos - 2:pos + 1].upper()
    if ref in "AG":
        tri, ref, alt = tri.translate(COMP)[::-1], ref.translate(COMP), alt.translate(COMP)
    return f"{tri[0]}[{ref}>{alt}]{tri[2]}"


@pytest.fixture()
def genome(tmp_path):
    #       1234567890123456789012345678901234567890
    seq = "ACGTACCGATTGACNTTAGCATGCAacgtTGCATGCAAGG"
    fa, fai = _write_fasta(tmp_path, {"chrA": seq, "chrB": "ACGTTGCA" * 10})
    return tmp_path, seq, fa, fai


def test_rules(genome):
    d, seq, fa, fai = genome
    rows = [
        ("S1", "chrA", 6, "C", "T"),    # A C C -> A[C>T]C
        ("S1", "chrA", 8, "G", "A"),    # C G A -> revcomp T C G -> T[C>T]G
        ("S1", "chrA", 8, "G", "A"),    # exact duplicate: counted once
        ("S2", "chrA", 8, "G", "A"),    # same position, other sample: counted
        ("S1", "chrA", 9, "A", "C"),    # adjacent to an SNV of S1 (8): still counted
        ("S1", "chrA", 10, "C", "T"),   # REF differs from the FASTA (T): skipped
        ("S1", "chrA", 13, "A", "G"),   # N at position + 2 (15): skipped
        ("S1", "chrA", 17, "T", "A"),   # N at position - 2 (15): skipped
        ("S1", "chrA", 12, "G", "T"),   # N at position + 3 only: counted
        ("S1", "chrA", 2, "C", "A"),    # window leaves the contig on the left: skipped
        ("S1", "chrA", 39, "G", "T"),   # window leaves the contig on the right: skipped
        ("S1", "chrA", 28, "G", "A"),   # soft-masked (lower-case) bases: counted
        ("S1", "chrZ", 5, "A", "G"),    # contig not in the FASTA: skipped
        ("S1", "chrA", 20, "GC", "AT"), # not a single-base substitution
        ("S1", "chrA", 21, "C", "C"),   # REF equal to ALT: not an SNV
        ("S3", "chrB", 4, "T", "G"),
    ]
    p, mat, summ, muts = _run(d, rows, fa, fai)
    assert p.returncode == 0, p.stderr
    m = pd.read_csv(mat, sep="\t", index_col=0)
    s = pd.read_csv(summ, sep="\t", index_col=0)["value"].to_dict()
    assert list(m.columns) == ["S1", "S2", "S3"]
    assert m.shape[0] == 96 and list(m.index) == sorted(m.index)
    expected = {("S1", "A[C>T]C"): 1, ("S1", "T[C>T]G"): 1, ("S2", "T[C>T]G"): 1, ("S1", _ref_class(seq, 9, "A", "C")): 1,
                ("S1", _ref_class(seq, 12, "G", "T")): 1, ("S1", _ref_class(seq, 28, "G", "A")): 1,
                ("S3", _ref_class("ACGTTGCA" * 10, 4, "T", "G")): 1}
    got = {(c, i): int(v) for c in m.columns for i, v in m[c].items() if v}
    assert got == expected
    assert s == {"rows_in": 16, "snvs_in": 14, "non_snv_rows": 2, "exact_duplicates": 1, "contig_not_in_fasta": 1,
                 "window_outside_contig": 2, "ref_mismatch": 1, "window_not_acgt": 2, "snvs_counted": 7, "samples": 3}
    mt = pd.read_csv(muts, sep="\t")
    assert len(mt) == 7 and set(mt.columns) == {"sample", "chrom", "pos", "ref", "alt", "MutationType"}


def test_random_cohort_matches_brute_force(tmp_path):
    rng = np.random.default_rng(11)
    seq = "".join(rng.choice(list("ACGT"), 20_000))
    fa, fai = _write_fasta(tmp_path, {"chr1": seq}, width=50)
    rows = []
    for k in range(2_000):
        p = int(rng.integers(3, len(seq) - 2))
        r = seq[p - 1]
        rows.append((f"S{k % 7}", "chr1", p, r, str(rng.choice([b for b in "ACGT" if b != r]))))
    p, mat, summ, _ = _run(tmp_path, rows, fa, fai)
    assert p.returncode == 0, p.stderr
    m = pd.read_csv(mat, sep="\t", index_col=0)
    brute = pd.DataFrame(rows, columns=["sample", "chrom", "pos", "ref", "alt"]).drop_duplicates()
    brute["t"] = [_ref_class(seq, r.pos, r.ref, r.alt) for r in brute.itertuples()]
    want = brute.groupby(["t", "sample"]).size().unstack(fill_value=0).reindex(index=m.index, columns=m.columns, fill_value=0)
    assert (m.values == want.values).all()


def test_no_countable_snv_fails(genome):
    d, _, fa, fai = genome
    p, *_ = _run(d, [("S1", "chrZ", 5, "A", "G")], fa, fai)
    assert p.returncode != 0 and "no SNV could be counted" in p.stderr
