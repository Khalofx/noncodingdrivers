"""bin/simulate_null.py (SIMULATENULL, D32): determinism and the properties of the null."""
import hashlib
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "bin", "simulate_null.py")
COMP = str.maketrans("ACGT", "TGCA")


def _context_class(tri):
    rc = tri.translate(COMP)[::-1]
    return min(tri, rc)


@pytest.fixture(scope="module")
def cohort(tmp_path_factory):
    d = tmp_path_factory.mktemp("null")
    rng = np.random.default_rng(7)
    seqs = {"chrA": "".join(rng.choice(list("ACGT"), 300_000)), "chrB": "N" * 50 + "".join(rng.choice(list("ACGT"), 120_000))}
    fa, fai = d / "g.fa", d / "g.fa.fai"
    offset = 0
    with open(fa, "w") as fh, open(fai, "w") as fx:
        for name, s in seqs.items():
            head = f">{name}\n"
            fh.write(head)
            offset += len(head)
            lines = [s[i:i + 60] for i in range(0, len(s), 60)]
            fh.write("\n".join(lines) + "\n")
            fx.write(f"{name}\t{len(s)}\t{offset}\t60\t61\n")
            offset += sum(len(x) + 1 for x in lines)
    rows = ["sample\tchrom\tpos\tref\talt\tvtype"]
    for k in range(400):
        name = "chrA" if k % 3 else "chrB"
        s = seqs[name]
        p = int(rng.integers(100, len(s) - 100))
        while s[p - 2:p + 1].count("N"):
            p += 1
        ref = s[p - 1]
        alt = "ACGT".replace(ref, "")[k % 3]
        rows.append(f"S{k % 7}\t{name}\t{p}\t{ref}\t{alt}\tSNP")
    rows.append("S1\tchrA\t5000\tAC\t-\tDEL")                 # not carried
    rows.append("S2\tchrA\t6000\t" + ("A" if seqs["chrA"][5999] != "A" else "C") + "\tG\tSNP")   # REF mismatch (or G>G skipped as non-SNV)
    tab = d / "m.tsv"
    tab.write_text("\n".join(rows) + "\n")
    return d, seqs, tab, fa, fai


def _run(d, tab, fa, fai, seed, name):
    out, summ = d / f"{name}.tsv", d / f"{name}.summary.tsv"
    subprocess.run([sys.executable, SCRIPT, "--mutations", str(tab), "--fasta", str(fa), "--fai", str(fai),
                    "--seed", str(seed), "--window", "50000", "--output", str(out), "--summary", str(summ)], check=True)
    return out, dict(line.rstrip("\n").split("\t") for line in open(summ) if not line.startswith("metric"))


def test_same_seed_same_table(cohort):
    d, _, tab, fa, fai = cohort
    a, _ = _run(d, tab, fa, fai, 11, "a")
    b, _ = _run(d, tab, fa, fai, 11, "b")
    c, _ = _run(d, tab, fa, fai, 12, "c")
    md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()   # noqa: E731
    assert md5(a) == md5(b)
    assert md5(a) != md5(c)


def test_null_keeps_context_window_and_patient(cohort):
    d, seqs, tab, fa, fai = cohort
    out, summary = _run(d, tab, fa, fai, 11, "props")
    obs = [line.rstrip("\n").split("\t") for line in open(tab)][1:]
    null = [line.rstrip("\n").split("\t") for line in open(out)][1:]
    assert int(summary["non_snv_not_carried"]) >= 1
    assert int(summary["snvs_out"]) == len(null) > 300
    obs_snv = [r for r in obs if r[5] == "SNP" and len(r[3]) == 1 and r[3] != r[4] and seqs[r[1]][int(r[2]) - 1] == r[3]]
    assert int(summary["ref_mismatch_dropped"]) == sum(1 for r in obs if r[5] == "SNP" and r[3] != r[4] and len(r[3]) == 1) - len(obs_snv)
    moved = 0
    for o, n in zip(obs_snv, null):          # same order; no duplicates expected at this density
        assert n[0] == o[0] and n[1] == o[1]                    # patient and contig kept
        p, q = int(o[2]), int(n[2])
        assert abs(p - q) <= 50000                               # window
        s = seqs[n[1]]
        assert s[q - 1] == n[3]                                  # REF matches the genome at the new site
        assert _context_class(s[p - 2:p + 1]) == _context_class(s[q - 2:q + 1])
        same = s[p - 2:p + 1] == s[q - 2:q + 1]
        assert (n[3], n[4]) == ((o[3], o[4]) if same else (o[3].translate(COMP), o[4].translate(COMP)))
        moved += p != q
    assert moved > 0.9 * len(obs_snv)


# ---------------------------------------------------------------------------------------------------
# --indels: the PCAWG Broad design for insertions and deletions (D63)
# ---------------------------------------------------------------------------------------------------
W_INDEL = 300


def _left_align_del(s, p, n):
    """1-based start of the left-aligned form of the deletion of n bases starting at p."""
    while p > 1 and s[p - 2] == s[p + n - 2]:
        p -= 1
    return p


def _del_candidates(s, p, n, w):
    """Brute force: 1-based starts a deletion of n bases at p may move to (independent of the script)."""
    a, b = s[p - 2], s[p - 1 + n]
    aligned = s[p + n - 2] != a
    out = []
    for q in range(max(2, p - w), min(len(s) - n, p + w) + 1):
        if s[q - 2] != a or s[q - 1 + n] != b or set(s[q - 1:q - 1 + n]) - set("ACGT"):
            continue
        if aligned and s[q + n - 2] == a:
            continue
        out.append(q)
    return out


def _ins_candidates(s, p, w):
    """Brute force: 1-based anchors an insertion after base p may move to."""
    a, b = s[p - 1], s[p]
    return [q for q in range(max(1, p - w), min(len(s) - 1, p + w) + 1) if s[q - 1] == a and s[q] == b]


@pytest.fixture(scope="module")
def indel_cohort(tmp_path_factory):
    d = tmp_path_factory.mktemp("null_indels")
    rng = np.random.default_rng(23)
    core = "".join(rng.choice(list("ACGT"), 30_000))
    seqs = {"chrA": core[:12_000] + "N" * 40 + core[12_000:], "chrB": "".join(rng.choice(list("ACGT"), 8_000))}
    fa, fai = d / "g.fa", d / "g.fa.fai"
    offset = 0
    with open(fa, "w") as fh, open(fai, "w") as fx:
        for name, s in seqs.items():
            head = f">{name}\n"
            fh.write(head)
            offset += len(head)
            lines = [s[i:i + 60] for i in range(0, len(s), 60)]
            fh.write("\n".join(lines) + "\n")
            fx.write(f"{name}\t{len(s)}\t{offset}\t60\t61\n")
            offset += sum(len(x) + 1 for x in lines)
    rows = ["sample\tchrom\tpos\tref\talt\tvtype"]
    for k in range(300):
        name = "chrA" if k % 4 else "chrB"
        s = seqs[name]
        p = int(rng.integers(500, len(s) - 500))
        if k % 3 == 0:                                            # SNV
            while "N" in s[p - 2:p + 1]:
                p += 1
            ref = s[p - 1]
            rows.append(f"S{k % 5}\t{name}\t{p}\t{ref}\t{'ACGT'.replace(ref, '')[k % 3]}\tSNP")
        elif k % 3 == 1:                                          # deletion of 1-8 bases, left-aligned
            n = int(rng.integers(1, 9))
            while "N" in s[p - 12:p + n + 2]:
                p += 60
            p = _left_align_del(s, p, n)
            rows.append(f"S{k % 5}\t{name}\t{p}\t{s[p - 1:p - 1 + n]}\t-\tDEL")
        else:                                                     # insertion of 1-4 bases, left-aligned
            n = int(rng.integers(1, 5))
            while "N" in s[p - 2:p + 2]:
                p += 60
            ins = "".join(rng.choice(list("ACGT"), n))
            while ins[-1] == s[p - 1]:                            # left-align: rotate the motif across the anchor
                ins, p = s[p - 1] + ins[:-1], p - 1
            rows.append(f"S{k % 5}\t{name}\t{p}\t-\t{ins}\tINS")
    a = seqs["chrA"]
    special = {
        "ref_mismatch": f"S1\tchrA\t700\t{'A' if a[699] != 'A' else 'C'}\t-\tDEL",
        "contig_start": f"S1\tchrA\t1\t{a[0]}\t-\tDEL",                       # no 5' neighbour
        "next_to_n": "S2\tchrA\t12000\t-\tG\tINS",                           # 3' neighbour is N
        "mnv": f"S2\tchrA\t900\t{a[899:901]}\tTT\tDNP",
        "vcf_style": f"S3\tchrA\t950\t{a[949:951]}\t{a[949]}\tDEL",           # not '-' notation: not carried
        "absent_contig": "S3\tchrZ\t100\tA\t-\tDEL",
    }
    q = 2000
    while a[q - 2] != a[q - 1]:                                   # a deletion that is NOT left-aligned
        q += 1
    special["not_left_aligned"] = f"S4\tchrA\t{q}\t{a[q - 1]}\t-\tDEL"
    rows += list(special.values())
    tab = d / "m.tsv"
    tab.write_text("\n".join(rows) + "\n")
    return d, seqs, tab, fa, fai, special


def _run_indels(d, tab, fa, fai, seed, name, indels=True):
    out, summ = d / f"{name}.tsv", d / f"{name}.summary.tsv"
    cmd = [sys.executable, SCRIPT, "--mutations", str(tab), "--fasta", str(fa), "--fai", str(fai), "--seed", str(seed),
           "--window", str(W_INDEL), "--output", str(out), "--summary", str(summ)] + (["--indels"] if indels else [])
    subprocess.run(cmd, check=True)
    summary = dict(line.rstrip("\n").split("\t") for line in open(summ) if not line.startswith("metric"))
    return [line.rstrip("\n").split("\t") for line in open(out)][1:], {k: int(v) for k, v in summary.items()}


def test_indels_do_not_change_the_snv_rows(indel_cohort):
    d, _, tab, fa, fai, _ = indel_cohort
    off, s_off = _run_indels(d, tab, fa, fai, 5, "off", indels=False)
    on, s_on = _run_indels(d, tab, fa, fai, 5, "on")
    again, _ = _run_indels(d, tab, fa, fai, 5, "again")
    other, _ = _run_indels(d, tab, fa, fai, 6, "other")
    assert all(r[5] == "SNP" for r in off) and "indels_in" not in s_off
    assert [r for r in on if r[5] == "SNP"] == off                 # separate random stream for indels
    assert on == again and on != other                             # deterministic in the seed
    assert s_on["snvs_out"] == s_off["snvs_out"] and s_on["duplicates_collapsed"] == s_off["duplicates_collapsed"]


def test_indel_null_keeps_neighbours_length_window_and_patient(indel_cohort):
    d, seqs, tab, fa, fai, special = indel_cohort
    null, summary = _run_indels(d, tab, fa, fai, 5, "props")
    obs = [line.rstrip("\n").split("\t") for line in open(tab)][1:]
    dropped = {special[k] for k in ("ref_mismatch", "contig_start", "next_to_n", "absent_contig")}
    carried = [r for r in obs if r[5] in ("INS", "DEL") and "-" in (r[3], r[4]) and "\t".join(r) not in dropped]
    got = [r for r in null if r[5] != "SNP"]
    assert summary["indels_in"] == len(carried) + 4
    assert (summary["indel_ref_mismatch_dropped"], summary["indel_context_undefined_dropped"], summary["indel_contig_absent_dropped"]) == (1, 2, 1)
    assert summary["indel_input_not_left_aligned"] >= 1
    assert summary["non_snv_not_carried"] == 2                     # the DNP and the VCF-style deletion
    assert summary["indels_out"] == len(got) == len(carried) - summary["indel_duplicates_collapsed"]
    assert summary["indel_duplicates_collapsed"] == 0              # needed for the row-by-row comparison below
    moved = 0
    for o, n in zip(carried, got):                                 # input order is kept
        s = seqs[o[1]]
        p, q = int(o[2]), int(n[2])
        assert (n[0], n[1], n[5]) == (o[0], o[1], o[5]) and abs(p - q) <= W_INDEL
        if o[5] == "DEL":
            k = len(o[3])
            assert n[4] == "-" and len(n[3]) == k and s[q - 1:q - 1 + k] == n[3]          # length kept, bases from the genome
            assert (s[q - 2], s[q - 1 + k]) == (s[p - 2], s[p - 1 + k])                   # 5' and 3' neighbours
            if s[p + k - 2] != s[p - 2]:
                assert s[q + k - 2] != s[q - 2]                                           # left-aligned
            assert q in _del_candidates(s, p, k, W_INDEL)
        else:
            assert n[3] == "-" and n[4] == o[4]                                           # inserted sequence kept
            assert (s[q - 1], s[q]) == (s[p - 1], s[p])
            assert n[4][-1] != s[q - 1]                                                   # still left-aligned
            assert q in _ins_candidates(s, p, W_INDEL)
        moved += p != q
    assert moved > 0.8 * len(carried)


def test_indel_draw_covers_exactly_the_candidates(indel_cohort):
    """Every candidate position is drawn, and nothing else (uniform draw, original position included)."""
    import importlib.util

    import pandas as pd
    spec = importlib.util.spec_from_file_location("simulate_null", SCRIPT)
    sim = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sim)
    _, seqs, _, _, _, special = indel_cohort
    s = seqs["chrA"]
    codes = sim.LUT[np.frombuffer(s.encode(), dtype=np.uint8)]
    p_del = _left_align_del(s, 5000, 3)
    p_nla = int(special["not_left_aligned"].split("\t")[2])
    p_ins = 7000
    motif = "ACGT".replace(s[p_ins - 1], "")[0] * 2                # ends on a base other than the anchor: left-aligned
    cases = [(p_del, s[p_del - 1:p_del + 2], "-", _del_candidates(s, p_del, 3, W_INDEL)),
             (p_nla, s[p_nla - 1], "-", _del_candidates(s, p_nla, 1, W_INDEL)),
             (p_ins, "-", motif, _ins_candidates(s, p_ins, W_INDEL))]
    for pos, ref, alt, expected in cases:
        assert pos in expected and len(expected) > 5
        frame = pd.DataFrame({"pos": [str(pos)] * 4000, "ref": [ref] * 4000, "alt": [alt] * 4000})
        counts = {k: 0 for k in ("indel_context_undefined_dropped", "indel_ref_mismatch_dropped", "indel_input_not_left_aligned", "indels_drawn_at_original")}
        drawn = [v[0] for v in sim.move_indels(frame, codes, W_INDEL, np.random.default_rng(1), counts)]
        seen = {q: drawn.count(q) for q in set(drawn)}
        assert set(seen) == set(expected)
        assert max(seen.values()) < 3 * min(seen.values())         # no candidate is favoured (4000 draws)
        assert counts["indels_drawn_at_original"] == seen[pos]
