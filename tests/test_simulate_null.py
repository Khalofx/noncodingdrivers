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


# ---------------------------------------------------------------------------------------------
# Task 1.6 (D70): PCAWG Sanger steps 1 and 3 (--exclude-gtf / --exclude-bed, --min-distance) and the
# repeat-matched indel null (--indel-model repeat). All off by default.
# ---------------------------------------------------------------------------------------------
OLD_FREE = ("snvs_excluded_regions", "snvs_dropped_near_original", "indels_broad_fallback_repeat", "indels_broad_fallback_other")


def _run_opts(d, tab, fa, fai, seed, name, extra, window=50000):
    out, summ = d / f"{name}.tsv", d / f"{name}.summary.tsv"
    subprocess.run([sys.executable, SCRIPT, "--mutations", str(tab), "--fasta", str(fa), "--fai", str(fai), "--seed", str(seed),
                    "--window", str(window), "--output", str(out), "--summary", str(summ)] + extra, check=True)
    summary = {k: int(v) for k, v in (line.rstrip("\n").split("\t") for line in open(summ) if not line.startswith("metric"))}
    return [line.rstrip("\n").split("\t") for line in open(out)][1:], summary


def test_new_options_off_add_no_metric(cohort):
    d, _, tab, fa, fai = cohort
    _, summary = _run_opts(d, tab, fa, fai, 3, "plain", [])
    assert not set(OLD_FREE) & set(summary)


def test_min_distance_drops_exactly_the_near_draws(cohort):
    d, _, tab, fa, fai = cohort
    base, s0 = _run_opts(d, tab, fa, fai, 3, "md0", [])
    near, s1 = _run_opts(d, tab, fa, fai, 3, "md1", ["--min-distance", "5000"])
    obs = [line.rstrip("\n").split("\t") for line in open(tab)][1:]
    snvs = [r for r in obs if r[5] == "SNP" and len(r[3]) == 1 and len(r[4]) == 1 and r[3] != r[4]]
    # the same random draws: the rows kept are the rows of the plain null that moved more than 5,000 bases
    by_row = {}
    for o in snvs:
        by_row.setdefault((o[0], o[1], o[3]), []).append(int(o[2]))
    assert s1["snvs_dropped_near_original"] > 0
    assert set(map(tuple, near)) <= set(map(tuple, base))
    assert s0["snvs_out"] - s1["snvs_out"] <= s1["snvs_dropped_near_original"]
    far = [r for r in base if all(abs(int(r[2]) - p) > 5000 for p in by_row.get((r[0], r[1], r[3]), []) + by_row.get((r[0], r[1], r[3].translate(COMP)), []))]
    assert set(map(tuple, far)) <= set(map(tuple, near))


def test_min_distance_unit(tmp_path):
    """Exact rule on a contig of one repeated trinucleotide: |new - old| <= N is dropped, the original position included."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("simulate_null", SCRIPT)
    sim = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sim)
    seq = "ACG" * 2000
    fa, fai = tmp_path / "u.fa", tmp_path / "u.fa.fai"
    fa.write_text(">u\n" + seq + "\n")
    fai.write_text(f"u\t{len(seq)}\t3\t{len(seq)}\t{len(seq) + 1}\n")
    rows = ["sample\tchrom\tpos\tref\talt\tvtype"] + [f"S{k}\tu\t3002\tC\tT\tSNP" for k in range(300)]
    tab = tmp_path / "u.tsv"
    tab.write_text("\n".join(rows) + "\n")
    plain, _ = _run_opts(tmp_path, tab, fa, fai, 9, "u0", [], window=600)
    cut, s = _run_opts(tmp_path, tab, fa, fai, 9, "u1", ["--min-distance", "60"], window=600)
    assert all(abs(int(r[2]) - 3002) > 60 for r in cut)
    assert [r for r in plain if abs(int(r[2]) - 3002) > 60] == cut
    assert s["snvs_dropped_near_original"] == sum(abs(int(r[2]) - 3002) <= 60 for r in plain)


def test_exclusion_removes_exactly_the_snvs_in_the_regions(cohort):
    d, seqs, tab, fa, fai = cohort
    obs = [line.rstrip("\n").split("\t") for line in open(tab)][1:]
    gtf, bed = d / "x.gtf", d / "x.bed"
    gtf.write_text("##comment\n"
                   "chrA\tt\tgene\t1\t300000\t.\t+\t.\tgene_id \"g\";\n"            # a gene line: not used
                   "chrA\tt\tCDS\t20001\t60000\t.\t+\t0\tgene_id \"g\";\n"          # 1-based closed: 0-based 20000..59999
                   "chrA\tt\tCDS\t50001\t70000\t.\t+\t0\tgene_id \"g\";\n")         # overlaps the first: merged
    bed.write_text("chrB\t1000\t30000\tregion\n")                                   # 0-based half-open
    _, s0 = _run_opts(d, tab, fa, fai, 3, "x0", [])
    _, s1 = _run_opts(d, tab, fa, fai, 3, "x1", ["--exclude-gtf", str(gtf), "--exclude-bed", str(bed)])

    def inside(r):
        p0 = int(r[2]) - 1
        return (r[1] == "chrA" and 20000 <= p0 < 70000) or (r[1] == "chrB" and 1000 <= p0 < 30000)
    snv_ok = [r for r in obs if r[5] == "SNP" and len(r[3]) == 1 and len(r[4]) == 1 and r[3] != r[4]
              and r[1] in seqs and seqs[r[1]][int(r[2]) - 1] == r[3]]
    expected = sum(inside(r) for r in snv_ok)
    assert expected > 10
    assert s1["snvs_excluded_regions"] == expected
    assert s0["snvs_out"] + s0["duplicates_collapsed"] - (s1["snvs_out"] + s1["duplicates_collapsed"]) == expected
    _, s2 = _run_opts(d, tab, fa, fai, 3, "x2", ["--exclude-bed", str(bed)])        # BED alone
    assert s2["snvs_excluded_regions"] == sum(r[1] == "chrB" and 1000 <= int(r[2]) - 1 < 30000 for r in snv_ok)


def _copies(s, start, unit, cap=30):
    k = 0
    while k < cap and s[start + k * len(unit):start + (k + 1) * len(unit)] == unit:
        k += 1
    return k


def _repeat_class(t):
    return min(t, 11)


def _repeat_candidates(s, row, W):
    """Reference implementation of the repeat model (D70 as amended): (candidates, t, fell_back)."""
    pos = int(row[2])
    if row[5] == "DEL":
        unit, L = row[3], len(row[3])
        p0 = pos - 1
        broad = [q for q in range(max(1, p0 - W), min(len(s) - L - 1, p0 + W) + 1)
                 if (s[q - 1], s[q + L]) == (s[p0 - 1], s[p0 + L]) and (s[p0 + L - 1] == s[p0 - 1] or s[q + L - 1] != s[q - 1])]
        t = _repeat_class(1 + _copies(s, p0 + L, unit))
        if t >= 2:
            rule = [q for q in broad if s[q:q + L] == unit and _repeat_class(1 + _copies(s, q + L, unit)) == t]
        else:
            rule = [q for q in broad if not (q + 2 * L <= len(s) and s[q + L:q + 2 * L] == s[q:q + L])]
    else:
        unit = row[4]
        p0 = pos - 1
        broad = [q for q in range(max(0, p0 - W), min(len(s) - 2, p0 + W) + 1) if (s[q], s[q + 1]) == (s[p0], s[p0 + 1])]
        t = _repeat_class(_copies(s, p0 + 1, unit))
        rule = [q for q in broad if _repeat_class(_copies(s, q + 1, unit)) == t]
    if len(rule) > 1:
        return [q + 1 for q in rule], t, False
    return [q + 1 for q in broad], t, True


@pytest.fixture(scope="module")
def repeat_cohort(tmp_path_factory):
    """Homopolymer and dinucleotide runs of several lengths in random sequence, indels in them, long deletions outside
    repeats, and one GT run that is the only one of its kind (its deletion has no other candidate: Broad fallback)."""
    d = tmp_path_factory.mktemp("repeat")
    rng = np.random.default_rng(11)
    parts = []
    for k in range(600):
        parts.append("".join(rng.choice(list("ACT"), int(rng.integers(20, 60)))))          # no G outside the runs
        b = "ACT"[k % 3]
        parts.append(b * int(rng.integers(2, 14)) if k % 3 else ("AT" if k % 2 else "CA") * int(rng.integers(2, 8)))
        if k == 300:
            parts.append("C" + "GT" * 7 + "C")                                               # the only GT run
    s = "".join(parts)
    fa, fai = d / "r.fa", d / "r.fa.fai"
    lines = [s[i:i + 60] for i in range(0, len(s), 60)]
    fa.write_text(">chrR\n" + "\n".join(lines) + "\n")
    fai.write_text(f"chrR\t{len(s)}\t6\t60\t61\n")
    rows = ["sample\tchrom\tpos\tref\talt\tvtype"]
    k = 0
    for m in __import__("re").finditer(r"(A{3,}|C{3,}|T{3,}|(?:AT){2,}|(?:CA){2,})", s):
        start, run = m.start(), m.group(0)
        unit = run[0] if len(set(run)) == 1 else run[:2]
        if start < 2 or s[start - 1] == unit[-1]:
            continue
        if k % 2:
            rows.append(f"P{k}\tchrR\t{start + 1}\t{unit}\t-\tDEL")
        else:
            rows.append(f"P{k}\tchrR\t{start}\t-\t{unit}\tINS")
        k += 1
    g = s.index("GTGTGTGTGTGTGT")
    rows.append(f"G1\tchrR\t{g + 1}\tGT\t-\tDEL")                                                # repeat, no other candidate
    for j in range(40):                                                                         # long deletions outside repeats
        p = 500 + j * (len(s) - 1000) // 40
        ref = s[p - 1:p + 9]
        if s[p - 2] != ref[-1] and s[p + 9:p + 19] != ref:
            rows.append(f"L{j}\tchrR\t{p}\t{ref}\t-\tDEL")
    tab = d / "r.tsv"
    tab.write_text("\n".join(rows) + "\n")
    return d, s, tab, fa, fai


def test_repeat_model_follows_the_reference_rule(repeat_cohort):
    d, s, tab, fa, fai = repeat_cohort
    obs = [line.rstrip("\n").split("\t") for line in open(tab)][1:]
    W = 3000
    null, summary = _run_opts(d, tab, fa, fai, 4, "rep", ["--indels", "--indel-model", "repeat"], window=W)
    assert summary["indels_out"] == len(null) == len(obs) and summary["indel_duplicates_collapsed"] == 0
    fall = {"repeat": 0, "other": 0}
    kinds = {"repeat_seq": 0, "length_only": 0}
    for o, n in zip(obs, null):
        cand, t, fell = _repeat_candidates(s, o, W)
        q = int(n[2])
        assert (n[0], n[1], n[5]) == (o[0], o[1], o[5]) and q in cand
        if fell:
            fall["repeat" if t >= 2 else "other"] += 1
        elif o[5] == "DEL":
            L = len(o[3])
            if t >= 2:
                assert n[3] == o[3]                                                     # sequence kept in a repeat
                kinds["repeat_seq"] += 1
            else:
                assert len(n[3]) == L and s[q - 1 + L:q - 1 + 2 * L] != n[3]          # length only, no copy follows
                kinds["length_only"] += 1
        else:
            assert n[4] == o[4] and _repeat_class(_copies(s, q, o[4])) == t
    assert (summary["indels_broad_fallback_repeat"], summary["indels_broad_fallback_other"]) == (fall["repeat"], fall["other"])
    assert fall["repeat"] >= 1                                                           # the GT deletion
    assert kinds["repeat_seq"] > 20 and kinds["length_only"] > 10


def test_repeat_model_draws_exactly_the_candidates(repeat_cohort):
    import importlib.util

    import pandas as pd
    spec = importlib.util.spec_from_file_location("simulate_null", SCRIPT)
    sim = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sim)
    _, s, tab, _, _ = repeat_cohort
    codes = sim.LUT[np.frombuffer(s.encode(), dtype=np.uint8)]
    obs = [line.rstrip("\n").split("\t") for line in open(tab)][1:]
    W = 3000
    gt = [o for o in obs if o[0] == "G1"][0]
    long_del = [o for o in obs if o[0].startswith("L")][0]
    run_del = [o for o in obs if o[0].startswith("P") and o[5] == "DEL" and len(o[3]) == 1][0]
    run_ins = [o for o in obs if o[0].startswith("P") and o[5] == "INS"][0]
    for o in (gt, long_del, run_del, run_ins):
        exp, t, fell = _repeat_candidates(s, o, W)
        assert (o is gt) == fell
        frame = pd.DataFrame({"pos": [o[2]] * 3000, "ref": [o[3]] * 3000, "alt": [o[4]] * 3000})
        counts = {k: 0 for k in ("indel_context_undefined_dropped", "indel_ref_mismatch_dropped", "indel_input_not_left_aligned",
                                 "indels_drawn_at_original", "indels_broad_fallback_repeat", "indels_broad_fallback_other")}
        drawn = [v[0] for v in sim.move_indels(frame, codes, W, np.random.default_rng(2), counts, "repeat")]
        assert set(drawn) == set(exp)
        assert counts["indels_broad_fallback_repeat"] == (3000 if fell and t >= 2 else 0)


def test_repeat_model_needs_indels_and_broad_is_unchanged(repeat_cohort):
    d, _, tab, fa, fai = repeat_cohort
    broad, sb = _run_opts(d, tab, fa, fai, 4, "b1", ["--indels"], window=3000)
    named, sn = _run_opts(d, tab, fa, fai, 4, "b2", ["--indels", "--indel-model", "broad"], window=3000)
    assert broad == named and sb == sn and not set(OLD_FREE) & set(sb)
    p = subprocess.run([sys.executable, SCRIPT, "--mutations", str(tab), "--fasta", str(fa), "--fai", str(fai), "--seed", "1",
                        "--output", str(d / "e.tsv"), "--summary", str(d / "e.s.tsv"), "--indel-model", "repeat"],
                       capture_output=True, text=True)
    assert p.returncode != 0 and "--indel-model repeat needs --indels" in p.stderr
