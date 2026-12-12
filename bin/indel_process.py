#!/usr/bin/env python3
"""INDELPROCESS: per-gene test for localized indel hypermutation and per-element indel counts (in-house, D64).

Gene test, as in Rheinbay et al. 2020 (Supplementary Information section 19), per cohort and for every gene of
type protein_coding or lncRNA (whole gene span of the GENCODE GTF):
  share test  P(X >= n_2to5) for X ~ Binomial(n_indels, b), b = share of 2-5 base indels over all those genes
              (genes with at least one indel);
  rate test   P(X >= n_indels) for X ~ Binomial(gene_bp x patients, r), r = indels in genes / (gene bp x patients).
Both sets of p-values are corrected by Benjamini-Hochberg separately; a gene is flagged (indel_process true) when
both q-values are below --fdr (0.1).

Indels are the INS and DEL rows of the cohort table in '-' notation with ACGT alleles, of any length, placed at
their table position (first deleted base, or the base before an insertion). Patients are the distinct samples.

Element level (not in the paper), one row per element of the consensus table: indel rows, patients with an indel,
distinct indel sites (chrom, pos, ref, alt), the largest number of patients at one site, the 2-5 base count and
share, the flagged genes that the element's fragments overlap, and indel_process_status:
  flagged                    a flagged gene still passes both tests after the element's own indels and bases are
                             left out of it: the excess is gene-wide, as a mutational process would give;
  flagged_only_with_element  a flagged gene overlaps the element but does not pass without it: the excess is focal;
  not_flagged                no flagged gene overlaps the element.
The leave-out test keeps b and r and passes when both p-values are at or below the largest p-value that
Benjamini-Hochberg rejected in the cohort-wide test. indel_process_genes_rate_without_element names the flagged
genes whose RATE test alone still passes without the element (the share test has little power on the few indels
left). A flag, never a filter: no element is removed or re-ranked.
"""
import argparse
import bisect
import collections
import csv
import gzip
import math
import re
import sys

GENE_TYPES = ("protein_coding", "lncRNA")
ACGT = re.compile(r"^[ACGT]+$")


def binom_sf(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p). The first term is built from logarithms of small ratios and the others by the
    recurrence pmf(i + 1) = pmf(i) (n - i) / (i + 1) p / (1 - p), so large n loses no precision (lgamma differences do)."""
    if k <= 0:
        return 1.0
    if k > n or p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    odds = p / (1.0 - p)
    if k <= n * p:                       # the lower tail is the short one: 1 - P(X <= k - 1)
        t = math.exp(n * math.log1p(-p))
        terms = [t]
        for i in range(0, k - 1):
            t *= (n - i) / (i + 1) * odds
            terms.append(t)
        return min(1.0, max(0.0, 1.0 - math.fsum(terms)))
    m = min(k, n - k)
    logc = math.fsum(math.log((n - m + j) / j) for j in range(1, m + 1))     # log C(n, k)
    t = math.exp(logc + k * math.log(p) + (n - k) * math.log1p(-p))
    terms, i = [t], k
    while i < n and t > 0.0:
        t *= (n - i) / (i + 1) * odds
        if t < 1e-18 * terms[0]:
            break
        terms.append(t)
        i += 1
    return min(1.0, math.fsum(terms))


def bh(pvals):
    """Benjamini-Hochberg q-values, in input order."""
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    q = [1.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, pvals[i] * m / rank)
        q[i] = prev
    return q


def read_genes(path):
    genes = []
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attr = dict(re.findall(r'(\S+) "([^"]*)"', f[8]))
            if attr.get("gene_type") in GENE_TYPES:
                genes.append({"chrom": f[0], "start": int(f[3]), "end": int(f[4]), "gene_id": attr.get("gene_id", "NA"),
                              "gene_name": attr.get("gene_name", attr.get("gene_id", "NA")), "gene_type": attr["gene_type"]})
    return genes


def read_indels(path):
    """Per chromosome: sorted (pos, is_2to5, sample, ref, alt); and the number of distinct samples in the table."""
    by, samples = collections.defaultdict(list), set()
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {c: head.index(c) for c in ("sample", "chrom", "pos", "ref", "alt", "vtype")}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            samples.add(f[ix["sample"]])
            vt, ref, alt = f[ix["vtype"]], f[ix["ref"]], f[ix["alt"]]
            if vt == "DEL" and alt == "-" and ACGT.match(ref):
                size = len(ref)
            elif vt == "INS" and ref == "-" and ACGT.match(alt):
                size = len(alt)
            else:
                continue
            by[f[ix["chrom"]]].append((int(f[ix["pos"]]), 2 <= size <= 5, f[ix["sample"]], ref, alt))
    for v in by.values():
        v.sort(key=lambda x: x[0])
    return by, len(samples)


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mutations", required=True, help="canonical cohort table (sample chrom pos ref alt vtype)")
    ap.add_argument("--gtf", required=True, help="GENCODE GTF (plain or .gz) with gene records")
    ap.add_argument("--elements", required=True, help="element catalogue, headerless BED (chrom start end id)")
    ap.add_argument("--consensus", required=True, help="consensus table: its element_id column names the elements written")
    ap.add_argument("--fdr", type=float, default=0.1)
    ap.add_argument("--genes-out", required=True)
    ap.add_argument("--elements-out", required=True)
    args = ap.parse_args()

    genes = read_genes(args.gtf)
    if not genes:
        sys.exit("INDELPROCESS: the GTF holds no gene record of type protein_coding or lncRNA")
    indels, n_patients = read_indels(args.mutations)
    pos = {c: [x[0] for x in v] for c, v in indels.items()}
    cum25 = {}
    for c, v in indels.items():
        acc, run = [0], 0
        for x in v:
            run += x[1]
            acc.append(run)
        cum25[c] = acc

    def count(chrom, lo, hi):
        """Indels and 2-5 base indels with lo <= pos <= hi (1-based, closed)."""
        p = pos.get(chrom)
        if not p:
            return 0, 0
        i, j = bisect.bisect_left(p, lo), bisect.bisect_right(p, hi)
        return j - i, cum25[chrom][j] - cum25[chrom][i]

    for g in genes:
        g["bp"] = g["end"] - g["start"] + 1
        g["n"], g["n25"] = count(g["chrom"], g["start"], g["end"])
    tot_n, tot_25, tot_bp = sum(g["n"] for g in genes), sum(g["n25"] for g in genes), sum(g["bp"] for g in genes)
    b = tot_25 / tot_n if tot_n else float("nan")
    r = tot_n / (tot_bp * n_patients) if tot_bp and n_patients else float("nan")
    with_indel = [g for g in genes if g["n"] > 0]
    for g in genes:
        g["p_rate"] = binom_sf(g["n"], g["bp"] * n_patients, r) if tot_n else 1.0
        g["p_share"] = binom_sf(g["n25"], g["n"], b) if g["n"] > 0 else None
    for g, q in zip(genes, bh([g["p_rate"] for g in genes])):
        g["q_rate"] = q
    for g, q in zip(with_indel, bh([g["p_share"] for g in with_indel])):
        g["q_share"] = q
    for g in genes:
        g.setdefault("q_share", None)
        g["flag"] = g["q_share"] is not None and g["q_share"] < args.fdr and g["q_rate"] < args.fdr
    flagged = [g for g in genes if g["flag"]]
    # largest rejected p-value of each test (0 when nothing is rejected): the leave-out test uses the same cut
    cut_rate = max([g["p_rate"] for g in genes if g["q_rate"] < args.fdr], default=0.0)
    cut_share = max([g["p_share"] for g in with_indel if g["q_share"] < args.fdr], default=0.0)

    with open(args.genes_out, "w") as out:
        cols = ["gene_id", "gene_name", "gene_type", "chrom", "start", "end", "gene_bp", "n_indels", "n_indels_2to5", "share_2to5",
                "cohort_share_2to5", "p_share", "q_share", "indels_per_mb_per_patient", "cohort_indels_per_mb_per_patient",
                "p_rate", "q_rate", "indel_process"]
        out.write("\t".join(cols) + "\n")
        for g in genes:
            rate = g["n"] / (g["bp"] * n_patients) * 1e6 if n_patients else float("nan")
            row = [g["gene_id"], g["gene_name"], g["gene_type"], g["chrom"], g["start"], g["end"], g["bp"], g["n"], g["n25"],
                   g["n25"] / g["n"] if g["n"] else None, b if tot_n else None, g["p_share"], g["q_share"], rate,
                   r * 1e6 if tot_n else None, g["p_rate"], g["q_rate"], "true" if g["flag"] else "false"]
            out.write("\t".join(fmt(v) for v in row) + "\n")

    # ---- elements of the consensus table ---------------------------------------------------------
    with open(args.consensus) as fh:
        ids = [row["element_id"] for row in csv.DictReader(fh, delimiter="\t")]
    wanted = set(ids)
    frags = collections.defaultdict(list)
    with open(args.elements) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4 and f[3] in wanted:
                frags[f[3]].append((f[0], int(f[1]), int(f[2])))
    # flagged genes per element (fragment overlap with the gene span), searched from the few flagged genes
    by_chrom = collections.defaultdict(list)
    for eid, fr in frags.items():
        for c, s, e in fr:
            by_chrom[c].append((s, e, eid))
    longest = {}
    for c, v in by_chrom.items():
        v.sort()
        longest[c] = max(e - s for s, e, _ in v)
    starts = {c: [x[0] for x in v] for c, v in by_chrom.items()}
    genes_of = collections.defaultdict(list)
    for g in flagged:
        v = by_chrom.get(g["chrom"], [])
        i = bisect.bisect_left(starts.get(g["chrom"], []), g["start"] - 1 - longest.get(g["chrom"], 0))
        while i < len(v) and v[i][0] < g["end"]:
            s, e, eid = v[i]
            if e >= g["start"] and g not in genes_of[eid]:          # BED [s, e) against the closed 1-based gene span
                genes_of[eid].append(g)
            i += 1

    with open(args.elements_out, "w") as out:
        cols = ["element_id", "n_indels", "n_indel_patients", "n_indel_sites", "max_patients_per_indel_site", "n_indels_2to5",
                "share_2to5", "cohort_share_2to5", "indel_process_genes", "indel_process_genes_without_element",
                "indel_process_genes_rate_without_element", "indel_process_status"]
        out.write("\t".join(cols) + "\n")
        n_status = collections.Counter()
        for eid in ids:
            rows = set()
            for c, s, e in frags.get(eid, ()):
                p = pos.get(c)
                if p:
                    for k in range(bisect.bisect_left(p, s + 1), bisect.bisect_right(p, e)):
                        rows.add((c,) + indels[c][k])
            sites = collections.defaultdict(set)
            for c, q, _, sample, ref, alt in rows:
                sites[(c, q, ref, alt)].add(sample)
            n, n25 = len(rows), sum(x[2] for x in rows)
            still, still_rate = [], []
            for g in genes_of.get(eid, ()):
                inside = [x for x in rows if x[0] == g["chrom"] and g["start"] <= x[1] <= g["end"]]
                bp_in = sum(max(0, min(e, g["end"]) - max(s, g["start"] - 1)) for c, s, e in frags[eid] if c == g["chrom"])
                n_out, n25_out = g["n"] - len(inside), g["n25"] - sum(x[2] for x in inside)
                p_rate = binom_sf(n_out, (g["bp"] - bp_in) * n_patients, r)
                p_share = binom_sf(n25_out, n_out, b) if n_out > 0 else 1.0
                if p_rate <= cut_rate:
                    still_rate.append(g["gene_name"])
                    if p_share <= cut_share:
                        still.append(g["gene_name"])
            names = [g["gene_name"] for g in genes_of.get(eid, ())]
            status = "flagged" if still else "flagged_only_with_element" if names else "not_flagged"
            n_status[status] += 1
            row = [eid, n, len({x[3] for x in rows}), len(sites), max((len(v) for v in sites.values()), default=0), n25,
                   n25 / n if n else None, b if tot_n else None, ",".join(names) or ".", ",".join(still) or ".",
                   ",".join(still_rate) or ".", status]
            out.write("\t".join(fmt(v) for v in row) + "\n")
    print(f"INDELPROCESS patients={n_patients} genes={len(genes)} indels_in_genes={tot_n} cohort_share_2to5={fmt(b)} "
          f"genes_flagged={len(flagged)} elements={len(ids)} " + " ".join(f"{k}={v}" for k, v in sorted(n_status.items())), file=sys.stderr)


if __name__ == "__main__":
    main()
