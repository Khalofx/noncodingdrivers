#!/usr/bin/env python3
"""SBS96_MATRIX: per-sample SBS96 counts of a cohort mutation table, read on the pipeline's FASTA.

SigProfilerMatrixGenerator builds its matrices only on its own registered, checksum-verified copy
of GRCh38, so the pipeline counts the SBS96 matrix itself on the reference every other step uses
and passes the matrix to SigProfiler. The rules are those of SigProfilerMatrixGenerator 1.6.0,
each checked against its output (docs/validation.md):

- single-base substitutions only: REF and ALT are each one of A, C, G and T, and differ;
- an exact duplicate row (same sample, chromosome, position, REF and ALT) is counted once;
- an SNV is skipped when REF differs from the FASTA base, when any base from position - 2 to
  position + 2 is not A, C, G or T (MatrixGenerator reads that five-base window for its SBS1536
  context), or when the window leaves the contig; a contig missing from the FASTA is skipped;
- an SNV next to another SNV of the same sample is counted (MatrixGenerator also reports the
  pair as a doublet; doublets are not counted here);
- the class is the pyrimidine-centred trinucleotide (REF A or G: reverse complement).

Outputs: <prefix>.SBS96.tsv, MutationType then one column per sample with a counted SNV, samples
sorted, the 96 rows in MatrixGenerator's order; <prefix>.sbs96_mutations.tsv, every counted SNV
with its MutationType (input order); --summary, the counts of every rule.
"""
import argparse
import sys

import numpy as np
import pandas as pd

BASES = "ACGT"
LUT = np.full(256, 4, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    LUT[b] = i
    LUT[ord(chr(b).lower())] = i
TYPES = sorted(f"{a}[{r}>{m}]{b}" for r in "CT" for m in BASES if m != r for a in BASES for b in BASES)


def read_fai(path):
    fai = {}
    with open(path) as fh:
        for line in fh:
            name, length, offset, linebases, linewidth = line.split("\t")[:5]
            fai[name] = (int(length), int(offset), int(linebases), int(linewidth))
    return fai


def read_contig(fasta, length, offset, linebases, linewidth):
    """Base codes 0-3 (A, C, G, T; 4 = any other) of one contig, read through its .fai entry."""
    nlines = (length + linebases - 1) // linebases
    fasta.seek(offset)
    raw = fasta.read(nlines * linewidth)
    raw = raw + b"\n" * (nlines * linewidth - len(raw))
    seq = np.frombuffer(raw, dtype=np.uint8).reshape(nlines, linewidth)[:, :linebases].reshape(-1)[:length]
    return LUT[seq]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mutations", required=True, help="cohort mutation table (sample, chrom, pos, ref, alt)")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--summary", required=True)
    args = ap.parse_args()

    t = pd.read_csv(args.mutations, sep="\t", dtype=str, keep_default_na=False)
    n_in = len(t)
    t["ref"] = t["ref"].str.upper()
    t["alt"] = t["alt"].str.upper()
    snv = t["ref"].isin(list(BASES)) & t["alt"].isin(list(BASES)) & (t["ref"] != t["alt"])
    t = t.loc[snv, ["sample", "chrom", "pos", "ref", "alt"]].copy()
    n_snv = len(t)
    dup = t.duplicated(["sample", "chrom", "pos", "ref", "alt"], keep="first")
    t = t.loc[~dup].copy()
    t["pos"] = t["pos"].astype(np.int64)
    t["MutationType"] = ""

    fai = read_fai(args.fai)
    skipped = {"contig_not_in_fasta": 0, "window_outside_contig": 0, "ref_mismatch": 0, "window_not_acgt": 0}
    comp = np.array([3, 2, 1, 0], dtype=np.uint8)
    with open(args.fasta, "rb") as fasta:
        for chrom, idx in t.groupby("chrom", sort=False).groups.items():
            if chrom not in fai:
                skipped["contig_not_in_fasta"] += len(idx)
                continue
            length = fai[chrom][0]
            codes = read_contig(fasta, *fai[chrom])
            sub = t.loc[idx]
            p0 = sub["pos"].to_numpy() - 1                                   # 0-based position
            inside = (p0 - 2 >= 0) & (p0 + 2 < length)
            skipped["window_outside_contig"] += int((~inside).sum())
            p0, sub = p0[inside], sub.loc[inside]
            win = np.stack([codes[p0 + k] for k in (-2, -1, 0, 1, 2)], axis=1)
            ref = LUT[np.frombuffer(sub["ref"].str.cat().encode(), dtype=np.uint8)]
            alt = LUT[np.frombuffer(sub["alt"].str.cat().encode(), dtype=np.uint8)]
            mismatch = win[:, 2] != ref                                       # includes a non-ACGT FASTA base
            skipped["ref_mismatch"] += int(mismatch.sum())
            not_acgt = ~mismatch & (win >= 4).any(axis=1)
            skipped["window_not_acgt"] += int(not_acgt.sum())
            keep = ~mismatch & ~not_acgt
            w, r, a = win[keep], ref[keep], alt[keep]
            purine = (r == 0) | (r == 2)                                      # A or G: reverse complement
            five, three = w[:, 1].copy(), w[:, 3].copy()
            five[purine], three[purine] = comp[w[purine, 3]], comp[w[purine, 1]]
            r = np.where(purine, comp[r], r)
            a = np.where(purine, comp[a], a)
            b = np.array(list(BASES))
            t.loc[sub.index[keep], "MutationType"] = [f"{x}[{y}>{z}]{v}" for x, y, z, v in zip(b[five], b[r], b[a], b[three])]

    counted = t[t["MutationType"] != ""]
    m = pd.crosstab(pd.Categorical(counted["MutationType"], categories=TYPES), counted["sample"], dropna=False)
    m = m.reindex(index=TYPES, fill_value=0)
    m = m.reindex(columns=sorted(m.columns))
    m.index.name = "MutationType"
    m.to_csv(f"{args.prefix}.SBS96.tsv", sep="\t")
    counted[["sample", "chrom", "pos", "ref", "alt", "MutationType"]].to_csv(f"{args.prefix}.sbs96_mutations.tsv", sep="\t", index=False)

    summary = {"rows_in": n_in, "snvs_in": n_snv, "non_snv_rows": n_in - n_snv, "exact_duplicates": int(dup.sum())}
    summary.update(skipped)
    summary.update({"snvs_counted": len(counted), "samples": m.shape[1]})
    pd.Series(summary, name="value").rename_axis("metric").to_csv(args.summary, sep="\t")
    for k, v in summary.items():
        print(f"{k}\t{v}", file=sys.stderr)
    if len(counted) == 0:
        sys.exit("SBS96_MATRIX: no SNV could be counted (check that the table and the FASTA are both GRCh38 with chr names)")


if __name__ == "__main__":
    main()
