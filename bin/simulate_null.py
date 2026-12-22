#!/usr/bin/env python3
"""SIMULATENULL: a neutral copy of a cohort mutation table (in-house, D32).

Each SNV moves to a position drawn uniformly from the positions with the same trinucleotide
within +/- --window bases, in the same patient (the PCAWG Sanger null). Trinucleotides are
collapsed with their reverse complement (32 classes); when the drawn position carries the
reverse-complement context, REF and ALT are complemented, so the substitution class is kept.
The draw includes the original position. Non-SNV rows (MNVs, indels) are not carried into the
null table; SNVs whose REF differs from the FASTA, or whose context holds a non-ACGT base, are
dropped. All counts go to the log (stderr) and to --summary.

With --indels the INS and DEL rows ('-' notation, ACGT alleles) are moved as well, by the PCAWG Broad
design (Rheinbay et al. 2020, Supplementary Information section 6): a new position within
+/- --window bases, in the same patient, whose 5' and 3' neighbouring reference bases equal those of
the indel. A deletion of L bases starting at p has the neighbours p-1 and p+L; it keeps its length
and removes the reference bases at the new position. An insertion after the anchor base p has the
neighbours p and p+1; it keeps its inserted sequence. One rule is added to the published design: the
moved deletion must be left-aligned (its 5' neighbour differs from its last deleted base), as the
input deletions are; the rule is not applied to an input deletion that is itself not left-aligned
(an input insertion that is not left-aligned stays so; both are counted).
The draw is uniform over the candidate positions, the original one included. Indels are dropped when
the deletion's REF differs from the FASTA, or a neighbour is not ACGT or lies outside the contig.
Multi-base substitutions are still not carried.

Options added in task 1.6 (D70), all off by default (the table without them is unchanged):
  --exclude-gtf / --exclude-bed  the PCAWG Sanger step 1: before the move, SNVs inside the CDS features of
      a GTF (1-based, closed) or inside the rows of a BED (0-based, half-open) are removed
      (snvs_excluded_regions). The pipeline passes the run's GENCODE GTF and assets/null_exclude_regions.GRCh38.bed
      (TERT promoter, NEAT1, MALAT1). SNVs only.
  --min-distance N  the PCAWG Sanger step 3: a moved SNV whose new position is within N bases of its
      original one (the original position included) is dropped, not drawn again
      (snvs_dropped_near_original). SNVs only.
  --indel-model repeat  the Broad candidates restricted to the same repeat context. t = the number of
      consecutive copies of the indel's sequence S at the position (deletion: 1 + the copies following
      the deleted copy; insertion: the copies following the anchor base), in the classes 0, 1, ..., 10
      and 11 or more. A deletion in a repeat (t >= 2) keeps S and its class; a deletion with t = 1 keeps
      only its length (as Broad) and moves to a position whose deleted bases are not followed by a copy
      of themselves. An insertion keeps S (as Broad) and its class. An indel that has no candidate but
      its own position moves by the Broad rule instead (indels_broad_fallback_repeat for t >= 2,
      indels_broad_fallback_other otherwise).
The new summary metrics are written only when their option is on.

Deterministic: numpy PCG64 seeded with --seed; contigs in FASTA-index order, classes 0..31, SNVs
in table order within a class. Indels draw from a second generator (seed sequence [--seed, 1]), in
table order within a contig, so the SNV rows of the null table do not depend on --indels. Output
rows keep the input order of the rows that were moved; exact duplicates (same sample, position and
alleles) are written once.
"""
import argparse
import sys

import numpy as np
import pandas as pd

COMP = str.maketrans("ACGT", "TGCA")
LUT = np.full(256, 4, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    LUT[b] = i
    LUT[ord(chr(b).lower())] = i
# strand-collapsed trinucleotide classes: representative min(t, revcomp(t)) -> dense id 0..31
_T = np.arange(64)
_RC = 16 * (3 - _T % 4) + 4 * (3 - (_T // 4) % 4) + (3 - _T // 16)
_REPS = np.unique(np.minimum(_T, _RC))
DENSE = np.full(256, 255, dtype=np.uint8)
DENSE[_REPS] = np.arange(_REPS.size, dtype=np.uint8)


def read_fai(path):
    fai = []
    with open(path) as fh:
        for line in fh:
            name, length, offset, linebases, linewidth = line.split("\t")[:5]
            fai.append((name, int(length), int(offset), int(linebases), int(linewidth)))
    return fai


def read_contig(fasta, length, offset, linebases, linewidth):
    """Base codes 0-3 (A, C, G, T; 4 = other) of one contig, read through its .fai entry."""
    nlines = (length + linebases - 1) // linebases
    fasta.seek(offset)
    raw = fasta.read(nlines * linewidth)
    raw = raw + b"\n" * (nlines * linewidth - len(raw))
    seq = np.frombuffer(raw, dtype=np.uint8).reshape(nlines, linewidth)[:, :linebases].reshape(-1)[:length]
    return LUT[seq]


def context_classes(codes):
    """Class 0..31 of every position (255 where undefined) and whether its + strand context is the representative."""
    n = codes.size
    cls = np.full(n, 255, dtype=np.uint8)
    fwd = np.zeros(n, dtype=bool)
    if n < 3:
        return cls, fwd
    a, b, c = codes[:-2], codes[1:-1], codes[2:]
    ok = (a < 4) & (b < 4) & (c < 4)
    tri = (a << 4) + (b << 2) + c                                    # uint8; garbage where not ok
    rc = ((3 - c) << 4) + ((3 - b) << 2) + (3 - a)
    rep = np.minimum(tri, rc)
    del rc
    mid = DENSE[rep]
    mid[~ok] = 255
    cls[1:-1] = mid
    fwd[1:-1] = ok & (tri == rep)
    return cls, fwd


REPEAT_CLASS_MAX = 11      # repeat classes t = 0 .. 10 and 11 or more
REPEAT_COUNT_CAP = 30      # copies are counted up to this number


def copies_following(codes, starts, unit, cap=REPEAT_COUNT_CAP):
    """Number of consecutive copies of unit (base codes) that start at each of starts (int array)."""
    starts = np.asarray(starts, dtype=np.int64)
    L = unit.size
    k = np.zeros(starts.size, dtype=np.int64)
    active = np.ones(starts.size, dtype=bool)
    offs = np.arange(L, dtype=np.int64)
    for step in range(cap):
        idx = np.flatnonzero(active)
        if idx.size == 0:
            break
        first = starts[idx] + step * L
        inside = first + L <= codes.size
        ok = np.zeros(idx.size, dtype=bool)
        if inside.any():
            win = codes[first[inside, None] + offs[None, :]]
            ok[inside] = (win == unit[None, :]).all(axis=1)
        k[idx[ok]] += 1
        active[idx[~ok]] = False
    return k


def repeat_class(t):
    return np.minimum(t, REPEAT_CLASS_MAX)


def move_indels(sub, codes, window, rng, counts, model="broad"):
    """New (pos, ref, alt) of the indel rows of one contig (PCAWG Broad design, or Broad restricted to the
    same repeat context with model 'repeat'); None for a dropped row."""
    repeat = model == "repeat"
    n = codes.size
    draws = rng.random(len(sub))
    out = []
    for u, pos, ref, alt in zip(draws, sub["pos"].astype(np.int64).to_numpy(), sub["ref"], sub["alt"]):
        if alt == "-":                                   # deletion of the bases s .. s+L-1 (0-based)
            L, s = len(ref), int(pos) - 1
            if s < 1 or s + L > n - 1:
                counts["indel_context_undefined_dropped"] += 1
                out.append(None)
                continue
            if not np.array_equal(codes[s:s + L], LUT[np.frombuffer(ref.encode(), dtype=np.uint8)]):
                counts["indel_ref_mismatch_dropped"] += 1
                out.append(None)
                continue
            a, b = codes[s - 1], codes[s + L]
            if a > 3 or b > 3:
                counts["indel_context_undefined_dropped"] += 1
                out.append(None)
                continue
            lo, hi = max(1, s - window), min(n - L - 1, s + window)      # candidate starts lo .. hi
            ok = (codes[lo - 1:hi] == a) & (codes[lo + L:hi + L + 1] == b)
            if codes[s + L - 1] != a:
                ok &= codes[lo + L - 1:hi + L] != a                      # the moved deletion is left-aligned
            else:
                counts["indel_input_not_left_aligned"] += 1
            other = codes[lo:hi + L] > 3
            if other.any():                                              # no non-ACGT base may be deleted
                cs = np.concatenate(([0], np.cumsum(other)))
                ok &= (cs[L:L + ok.size] - cs[:ok.size]) == 0
            cand = lo + np.flatnonzero(ok)
            if repeat:
                unit = codes[s:s + L]
                t0 = repeat_class(1 + copies_following(codes, [s + L], unit))[0]
                if t0 >= 2:                                              # in a repeat: same sequence and copy number
                    rc = cand[(codes[cand[:, None] + np.arange(L)[None, :]] == unit[None, :]).all(axis=1)]
                    rc = rc[repeat_class(1 + copies_following(codes, rc + L, unit)) == t0]
                else:                                                    # not in a repeat: length only (Broad), no copy follows
                    nxt = cand[:, None] + L + np.arange(L)[None, :]
                    inside = (cand + 2 * L) <= n
                    follows = np.zeros(cand.size, dtype=bool)
                    follows[inside] = (codes[nxt[inside]] == codes[cand[inside, None] + np.arange(L)[None, :]]).all(axis=1)
                    rc = cand[~follows]
                if rc.size > 1:
                    cand = rc
                else:                                                    # only its own position: Broad candidates
                    counts["indels_broad_fallback_repeat" if t0 >= 2 else "indels_broad_fallback_other"] += 1
            q = int(cand[int(u * cand.size)])
            counts["indels_drawn_at_original"] += int(q == s)
            out.append((q + 1, "".join("ACGT"[k] for k in codes[q:q + L]), "-"))
        else:                                            # insertion between the bases s and s+1 (0-based)
            s = int(pos) - 1
            if s < 0 or s + 1 > n - 1 or codes[s] > 3 or codes[s + 1] > 3:
                counts["indel_context_undefined_dropped"] += 1
                out.append(None)
                continue
            if alt[-1] == "ACGT"[codes[s]]:
                counts["indel_input_not_left_aligned"] += 1              # stays so: anchor base and sequence are kept
            lo, hi = max(0, s - window), min(n - 2, s + window)          # candidate anchors lo .. hi
            cand = lo + np.flatnonzero((codes[lo:hi + 1] == codes[s]) & (codes[lo + 1:hi + 2] == codes[s + 1]))
            if repeat:                                                   # same number of copies after the anchor
                unit = LUT[np.frombuffer(alt.encode(), dtype=np.uint8)]
                t0 = repeat_class(copies_following(codes, [s + 1], unit))[0]
                rc = cand[repeat_class(copies_following(codes, cand + 1, unit)) == t0]
                if rc.size > 1:
                    cand = rc
                else:                                                    # only its own position: Broad candidates
                    counts["indels_broad_fallback_repeat" if t0 >= 2 else "indels_broad_fallback_other"] += 1
            q = int(cand[int(u * cand.size)])
            counts["indels_drawn_at_original"] += int(q == s)
            out.append((q + 1, "-", alt))
    return out


def read_regions(gtf, bed):
    """0-based half-open intervals per contig, merged: the CDS features of a GTF and the rows of a BED."""
    import gzip
    raw = {}
    if gtf:
        opener = gzip.open if gtf.endswith(".gz") else open
        with opener(gtf, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split("\t", 5)
                if len(f) > 4 and f[2] == "CDS":
                    raw.setdefault(f[0], []).append((int(f[3]) - 1, int(f[4])))
    if bed:
        opener = gzip.open if bed.endswith(".gz") else open
        with opener(bed, "rt") as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.split("\t")
                raw.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    merged = {}
    for chrom, iv in raw.items():
        iv.sort()
        out = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= out[-1][1]:
                out[-1][1] = max(out[-1][1], b)
            else:
                out.append([a, b])
        arr = np.array(out, dtype=np.int64)
        merged[chrom] = (arr[:, 0], arr[:, 1])
    return merged


def inside_regions(chrom, pos0, regions):
    """Whether each 0-based position lies inside the merged intervals of its contig."""
    if chrom not in regions:
        return np.zeros(pos0.size, dtype=bool)
    starts, ends = regions[chrom]
    k = np.searchsorted(starts, pos0, side="right") - 1
    return (k >= 0) & (pos0 < ends[np.clip(k, 0, None)])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mutations", required=True, help="canonical cohort table (sample chrom pos ref alt vtype)")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--window", type=int, default=50000)
    ap.add_argument("--callable-bed", help="restrict SNV origins and destinations to a validated BED0 intersection")
    ap.add_argument("--indels", action="store_true", help="also move INS and DEL rows (PCAWG Broad design)")
    ap.add_argument("--indel-model", choices=["broad", "repeat"], default="broad",
                    help="repeat: Broad candidates restricted to the same repeat context (needs --indels)")
    ap.add_argument("--min-distance", type=int, default=0,
                    help="drop a moved SNV within this many bases of its original position (PCAWG Sanger: 50; 0 = off)")
    ap.add_argument("--exclude-gtf", help="remove the SNVs inside the CDS features of this GTF before the move")
    ap.add_argument("--exclude-bed", help="remove the SNVs inside the rows of this BED before the move")
    ap.add_argument("--output", required=True)
    ap.add_argument("--summary", required=True)
    args = ap.parse_args()
    territory = None
    if args.callable_bed:
        # Validate every raw interval before merging can hide errors, even on unused contigs.
        from callable_regions import bed
        from pathlib import Path
        lengths = {c: range(n) for c, n, *_ in read_fai(args.fai)}
        mask = bed(Path(args.callable_bed), lengths).get(".", {})
        territory = {c: tuple(np.asarray(x, dtype=np.int64) for x in zip(*iv)) for c, iv in mask.items()}
    if territory is not None and args.indels:
        sys.exit("SIMULATENULL: --callable-bed only supports SNVs")
    if args.indel_model != "broad" and not args.indels:
        sys.exit("SIMULATENULL: --indel-model repeat needs --indels")
    if args.min_distance < 0:
        sys.exit("SIMULATENULL: --min-distance must be 0 or more")

    tab = pd.read_csv(args.mutations, sep="\t", dtype=str, keep_default_na=False)
    missing = {"sample", "chrom", "pos", "ref", "alt", "vtype"} - set(tab.columns)
    if missing:
        sys.exit(f"SIMULATENULL: table lacks {sorted(missing)}")
    n_in = len(tab)
    acgt = tab["ref"].isin(list("ACGT")) & tab["alt"].isin(list("ACGT")) & (tab["ref"] != tab["alt"])
    snv = tab.loc[acgt, ["sample", "chrom", "pos", "ref", "alt"]].copy()
    snv["pos0"] = snv["pos"].astype(np.int64) - 1
    snv["order"] = np.flatnonzero(acgt.to_numpy())
    counts = {"rows_in": n_in, "snvs_in": len(snv), "non_snv_not_carried": n_in - len(snv),
              "ref_mismatch_dropped": 0, "context_undefined_dropped": 0, "contig_absent_dropped": 0}
    indel = tab.iloc[0:0]
    icounts = {}
    if args.indels:
        acgt_seq = r"^[ACGT]+$"
        is_del = (tab["vtype"] == "DEL") & (tab["alt"] == "-") & tab["ref"].str.match(acgt_seq)
        is_ins = (tab["vtype"] == "INS") & (tab["ref"] == "-") & tab["alt"].str.match(acgt_seq)
        indel = tab.loc[is_del | is_ins, ["sample", "chrom", "pos", "ref", "alt", "vtype"]].copy()
        indel["order"] = np.flatnonzero((is_del | is_ins).to_numpy())
        counts["non_snv_not_carried"] = n_in - len(snv) - len(indel)
        icounts = {"indels_in": len(indel), "indel_contig_absent_dropped": 0, "indel_ref_mismatch_dropped": 0,
                   "indel_context_undefined_dropped": 0, "indel_input_not_left_aligned": 0, "indels_drawn_at_original": 0}

    rng = np.random.Generator(np.random.PCG64(args.seed))
    rng_indel = np.random.Generator(np.random.PCG64([args.seed, 1]))
    fai = read_fai(args.fai)
    known = {f[0] for f in fai}
    counts["contig_absent_dropped"] = int((~snv["chrom"].isin(known)).sum())
    if territory is not None and counts["contig_absent_dropped"]:
        sys.exit("SIMULATENULL: unknown callable SNV contig")
    if args.indels:
        icounts["indel_contig_absent_dropped"] = int((~indel["chrom"].isin(known)).sum())
        if args.indel_model == "repeat":
            icounts["indels_broad_fallback_repeat"] = 0
            icounts["indels_broad_fallback_other"] = 0
    regions = read_regions(args.exclude_gtf, args.exclude_bed) if (args.exclude_gtf or args.exclude_bed) else None
    if regions is not None:
        counts["snvs_excluded_regions"] = 0
    if args.min_distance > 0:
        counts["snvs_dropped_near_original"] = 0
    parts = []
    iparts = []
    with open(args.fasta, "rb") as fasta:
        for name, length, offset, linebases, linewidth in fai:
            sub = snv[snv["chrom"] == name]
            isub = indel[indel["chrom"] == name]
            if sub.empty and isub.empty:
                continue
            codes = read_contig(fasta, length, offset, linebases, linewidth)
            if not isub.empty:
                new = move_indels(isub, codes, args.window, rng_indel, icounts, args.indel_model)
                kept = [k for k, v in enumerate(new) if v is not None]
                imoved = isub.iloc[kept][["sample", "chrom", "vtype", "order"]].copy()
                imoved["pos"] = [new[k][0] for k in kept]
                imoved["ref"] = [new[k][1] for k in kept]
                imoved["alt"] = [new[k][2] for k in kept]
                iparts.append(imoved)
            if sub.empty:
                del codes
                continue
            cls, fwd = context_classes(codes)
            pos0 = sub["pos0"].to_numpy()
            if territory is not None:
                if not inside_regions(name, pos0, territory).all():
                    sys.exit("SIMULATENULL: SNV outside callable territory")
                allowed = np.zeros(length, dtype=bool)
                for start, end in zip(*territory[name]):
                    if start < 0 or end > length or end <= start:
                        sys.exit("SIMULATENULL: invalid callable interval")
                    allowed[start:end] = True
                cls[~allowed] = 255
            inside = (pos0 >= 0) & (pos0 < length)
            p = np.clip(pos0, 0, length - 1)
            ref_code = LUT[np.frombuffer("".join(sub["ref"]).encode(), dtype=np.uint8)]
            ok_ref = inside & (codes[p] == ref_code)
            counts["ref_mismatch_dropped"] += int((~ok_ref).sum())
            mcls = np.where(ok_ref, cls[p], 255)
            counts["context_undefined_dropped"] += int((ok_ref & (mcls == 255)).sum())
            if regions is not None:                                      # PCAWG Sanger step 1 (--exclude-gtf, --exclude-bed)
                excl = (mcls != 255) & inside_regions(name, pos0, regions)
                counts["snvs_excluded_regions"] += int(excl.sum())
                mcls = np.where(excl, 255, mcls)
            new_pos = np.full(pos0.size, -1, dtype=np.int64)
            flip = np.zeros(pos0.size, dtype=bool)
            for k in range(32):
                sel = np.flatnonzero(mcls == k)
                if sel.size == 0:
                    continue
                cand = np.flatnonzero(cls == k)
                lo = np.searchsorted(cand, pos0[sel] - args.window, side="left")
                hi = np.searchsorted(cand, pos0[sel] + args.window, side="right")
                pick = cand[lo + np.floor(rng.random(sel.size) * (hi - lo)).astype(np.int64)]
                new_pos[sel] = pick
                flip[sel] = fwd[pos0[sel]] != fwd[pick]
            if args.min_distance > 0:                                    # PCAWG Sanger step 3 (--min-distance)
                near = (new_pos >= 0) & (np.abs(new_pos - pos0) <= args.min_distance)
                counts["snvs_dropped_near_original"] += int(near.sum())
                new_pos[near] = -1
            keep = new_pos >= 0
            moved = sub.loc[keep, ["sample", "chrom", "ref", "alt", "order"]].copy()
            moved["pos"] = new_pos[keep] + 1
            fl = flip[keep]
            moved.loc[fl, "ref"] = moved.loc[fl, "ref"].str.translate(COMP)
            moved.loc[fl, "alt"] = moved.loc[fl, "alt"].str.translate(COMP)
            parts.append(moved)
            del codes, cls, fwd

    out = pd.concat(parts) if parts else pd.DataFrame(columns=["sample", "chrom", "ref", "alt", "order", "pos"])
    out = out.sort_values("order", kind="stable")
    n_moved = len(out)
    out = out.drop_duplicates(subset=["sample", "chrom", "pos", "ref", "alt"], keep="first")
    out["vtype"] = "SNP"
    counts["duplicates_collapsed"] = n_moved - len(out)
    counts["snvs_out"] = len(out)
    if args.indels:
        cols = ["sample", "chrom", "ref", "alt", "order", "pos", "vtype"]
        iout = pd.concat(iparts) if iparts else pd.DataFrame(columns=cols)
        iout = iout.sort_values("order", kind="stable")
        n_imoved = len(iout)
        iout = iout.drop_duplicates(subset=["sample", "chrom", "pos", "ref", "alt"], keep="first")
        icounts["indel_duplicates_collapsed"] = n_imoved - len(iout)
        icounts["indels_out"] = len(iout)
        counts.update(icounts)
        out = pd.concat([out[cols], iout[cols]]).sort_values("order", kind="stable")
    out[["sample", "chrom", "pos", "ref", "alt", "vtype"]].to_csv(args.output, sep="\t", index=False)
    with open(args.summary, "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in counts.items():
            fh.write(f"{k}\t{v}\n")
    print("SIMULATENULL " + " ".join(f"{k}={v}" for k, v in counts.items()), file=sys.stderr)


if __name__ == "__main__":
    main()
