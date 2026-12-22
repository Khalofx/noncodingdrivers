#!/usr/bin/env python3
"""Build an isolated, subtractive GRCh38 strict-v1 derivative. BED coordinates throughout."""

import argparse
import bisect
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
PRIMARY = AUTOSOMES + ("chrX", "chrY")
CODING = {"CDS", "start_codon", "stop_codon"}
VERSION = "strict-grch38-v1"


def require(value, reason):
    if not value:
        raise ValueError(reason)


def digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def merge(values):
    result = []
    for start, end in sorted(values):
        require(0 <= start < end, "invalid interval")
        if result and result[-1][1] >= start:
            result[-1] = result[-1][0], max(result[-1][1], end)
        else:
            result.append((start, end))
    return result


def subtract(start, end, union):
    i = max(0, bisect.bisect_right(union, (start, float("inf"))) - 1)
    while i < len(union) and union[i][0] < end:
        a, b = union[i]
        if a > start:
            yield start, a
        start = max(start, b)
        i += 1
    if start < end:
        yield start, end


def features(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            c, _, kind, a, b, _, strand, _, attrs = line.rstrip("\n").split("\t")
            c = c if c.startswith("chr") else "chr" + c
            if c in PRIMARY:
                require(1 <= int(a) <= int(b), "invalid GTF/GFF coordinates")
                yield c, int(a) - 1, int(b), strand, kind, attrs


def annotations(gtf, trna, mirbase, regulatory):
    parents = defaultdict(set)
    intervals = defaultdict(list)
    counts = Counter()
    for source, path, kind in [("GENCODE", gtf, "gene"), ("tRNA", trna, "tRNA")]:
        for c, a, b, strand, feature, text in features(path):
            if feature in CODING and source == "GENCODE":
                require(strand in {"+", "-"}, "unstranded coding feature")
                counts[feature + strand] += 1
                intervals[c].append((a, b))
            if feature != kind:
                continue
            data = dict(re.findall(r'(\w+) "([^"]*)"', text))
            if data.get("gene_type") == "Pseudo_tRNA":
                continue
            key = re.sub(r"[^A-Za-z0-9._-]", "_", data["gene_id"])
            parents[key].add((c, a, b, strand, source, data["gene_id"]))
    for c, a, b, strand, _, text in features(regulatory):
        name = dict(field.split("=", 1) for field in text.split(";") if "=" in field)["ID"]
        parents[name.replace(":", "_")].add((c, a, b, strand, "RB110", name))
    precursors = defaultdict(set)
    mature = []
    for c, a, b, strand, feature, text in features(mirbase):
        data = dict(field.split("=", 1) for field in text.split(";") if "=" in field)
        if feature == "miRNA_primary_transcript":
            precursors[data["ID"]].add((c, a, b, strand))
        elif feature == "miRNA":
            mature.append((c, a, b, strand, data))
    for c, a, b, strand, data in mature:
        parent = data.get("Derives_from", "")
        key = data.get("Alias", data["ID"])
        valid = [x for x in precursors[parent] if x[0] == c and x[3] == strand and x[1] <= a and b <= x[2]]
        # Retain even unresolved source records so a competing assignment cannot win silently.
        source = "miRBase" if len(valid) == 1 else "unresolved"
        parents[key].add((c, a, b, strand, source, parent))
    return parents, {c: merge(v) for c, v in intervals.items()}, counts


def resolve(name, cls, c, a, b, parents):
    key = name.rsplit("__", 1)[-1]
    choices = parents.get(key, ())
    flank = 200 if cls in {"promCore", "lncrnaPromCore"} else 0
    hits = [x for x in choices if x[0] == c and x[1] - flank <= a and b <= x[2] + flank]
    if len(hits) != 1 or hits[0][4] == "unresolved":
        return "", "unresolved", "."
    _, left, right, strand, source, accession = hits[0]
    parent = f"{source}:{accession}:{c}:{left}-{right}:{strand}"
    new = name
    if len(choices) > 1:
        suffix = {"+": "p", "-": "m", ".": "u"}[strand]
        anchor = re.sub("[^A-Za-z0-9_.-]", "_", accession)
        new = f"{name}__{anchor}__{c}_{left}_{right}_{suffix}"
    require(re.fullmatch("[A-Za-z0-9][A-Za-z0-9_.-]*", new), "invalid ID")
    return new, parent, strand


def bp(intervals):
    return sum(b - a for a, b in intervals)


def build(args):
    out = args.out
    out.mkdir(exist_ok=False)
    paths = {k: v for k, v in vars(args).items() if k != "out"}
    inputs = {k: [v.name, digest(v)] for k, v in paths.items()}
    parents, coding, counts = annotations(args.gtf, args.trna, args.mirbase, args.regulatory)
    require(all(counts[k + s] for k in CODING for s in "+-"), "incomplete coding annotations")
    lengths = {f[0]: int(f[1]) for f in map(str.split, args.fai.read_text().splitlines())}
    with (out / "coding.bed").open("w") as mask:
        for c in AUTOSOMES:
            require(c in coding and coding[c][-1][1] <= lengths[c], "missing or invalid mask")
            for a, b in coding[c]:
                print(c, a, b, sep="\t", file=mask)
    classes = {}
    with args.classes.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = row["element_id"]
            require(key not in classes, "duplicate class key")
            classes[key] = row["element_class"]
    rows = defaultdict(list)
    with args.catalogue.open() as stream:
        for line in stream:
            c, a, b, key = line.split()
            require(c in PRIMARY and 0 <= int(a) < int(b) <= lengths[c], "bad fragment")
            rows[c].append((int(a), int(b), key))
    seen = {}
    ids = {}
    old_states = defaultdict(set)
    split = defaultdict(set)
    class_totals = defaultdict(Counter)
    chrom_totals = defaultdict(Counter)
    with (
        (out / "elements.bed").open("w") as bed,
        (out / "crosswalk.tsv").open("w") as ledger,
        (out / "eligible_before_mask.bed").open("w") as before,
    ):
        print(
            "old_id\tnew_id\tclass\tparent\tstrand\tchrom\tstart0\tend0\tstatus\tcoding_bp\tretained_bp\tresiduals",
            file=ledger,
        )
        for c in PRIMARY:
            output = []
            physical = chrom_totals[c]
            physical["input_union"] = bp(merge((a, b) for a, b, _ in rows[c]))
            for a, b, key in sorted(rows[c]):
                cls = classes[key]
                new, parent, strand = resolve(key, cls, c, a, b, parents)
                require(seen.get((key, c), 0) <= a, "overlapping input fragments")
                seen[key, c] = b
                parts = []
                coding_bp = 0
                if c not in AUTOSOMES:
                    state = "nonautosome"
                elif not new:
                    state = "quarantine"
                else:
                    print(c, a, b, new, sep="\t", file=before)
                    parts = list(subtract(a, b, coding[c]))
                    coding_bp = b - a - bp(parts)
                    state = "removed" if not parts else "trimmed" if coding_bp else "unchanged"
                    split[key].add(new)
                    if parts:
                        require(ids.setdefault(new, (key, cls, parent)) == (key, cls, parent), "ID collision")
                        output.extend((x, y, new) for x, y in parts)
                old_states[key].add(state)
                print(
                    key,
                    new if parts else ".",
                    cls,
                    parent,
                    strand,
                    c,
                    a,
                    b,
                    state,
                    coding_bp,
                    bp(parts),
                    ",".join(f"{x}-{y}" for x, y in parts) or ".",
                    sep="\t",
                    file=ledger,
                )
                tally = dict(
                    input_rows=1,
                    input_bp=b - a,
                    coding_bp=coding_bp,
                    retained_bp=bp(parts),
                    output_rows=len(parts),
                    split_rows=int(len(parts) > 1),
                    nonautosome_bp=(b - a if state == "nonautosome" else 0),
                    quarantine_bp=(b - a if state == "quarantine" else 0),
                )
                for dest in (class_totals[cls], physical):
                    dest.update(tally)
                    dest[state + "_rows"] += 1
            physical["output_union"] = bp(merge((x, y) for x, y, _ in output))
            for a, b, key in sorted(output):
                print(c, a, b, key, sep="\t", file=bed)
    require(old_states.keys() == classes.keys(), "catalogue/class mismatch")
    for name, states in old_states.items():
        values = class_totals[classes[name]]
        values["old_ids"] += 1
        values["lost_ids"] += int(not states.intersection({"trimmed", "unchanged"}))
        values["multi_locus_ids_before_mask"] += int(len(split[name]) > 1)
    with (out / "classes.tsv").open("w") as stream:
        print("element_id\telement_class", file=stream)
        for name, (old, cls, _) in sorted(ids.items()):
            class_totals[cls]["new_ids"] += 1
            class_totals[cls]["renamed_ids"] += int(name != old)
            print(name, cls, sep="\t", file=stream)
    for values in [*class_totals.values(), *chrom_totals.values()]:
        require(
            values["input_bp"]
            == sum(values[k] for k in ("coding_bp", "nonautosome_bp", "quarantine_bp", "retained_bp")),
            "base imbalance",
        )
    report = dict(
        version=VERSION,
        inputs=inputs,
        recipe=digest(Path(__file__)),
        coding_features=counts,
        coding_union=sum(bp(coding[c]) for c in AUTOSOMES),
        by_class=class_totals,
        by_chromosome=chrom_totals,
        outputs={p.name: digest(p) for p in sorted(out.iterdir())},
    )
    (out / "manifest.json").write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("catalogue", "classes", "gtf", "trna", "mirbase", "regulatory", "fai", "out"):
        parser.add_argument("--" + field, type=Path, required=True)
    build(parser.parse_args())
