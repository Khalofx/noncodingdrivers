#!/usr/bin/env python3
"""Reviewed-region concordance on actual tested BED fragments. All coordinates are BED0 except SNVs."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from pathlib import Path

XML_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
TABLE5_SHEET = "xl/worksheets/sheet5.xml"


def read_table5(workbook, tissue):
    """Read one tissue from Supplementary Table 5 without an Excel dependency."""
    with zipfile.ZipFile(workbook) as archive:
        strings = []
        root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
        for item in root.findall(XML_NS + "si"):
            strings.append("".join(node.text or "" for node in item.iter(XML_NS + "t")))

        sheet = ET.fromstring(archive.read(TABLE5_SHEET))
        matrix = []
        for row in sheet.iter(XML_NS + "row"):
            values = {}
            for cell in row.findall(XML_NS + "c"):
                column = re.match(r"[A-Z]+", cell.attrib["r"]).group(0)
                value_node = cell.find(XML_NS + "v")
                value = "" if value_node is None else (value_node.text or "")
                if cell.attrib.get("t") == "s" and value:
                    value = strings[int(value)]
                values[column] = value
            matrix.append(values)

    if not matrix:
        return []
    headers = matrix[0]
    rows = []
    for values in matrix[1:]:
        record = {header: values.get(column, "") for column, header in headers.items()}
        if record.get("tissue") == tissue:
            rows.append(record)
    return rows


def bed12_blocks(fields):
    """Return the true BED12 blocks as zero-based, half-open intervals."""
    chrom, start, end = fields[0], int(fields[1]), int(fields[2])
    if len(fields) < 12:
        return [(chrom, start, end)]
    count = int(fields[9])
    sizes = [int(value) for value in fields[10].rstrip(",").split(",") if value]
    offsets = [int(value) for value in fields[11].rstrip(",").split(",") if value]
    if count != len(sizes) or count != len(offsets):
        raise ValueError(f"invalid BED12 block columns for {fields[3]}")
    return [(chrom, start + offset, start + offset + size) for size, offset in zip(sizes, offsets)]


def union(blocks):
    result = []
    for c, a, b in sorted(blocks):
        if not 0 <= a < b:
            raise ValueError("invalid BED interval")
        if result and result[-1][0] == c and a <= result[-1][2]:
            result[-1] = c, result[-1][1], max(result[-1][2], b)
        else:
            result.append((c, a, b))
    return result


def read_elements(path, keep=None):
    opener = gzip.open if str(path).endswith(".gz") else open
    elements = defaultdict(list)
    with opener(path, "rt") as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or not f[3]:
                raise ValueError("BED4 or BED12 required")
            if keep is not None and f[3] not in keep:
                continue
            blocks = bed12_blocks(f)
            if not blocks or any(not int(f[1]) <= a < b <= int(f[2]) for _, a, b in blocks):
                raise ValueError("block outside span")
            elements[f[3]].extend(blocks)
    return {key: union(value) for key, value in elements.items()}


class Chain:
    """Index both directions of one UCSC chain. Reject competing alignments in either direction."""

    width = 32768

    def __init__(self, path):
        self.index = defaultdict(list)
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as stream:
            active = False
            for line in stream:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.split()
                if f[0] == "chain":
                    if active or f[4] != "+" or f[9] not in {"+", "-"}:
                        raise ValueError("invalid chain")
                    src, dst, strand, key = f[2], f[7], f[9], f[12]
                    p, q, n = int(f[5]), int(f[10]), int(f[8])
                    end, last = int(f[6]), int(f[11])
                    active = True
                    continue
                if not active or len(f) not in (1, 3):
                    raise ValueError("malformed chain")
                size = int(f[0])
                b = q if strand == "+" else n - q - size
                if size <= 0 or b < 0 or q + size > n:
                    raise ValueError("invalid block")
                for rev, c, a, t, h in [(False, src, p, dst, b), (True, dst, b, src, p)]:
                    for i in range(a // self.width, (a + size - 1) // self.width + 1):
                        self.index[rev, c, i].append((a, a + size, t, h, strand, key))
                p += size
                q += size
                if len(f) == 3:
                    p += int(f[1])
                    q += int(f[2])
                else:
                    if p != end or q != last:
                        raise ValueError("truncated alignment")
                    active = False
            if active:
                raise ValueError("truncated chain")

    def point(self, c, p, rev=False):
        hits = []
        for a, b, t, h, s, k in self.index.get((rev, c, p // self.width), ()):
            if a <= p < b:
                hits.append((t, h + (p - a if s == "+" else b - 1 - p), s, k))
        return hits

    def convert_coordinate(self, c, p):
        hits = self.point(c, p)
        if len(hits) != 1:
            return []
        t, x, s, k = hits[0]
        return hits if self.point(t, x, True) == [(c, p, s, k)] else []


def lift_blocks(blocks, lifter):
    """Map every covered base of small reviewed targets, preserving discontinuities."""
    mapped = []
    chain = None
    for c, a, b in union(blocks):
        for p in range(a, b):
            hits = lifter.convert_coordinate(c, p)
            if len(hits) != 1:
                return [], "unmapped_or_ambiguous"
            t, x, s, k = hits[0]
            if not re.fullmatch(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)", t):
                return [], "nonprimary"
            if chain is not None and chain != (c, t, s, k):
                return [], "split_mapping"
            chain = (c, t, s, k)
            mapped.append((t, x, x + 1))
    result = union(mapped)
    if sum(b - a for _, a, b in result) != len(mapped) or not result:
        return [], "empty_or_collision"
    return result, "lifted"


def lift_snv(lifter, chrom, pos1, ref, alt, source_base, target_base):
    if ref == alt or ref not in set("ACGT") or alt not in set("ACGT") or source_base(chrom, pos1) != ref:
        raise ValueError("invalid source allele")
    hits = lifter.convert_coordinate(chrom, pos1 - 1)
    if len(hits) != 1:
        raise ValueError("unresolved allele")
    t, p, s, _ = hits[0]
    if s == "-":
        complement = str.maketrans("ACGT", "TGCA")
        ref, alt = ref.translate(complement), alt.translate(complement)
    if target_base(t, p + 1) != ref:
        raise ValueError("target REF mismatch")
    return t, p + 1, ref, alt


def intervals_text(intervals):
    return ";".join(f"{chrom}:{start}-{end}" for chrom, start, end in intervals)


def overlaps(left, right):
    return left[0] == right[0] and left[1] < right[2] and right[1] < left[2]


def truth(value):
    return str(value).strip().lower() in {"1", "true", "t", "yes"}


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def read_tsv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def published_status(row):
    post_q = number(row.get("Post-filter q-value"))
    final_pass = truth(row.get("Final filter judgement"))
    if not final_pass:
        return "filtered"
    if post_q is not None and post_q < 0.1:
        return "retained_significant"
    return "retained_not_significant"


def footprint(blocks):
    return sum(b - a for _, a, b in blocks)


def overlap_bases(left, right):
    return sum(min(b, y) - max(a, x) for c, a, b in left for t, x, y in right if c == t and a < y and x < b)


def edge(target, blocks, key, parts, cls):
    shared = overlap_bases(blocks, parts)
    if not shared:
        return None
    x, y = footprint(blocks), footprint(parts)
    gene = re.search(r"(?:^|__)(ENSG\d+)(?:\.\d+)?(?:__|$)", key)
    stable = target["stable_id"]
    same = bool(stable and gene and gene[1] == stable) or key in target.get("reviewed_ids", "").split(";")
    if cls != target["element_class"]:
        reason = "class"
    elif not same:
        reason = "unverified_parent"
    elif shared * 2 < max(x, y):
        reason = "coverage"
    elif cls in {"promCore", "lncrnaPromCore"} and not any(
        c == t and u <= pos < v for c, pos in target.get("anchors", []) for t, u, v in parts
    ):
        reason = "promoter_anchor"
    else:
        reason = "eligible"
    return dict(
        element_id=key,
        intersection_bp=shared,
        target_fraction=shared / x,
        tested_fraction=shared / y,
        jaccard=shared / (x + y - shared),
        reason=reason,
        blocks=parts,
    )


def assign(edges):
    """Maximum cardinality via augmenting paths, deterministic traversal independent of scores."""
    owner = {}

    def visit(target, seen):
        for item in sorted(edges[target], key=lambda r: (-r["jaccard"], r["element_id"])):
            key = item["element_id"]
            if item["reason"] != "eligible" or key in seen:
                continue
            seen.add(key)
            if key not in owner or visit(owner[key], seen):
                owner[key] = target
                return True
        return False

    for target in sorted(edges):
        visit(target, set())
    return {t: k for k, t in owner.items()}


def translate(targets, source, lifter):
    result = {}
    for r in targets:
        key = r["published_id"]
        if key in result:
            raise ValueError("duplicate reviewed target in cohort")
        original = source.get(key, [])
        blocks, status = lift_blocks(original, lifter) if original else ([], "missing_source")
        anchors = []
        if blocks and r["element_class"] in {"promCore", "lncrnaPromCore"}:
            # The span is used only to locate a centre. It never supplies tested bases.
            c = original[0][0]
            midpoint = (original[0][1] + original[-1][2]) // 2
            if any(a <= midpoint < b for _, a, b in original):
                anchors.append(lifter.convert_coordinate(c, midpoint)[0][:2])
            for pos in r.get("tss0", "").split(";"):
                if pos:
                    chrom, base = pos.split(":")
                    if any(chrom == t and a <= int(base) < b for t, a, b in blocks):
                        anchors.append((chrom, int(base)))
        result[key] = dict(r, blocks=blocks, coordinate_status=status, anchors=anchors)
    return result


def near_targets(path, targets):
    """Read whole fragment unions for IDs with any relevant fragment, including distant blocks."""
    wanted = set()
    bins = defaultdict(list)
    for target in targets:
        for c, a, b in target["blocks"]:
            for i in range(a // 65536, (b - 1) // 65536 + 1):
                bins[c, i].append((a, b))
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as stream:
        for line in stream:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            c, a, b, key, *_ = line.rstrip().split("\t")
            a, b = int(a), int(b)
            if not 0 <= a < b:
                raise ValueError("invalid tested fragment")
            if any(
                x < b and a < y
                for i in range(a // 65536, (b - 1) // 65536 + 1)
                for x, y in bins.get((c, i), ())
            ):
                wanted.add(key)
    return read_elements(path, wanted)


def geometry(targets, tested, classes):
    edges = defaultdict(list)
    for key, t in targets.items():
        for name, parts in sorted(tested.items()):
            item = edge(t, t["blocks"], name, parts, classes[name])
            if item:
                edges[key].append(item)
    selected = assign(edges)
    return {key: dict(t, edges=edges[key], selected=selected.get(key)) for key, t in targets.items()}


def score(matches, consensus, field="ebm_q", candidates=()):
    """Accept a fixed assignment. Missing evidence never becomes a negative call."""
    wanted = {e["element_id"] for m in matches.values() for e in m["edges"]}
    scores = {}
    for r in consensus:
        name = r["element_id"]
        if name in wanted:
            if name in scores or field not in r:
                raise ValueError("invalid or duplicate result")
            raw = r[field]
            value = number(raw)
            if raw not in {"", "NA", "NaN", "nan", "."} and (value is None or not 0 <= value <= 1):
                raise ValueError("invalid q")
            scores[name] = value if value is not None and math.isfinite(value) else None
    output = []
    for m in matches.values():
        name = m["selected"]
        q = scores.get(name)
        history = [
            e["element_id"]
            for e in m["edges"]
            if scores.get(e["element_id"]) is not None and scores[e["element_id"]] < 0.1
        ]
        status = m["coordinate_status"]
        if status == "lifted":
            if name:
                status = "evaluated" if q is not None else "missing_score"
            elif any(e["reason"] == "eligible" for e in m["edges"]):
                status = "assignment_conflict"
            elif not m["stable_id"] and not m.get("reviewed_ids"):
                status = "unverified_parent"
            else:
                status = "no_eligible_region"
        parts = next((e["blocks"] for e in m["edges"] if e["element_id"] == name), [])
        events = set()
        for r in candidates:
            if name and r["element_id"] == name:
                p = int(r["pos"]) - 1
                if all(
                    any(c == r["chrom"] and a <= p < b for c, a, b in layer) for layer in [parts, m["blocks"]]
                ):
                    events.add((r["sample"], r["chrom"], p, r["ref"], r["alt"]))
        output.append(
            dict(
                m,
                status=status,
                q=q,
                recovered=None if q is None else q < 0.1,
                historical_any_bp_ids=history,
                overlap_events=len(events) if candidates else None,
                publication_qualified=False,
            )
        )
    return output


def summarize(rows):
    tiers = {}
    for t in sorted({r["tier"] for r in rows}):
        group = [r for r in rows if r["tier"] == t]
        tiers[t] = dict(
            total=len(group),
            evaluable=sum(r["recovered"] is not None for r in group),
            recovered=sum(r["recovered"] is True for r in group),
            historical_any_bp=sum(bool(r["historical_any_bp_ids"]) for r in group),
        )
    return tiers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("workbook", "elements", "chain", "reviewed", "tested", "classes", "consensus", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--candidates", type=Path)
    parser.add_argument("--summary", type=Path)
    args = parser.parse_args()
    rows = [r for r in read_tsv(args.reviewed) if r["cohort"] == args.cohort]
    if not rows or len({r["tissue"] for r in rows}) != 1:
        parser.error("provide one reviewed cohort")
    published = {
        r["ID"]
        for r in read_table5(args.workbook, rows[0]["tissue"])
        if published_status(r) == "retained_significant"
    }
    ids = {r["published_id"] for r in rows}
    if not ids <= published:
        parser.error("reviewed ID missing from retained tissue rows")
    targets = translate(rows, read_elements(args.elements, ids), Chain(args.chain))
    tested = near_targets(args.tested, targets.values())
    classes = {}
    with args.classes.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            k = r["element_id"]
            if k in tested:
                if k in classes:
                    raise ValueError("duplicate element class")
                classes[k] = r["element_class"]
    matches = geometry(targets, tested, classes)
    with args.consensus.open() as f:
        out = score(
            matches,
            csv.DictReader(f, delimiter="\t"),
            candidates=read_tsv(args.candidates) if args.candidates else [],
        )
    summary = summarize(out)

    def sha(path):
        with path.open("rb") as f:
            return hashlib.file_digest(f, "sha256").hexdigest()

    sources = {
        k: sha(v) for k, v in vars(args).items() if isinstance(v, Path) and k not in {"out", "summary"}
    }
    args.out.write_text(json.dumps(dict(rows=out, tiers=summary, sha256=sources), indent=2) + "\n")
    if args.summary:
        args.summary.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
