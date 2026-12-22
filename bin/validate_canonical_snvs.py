#!/usr/bin/env python3
"""Strict native-autosomal SNV ingestion. No caller receives a fabricated event."""

import argparse
import base64
import csv
import json
import platform
import shutil
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from callable_regions import (
    AUTOSOMES,
    FIXTURE_PINS,
    sha,
    acgt_intervals,
    bed,
    catalogue,
    clip,
    contexts,
    inside,
    size,
    verify,
    write_mask,
)
from filter_hypermutators import decide
from resolve_donors import require, roster, variants


def tsv(path, header, rows):
    with path.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        if header:
            writer.writerow(header.split())
        writer.writerows(rows)


def validate(seq, chrom, p, ref, alt, kind):
    if chrom not in seq:
        return "excluded_contig"
    if kind != "SNP" or ref not in set("ACGT") or alt not in set("ACGT") or ref == alt:
        return "not_snv"
    require(p.isdecimal() and 1 <= int(p) <= len(seq[chrom]), "position out of bounds")
    require(seq[chrom][int(p) - 1] == ord(ref), "REF mismatch")
    return ""


def ingest(seq, sources, files, out):
    lengths = {c: len(s) for c, s in seq.items()}
    unique = set()
    counts = defaultdict(Counter)
    with (out / "allele_audit.tsv").open("w") as stream:
        print(
            "sample\ttumour\tnormal\tsource\tchrom\tpos\tref\talt\tvtype\tstatus\tfilter\tallele_filter"
            "\talt_index\ttumour_gt\ttumour_dp\ttumour_alt_count\ttumour_vaf"
            "\tnormal_gt\tnormal_dp\tnormal_alt_count\tnormal_vaf",
            file=stream,
        )
        for path, meta in sources:
            records = files[path.name]
            for row, c, p, r, a, kind, quality, reason in variants(
                path, records, meta["entry"], meta.get("tumour"), lengths
            ):
                key = row["sample"]
                if row["selected"] != "yes":
                    reason = "not_selected"
                reason = reason or validate(seq, c, p, r, a, kind)
                if not reason:
                    event = (key, c, int(p), r, a)
                    if event in unique:
                        reason = "duplicate"
                    else:
                        unique.add(event)
                        reason = "validated"
                counts[key][reason] += 1
                print(
                    key,
                    row["tumour_id"],
                    row["normal_id"],
                    path.name,
                    c,
                    p,
                    r,
                    a,
                    kind,
                    reason,
                    *quality,
                    sep="\t",
                    file=stream,
                )
    return sorted(unique, key=lambda v: (v[0], AUTOSOMES.index(v[1]), *v[2:])), counts


def territory(root, out, lock, seq, donors, removed):
    reference = acgt_intervals(seq) if lock["scope"] == "synthetic" else {}
    common = reference
    total = size(common)
    rows, spectra = [], []
    (out / "callable").mkdir()
    for k, row in sorted(donors.items()):
        name = row["callable_bed_uri"]
        source = row["callability_source"]
        if lock["scope"] == "input_only":
            require(
                source == "unknown_proxy" and name == "NA",
                "real intersections require separate qualification",
            )
            rows.append((k, source, "NA", "NA"))
            continue
        require(source == "synthetic" and name in lock["assets"], "expected a locked synthetic donor mask")
        mask = bed(root / name, seq).get(".", {})
        usable = clip(mask, reference)
        write_mask(out / "callable" / (k + ".bed.gz"), usable)
        rows.append((k, source, size(mask), size(usable)))
        if k not in removed:
            common = clip(common, usable)
            spectra.extend((k, channel, n) for channel, n in sorted(contexts(usable, seq).items()))
    tsv(out / "callability_manifest.tsv", "sample source provided_bp usable_bp", rows)
    if lock["scope"] == "input_only":
        return None
    write_mask(out / "cohort_territory.bed.gz", common)
    spectra.extend(("intersection", channel, n) for channel, n in sorted(contexts(common, seq).items()))
    tsv(out / "sbs_opportunities.tsv", "sample channel opportunities", spectra)
    lock["context_defined_bp"] = sum(n for k, _, n in spectra if k == "intersection") // 3
    lock["undefined_context_bp"] = size(common) - lock["context_defined_bp"]
    lock.update(autosomal_acgt_bp=total, common_bp=size(common), active_donors=len(donors) - len(removed))
    return common


def measure(root, out, lock, seq, common, elements, classes, eligible):
    masks = {
        key: bed(root / key, seq).get(".", {})
        for key in ("lowmap.bed", "blacklist.bed", "segdup.bed", "umap.bed")
        if key in lock["assets"]
    }
    events = defaultdict(list)
    for sample, c, p, ref, alt in eligible:
        events[c].append((p - 1, sample, ref, alt))
    for group in events.values():
        group.sort()
    totals = defaultdict(Counter)
    with (out / "element_opportunities.tsv").open("w") as stream, (out / "tested.bed").open("w") as tested:
        print(
            "element_id\telement_class\toriginal_bp\tcallable_bp\talternate_opportunities_per_donor\tstatus"
            "\tn_mutations\tn_patients\tmax_sample_fraction\tfrac_in_low_mappability"
            "\tfrac_in_blacklist_v2\tfrac_in_segdup\tfrac_in_umap\trecurrent_event_fraction\tdistinct_donor_fraction",
            file=stream,
        )
        for name, original in elements.items():
            clipped = clip(original, common)
            length = size(clipped)
            by_sample = Counter()
            flagged = Counter()
            recurrent = Counter()
            for c, iv in clipped.items():
                for a, b in iv:
                    print(c, a, b, name, sep="\t", file=tested)
                    v = events[c]
                    for p, donor, ref, alt in v[bisect_left(v, (a,)) : bisect_left(v, (b,))]:
                        by_sample[donor] += 1
                        recurrent[c, p, ref, alt] += 1
                        for key, mask in masks.items():
                            flagged[key] += inside(mask, c, p + 1)
            n = sum(by_sample.values())
            state = "available" if length else "no_callable_opportunity"
            print(
                name,
                classes[name],
                size(original),
                length,
                3 * length,
                state,
                n,
                len(by_sample),
                max(by_sample.values()) / n if n else "NA",
                *(
                    flagged[k] / n if n and k in masks else "NA"
                    for k in ("lowmap.bed", "blacklist.bed", "segdup.bed", "umap.bed")
                ),
                sum(x for x in recurrent.values() if x > 1) / n if n else "NA",
                len(by_sample) / n if n else "NA",
                sep="\t",
                file=stream,
            )
            totals[classes[name]].update(
                elements=1, retained=int(length > 0), original_bp=size(original), callable_bp=length
            )
    lock["class_totals"] = totals
    lock["untestable"] = sum(v["elements"] - v["retained"] for v in totals.values())


def run(root, out, sources, datasheet, config, caller=None):
    cohort = config["cohort"]
    files = {p.name: p for p, _ in sources}
    require(sources and len(files) == len(sources), "duplicate or empty input basenames")
    reserved = {
        "manifest.tsv",
        "classes.tsv",
        "lock.json",
        "genome.fa",
        "genome.fa.fai",
        "elements.bed",
        "cds.bed",
        "lowmap.bed",
        "blacklist.bed",
        "segdup.bed",
        "umap.bed",
    }
    require(not reserved.intersection(files), "source and reference names collide")
    lock, seq = verify(root, datasheet, files, caller)
    if "images" in config:
        require(config["images"] == lock["images"], "container lock mismatch")
    require(
        config["rule"] in {"intogen", "cap", "none"} and config["minimum"] >= 0 and config["factor"] >= 0,
        "invalid cohort filter",
    )
    require(
        not config.get("active_driver") or (caller and lock["scope"] == "synthetic"),
        "native exploratory caller requires synthetic scope and verified sequence",
    )
    donors, mapping = roster(root / "manifest.tsv", cohort)
    require(
        all(
            r["callable_bed_uri"] not in files and r["callable_bed_uri"] not in reserved
            for r in donors.values()
        ),
        "callable mask name collides with input or static reference",
    )
    require(mapping.keys() == files.keys(), "manifest and samplesheet inputs differ")
    for _, meta in sources:
        require(meta.get("assembly") == "GRCh38" and meta.get("cohort") == cohort, "mixed assembly or cohort")
    if lock["scope"] == "input_only":
        for records in mapping.values():
            for row in records.values():
                require(
                    row["somatic_filter_provenance"].partition(":")[2].strip(),
                    "external evidence ID required",
                )
    elements, classes = catalogue(root, seq)
    out.mkdir()
    shutil.copyfile(root / "manifest.tsv", out / "specimens.tsv")
    validated, counts = ingest(seq, sources, mapping, out)
    burdens = {key: counts[key]["validated"] for key in donors}
    removed, q1, q3, threshold = decide(burdens, config["rule"], config["minimum"], config["factor"])
    require(len(removed) < len(donors), "no donors remain after cohort QC")
    common = territory(root, out, lock, seq, donors, removed)
    eligible = []
    for event in validated:
        key, c, p, _, _ = event
        if key in removed:
            counts[key]["hypermutator"] += 1
        elif common is not None and not inside(common, c, p):
            counts[key]["outside"] += 1
        else:
            counts[key]["eligible"] += 1
            eligible.append(event)
    header = "sample chrom pos ref alt vtype"
    for name, rows in [("validated", validated), ("mutations", eligible)]:
        tsv(out / (name + ".tsv"), header, ((*event, "SNP") for event in rows))
    cols = "validated duplicate not_snv missing_gt reference_only other_alt normal_alt allele_filter site_filter excluded_contig not_selected hypermutator outside eligible".split()
    tsv(
        out / "sample_mutation_qc.tsv",
        "sample selected_tumour source_profile genotype_evidence removal_reason " + " ".join(cols),
        (
            (
                k,
                r["tumour_id"],
                r["source_profile"],
                "paired" if r["source_profile"] == "paired_gt" else "unavailable",
                removed.get(k, "kept"),
                *(counts[k][x] for x in cols),
            )
            for k, r in sorted(donors.items())
        ),
    )
    if common is not None:
        measure(root, out, lock, seq, common, elements, classes, eligible)
        lock["undefined_context_events"] = sum(
            p <= 1 or p >= len(seq[c]) or any(x not in b"ACGT" for x in seq[c][p - 2 : p + 1])
            for _, c, p, _, _ in eligible
        )
    else:
        (out / "tested.bed").touch()
    if common is not None and eligible and lock["untestable"] < len(elements):
        (out / "caller_ready").touch()
    if config.get("active_driver"):
        require(
            all(lock["assets"].get(k, {}).get("sha256") == v for k, v in FIXTURE_PINS.items()),
            "unreviewed demo asset",
        )
        require(
            {k: v["callable_bed_uri"] for k, v in donors.items()}
            == {f"S__D{i}": f"d{i}.bed" for i in range(1, 9)},
            "unreviewed demo donors",
        )
        require(
            sha(out / "mutations.tsv") == "f705c7d9f070ba80cac550aacdd9e60b2ae639d265324fdd4fecb3382ca073a5",
            "unreviewed demo events",
        )
    lock.update(
        publication_qualified=False,
        driver_qualified=False,
        fdr_qualified=False,
        evidence_status="source_attestation",
        audit_sha256={str(p.relative_to(out)): sha(p) for p in sorted(out.rglob("*")) if p.is_file()},
        params=config,
        python=platform.python_version(),
        numpy=np.__version__,
        q1=q1,
        q3=q3,
        iqr_threshold=threshold,
        validated=len(validated),
        eligible=len(eligible),
        excluded_by_mask=sum(v["outside"] for v in counts.values()),
        opportunity_status="synthetic" if common is not None else "unknown_proxy",
        caller_status="exploratory_unqualified",
        native_expectation_mask_aware=False,
    )
    (out / "reference_lock.json").write_text(json.dumps(lock, indent=2, sort_keys=True) + "\n")
    tsv(
        out / "strict_input_mqc.tsv",
        "cohort roster validated eligible opportunity driver_qualification",
        [(cohort, len(donors), len(validated), len(eligible), lock["opportunity_status"], "unqualified")],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config")
    parser.add_argument("--caller", type=Path)
    args = parser.parse_args()
    cfg = json.loads(base64.b64decode(args.config))
    paths = sorted(Path("variants").glob("*/*"), key=lambda p: int(p.parent.name))
    require(len(paths) == len(cfg["sources"]), "missing staged input")
    run(
        Path("bundle"),
        Path("strict"),
        list(zip(paths, cfg["sources"])),
        Path("datasheet.yml"),
        cfg,
        args.caller,
    )
