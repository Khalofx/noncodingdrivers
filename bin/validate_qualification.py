#!/usr/bin/env python3
"""Seal a strict exploratory report or validate it against a specific run. No publication export."""

import argparse
import csv
import io
import json
import re
from pathlib import Path

from callable_regions import IMAGE_PINS, check_policy, sha
from resolve_donors import require

LABELS = dict(
    publication_qualified=False,
    driver_qualified=False,
    fdr_qualified=False,
    native_expectation_mask_aware=False,
    caller_status="exploratory_unqualified",
)


def evidence(audit, native):
    lock = audit / "reference_lock.json"
    record = json.loads(lock.read_text())
    check_policy(record)
    for k, v in LABELS.items():
        require(record[k] == v and type(record[k]) is type(v), "unsupported qualification")
    config = record["params"]
    require(config["images"] == IMAGE_PINS and config["source_sha256"], "execution identity missing")
    require(
        all(re.fullmatch("[a-f0-9]{64}", v) for v in config["source_sha256"].values()), "invalid source hash"
    )
    require(record["scope"] in {"synthetic", "input_only"}, "invalid scope")
    status = "synthetic" if record["scope"] == "synthetic" else "unknown_proxy"
    require(record["opportunity_status"] == status, "opportunity mismatch")
    digests = record["audit_sha256"]
    require(
        {"mutations.tsv", "tested.bed", "specimens.tsv", "validated.tsv"} <= digests.keys(), "missing audit"
    )
    for key, expected in digests.items():
        require(
            not Path(key).is_absolute() and ".." not in Path(key).parts and sha(audit / key) == expected,
            "stale audit file",
        )
    expected = bool(config["active_driver"] and "caller_ready" in digests)
    require(expected == bool(native), "missing or unexpected caller result")
    require(
        not config["active_driver"] or (status == "synthetic" and record["caller_sequence_verified"]),
        "unverified caller",
    )
    run = sha(lock)
    info = dict(
        **LABELS,
        input_status="checked_source_attestation",
        opportunity_status=status,
        cohort=config["cohort"],
        run_sha256=run,
        bundle_sha256=record["bundle_sha256"],
        source_sha256=config["source_sha256"],
        images=config["images"],
        native_sha256=sha(native) if native else None,
    )
    table = io.StringIO()
    if native:
        with native.open() as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            names = reader.fieldnames or []
            extra = [
                "run_sha256",
                "caller_status",
                "driver_qualified",
                "fdr_qualified",
                "publication_qualified",
            ]
            require(
                {"id", "pp_element", "fdr_element"} <= set(names)
                and len(set(names)) == len(names)
                and not set(extra).intersection(names),
                "invalid caller header",
            )
            writer = csv.writer(table, delimiter="\t", lineterminator="\n")
            writer.writerow(names + extra)
            ids = set()
            for row in reader:
                require(
                    None not in row and None not in row.values() and row["id"] not in ids,
                    "incomplete or duplicate native row",
                )
                ids.add(row["id"])
                writer.writerow(
                    list(row.values()) + [run, LABELS["caller_status"], "false", "false", "false"]
                )
            require(ids == {"A", "B"}, "unexpected or incomplete demo results")
    return info, table.getvalue()


def seal(audit, out, native=None):
    info, rows = evidence(audit, native)
    out.mkdir()
    if native:
        (out / "native.tsv").write_bytes(native.read_bytes())
        (out / "results.tsv").write_text(rows)
    (out / "qualification.json").write_text(json.dumps(info, sort_keys=True, indent=2) + "\n")


def verify(audit, out, expected_run, publication=False):
    if publication:
        raise ValueError("Publication export disabled for every current profile")
    path = out / "native.tsv"
    info, rows = evidence(audit, path if path.exists() else None)
    require(info["run_sha256"] == expected_run, "wrong run")
    require(
        (out / "qualification.json").read_text() == json.dumps(info, sort_keys=True, indent=2) + "\n",
        "stale or contradictory manifest",
    )
    report = out / "results.tsv"
    require(report.read_text() == rows if rows else not report.exists(), "stale results")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--native", type=Path)
    parser.add_argument("--verify-run")
    parser.add_argument("--publication", action="store_true")
    args = parser.parse_args()
    if args.publication or args.verify_run:
        verify(args.audit, args.report, args.verify_run, args.publication)
    else:
        seal(args.audit, args.report, args.native)
