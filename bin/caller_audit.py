#!/usr/bin/env python3
"""Review-only synthetic hypothesis ledger. Never fit, adjust, rank or dispatch callers."""

import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    def unique(pairs):
        result = dict(pairs)
        require(len(result) == len(pairs), "duplicate JSON field")
        return result

    return json.loads(Path(path).read_text(), object_pairs_hook=unique)


def table(path, rows):
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(out, rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def token(value):
    require(isinstance(value, str) and re.fullmatch(r"[A-Za-z0-9_.:+-]+", value), "unsafe identifier")
    return value


def probability(x):
    if x is not None:
        require(type(x) in (int, float) and math.isfinite(x) and 0 <= x <= 1, "invalid probability")
    return x


def freeze(plan):
    """Caller-independent denominator and exposure. All positions on input fragments are BED0."""
    require(set(plan) == {"schema", "scope", "caller", "cohort", "arm", "publication_qualified",
                          "fragments", "donors", "parents"}, "plan fields")
    require(plan["schema"] == "caller-audit-v1" and plan["scope"] == "synthetic"
            and plan["publication_qualified"] is False, "scope or qualification")
    require(plan["caller"] in ("AD", "FML"), "caller")
    require(plan["parents"] and all(re.fullmatch("[0-9a-f]{64}", x)
                                   for x in plan["parents"].values()), "invalid parent hash")
    for k in ("cohort", "arm"):
        token(plan[k])
    donors = plan["donors"]
    require(donors and len({token(d) for d in donors}) == len(donors), "donor roster")
    groups = defaultdict(list)
    for name, chrom, start, end in plan["fragments"]:
        token(name)
        token(chrom)
        require(type(start) is int and type(end) is int and 0 <= start < end, "invalid BED interval")
        for contig, a, b in groups[name]:
            require(contig == chrom and (b <= start or a >= end), "mixed loci or overlapping fragments")
        groups[name].append((chrom, start, end))
    require(groups, "empty family")
    return groups


def decisions(s, q):
    if s != "TESTED":
        return "UNKNOWN" if s == "UNRESOLVED" else "NO_VALID_TEST"
    if q is None:
        return "NO_ADJUSTED_DECISION"
    return "BELOW_0.05" if q < 0.05 else "NONSIGNIFICANT"


def availability(x, ad):
    """Separate primary test state from the direct probe and emitted numbers."""
    if x.get("blocked"):
        return "BLOCKED", x["blocked"]
    if x.get("failed"):
        return "FAILED", x["failed"]
    skip = x.get("skip")
    if skip:
        require(skip in {"EMPTY_WINDOW", "NO_TARGET", "NO_RAW", "RAW_ONLY", "MISSING_SCORE", "UNCALLABLE"},
                "unknown skip")
        require(x.get("raw_p") is None and (x.get("native_p") is None or
                (ad and skip == "NO_TARGET" and x["native_p"] == 1)), "skip conflicts with statistics")
        return "UNTESTED", skip
    if not x.get("returned") or "raw_p" not in x:
        return "UNRESOLVED", "NO_RETURN_OR_PROVENANCE"
    if x["raw_p"] is None:
        return "UNAVAILABLE", "NATIVE_NA"
    if x.get("native_p") is None:
        return "UNRESOLVED", "NO_NATIVE_P"
    expected = 1e-300 if ad and x["raw_p"] == 0 else x["raw_p"]
    require(math.isclose(x["native_p"], expected, rel_tol=1e-12), "reported and raw p disagree")
    return "TESTED", "FINITE"


def attempts(records, ids):
    """Validate a per-ID start/finish log including failed ancestors and retries."""
    active, done, successful = {}, {}, set()
    for a in records:
        name, key = a["id"], (a["attempt"], a["id"])
        require(name in ids and a["role"] in ("TOP", "DIRECT"), "unknown attempt")
        if a["state"] == "START":
            require(key not in active and key not in done, "duplicate attempt")
            parent = a.get("parent")
            if parent:
                require(done.get((parent, name)) == "ERROR", "orphan retry")
            active[key] = a["role"]
        else:
            require(a["state"] in ("OK", "ERROR") and active.pop(key, None) == a["role"], "orphan finish")
            done[key] = a["state"]
            if a["state"] == "OK":
                pair = (a["role"], name)
                require(pair not in successful, "duplicate terminal success")
                successful.add(pair)
    require(not active, "unfinished attempt")
    return done


def reconcile(plan, records):
    groups = freeze(plan)
    ad = plan["caller"] == "AD"
    by_id = {}
    for x in records:
        name = x["id"]
        require(name in groups and name not in by_id, "unknown or duplicate outcome")
        require(x.get("publication_qualified", False) is False, "qualification override")
        for k in ("raw_p", "native_p", "native_q", "wrapper_p", "wrapper_q"):
            probability(x.get(k))
        require(ad or all(x.get(f) is None for f in ("wrapper_p", "wrapper_q")), "unexpected wrapper")
        by_id[name] = x

    keys = {k: plan[k] for k in ("cohort", "caller", "arm", "publication_qualified")}
    rows, families = [], []
    for name, spans in groups.items():
        x = by_id.get(name, {})
        state, reason = availability(x, ad)
        score = x.get("score", "NOT_APPLICABLE" if ad else "UNKNOWN")
        require(score in {"COMPLETE", "PARTIAL", "NONE", "UNKNOWN", "NOT_APPLICABLE"}, "score status")
        if not ad and state == "TESTED":
            require(score in ("COMPLETE", "PARTIAL"), "missing score support")
        h = dict(**keys, id=name, fragments=len(spans), bases=sum(b-a for _, a, b in spans),
                 roster=len(plan["donors"]), state=state, reason=reason, score=score, qc="UNKNOWN")
        for k in ("attempt", "raw_source", "direct_state", "observed", "expected", "enriched",
                  "raw_p", "native_p", "native_q", "wrapper_p", "wrapper_q", "raw", "inside",
                  "scored", "donors", "positions", "executor_seed", "blocker"):
            h[k] = x.get(k)
        for k in ("raw", "inside", "scored", "donors", "positions"):
            if h[k] is not None:
                require(type(h[k]) is int and h[k] >= 0, "invalid count")
        if h["donors"] is not None:
            require(h["donors"] <= h["roster"], "unregistered donors")
        if not ad and state == "TESTED":
            require(0 < h["donors"] <= h["scored"] <= h["inside"] <= h["raw"], "invalid support")
        if ad and state == "TESTED":
            require(h["wrapper_p"] is not None and math.isclose(h["wrapper_p"], h["native_p"], rel_tol=1e-12), "pooled p changed")
        if (h["native_p"] is not None or h["attempt"] is not None) and state not in ("FAILED", "UNRESOLVED"):
            token(h["attempt"])
        rows.append(h)

    # Infer denominator membership from captured invocations and pinned native rules.
    # Never recalculate adjusted probabilities or treat a formatted one as a valid fit.
    eligible = {}
    for h in rows:
        member = (h["attempt"] is not None if ad else h["native_p"] is not None) and h["state"] not in ("FAILED", "BLOCKED", "UNRESOLVED")
        eligible[h["id"]] = member if ad else member and h["donors"] is not None and h["donors"] >= 2
    counts = Counter(h["attempt"] for h in rows if eligible[h["id"]])
    for h in rows:
        used = eligible[h["id"]]
        for layer in (("native", "wrapper") if ad else ("native",)):
            pooled = layer == "wrapper"
            size = sum(counts.values()) if pooled else counts[h["attempt"]]
            adjusted = size > (0 if ad else 1)
            q = h[layer + "_q"]
            known = h["state"] not in ("FAILED", "UNRESOLVED")
            valid = known and used and adjusted and h["state"] == "TESTED"
            if known and h["state"] == "TESTED":
                require((q is not None) == valid, "inconsistent adjustment membership")
            decision = decisions(h["state"], q if valid else None)
            h[layer + "_decision"] = decision
            families.append(dict(**keys, id=h["id"], layer=layer,
                                 family="pooled" if pooled else h["attempt"], n_planned=len(groups),
                                 n_eligible=size if known else None,
                                 n_adjusted=(size if adjusted else 0) if known else None,
                                 eligible=used if known else None, adjusted=used and adjusted if known else None,
                                 p_numeric=(h["wrapper_p"] is not None if pooled else h["raw_p"] is not None),
                                 placeholder=ad and used and h["raw_p"] is None,
                                 q_emitted=q is not None, q_usable=valid, decision=decision,
                                 reason=h["reason"] if not valid else "AVAILABLE"))
    return rows, families


def finalize(bundle, expected, out):
    """Finalize even a crashed launch against an externally frozen family."""
    plan_file = bundle / "plan.json"
    require(digest(plan_file) == expected, "plan digest changed")
    plan = read_json(plan_file)
    freeze(plan)
    out.mkdir(mode=0o700)
    report = dict(plan, plan_sha256=expected, adapter_sha256=digest(__file__), complete=False)
    receipt = out / "run.json"
    receipt.write_text(json.dumps(report, indent=2) + "\n")
    outcome_file = bundle / "results.json"
    if outcome_file.is_file():
        payload = read_json(outcome_file)
        require(set(payload) == {"plan_sha256", "records", "exit"}, "outcome fields")
        require(payload["plan_sha256"] == expected, "unrelated run")
        report["results_sha256"] = digest(outcome_file)
        records = payload["records"]
        rc = payload["exit"]
        require(type(rc) is int, "invalid exit")
    else:
        rc, records = -1, []
    if rc:
        # Keep the original file as evidence, but give partial data no decision.
        records = [dict(id=name, failed="PROCESS_EXIT_" + str(rc)) for name in freeze(plan)]
    rows, families = reconcile(plan, records)
    table(out / "hypotheses.tsv", rows)
    table(out / "families.tsv", families)
    report.update(exit=rc, status_counts=dict(Counter(x["state"] for x in rows)),
                  outputs={p.name: digest(p) for p in sorted(out.glob("*.tsv"))})
    report["complete"] = not rc and not {"UNRESOLVED", "FAILED", "BLOCKED"} & report["status_counts"].keys()
    receipt.write_text(json.dumps(report, indent=2) + "\n")
    require(report["complete"], "incomplete audit")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--bundle", required=True, type=Path)
    parser.add_argument("--plan-sha256", required=True)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    finalize(args.bundle, args.plan_sha256, args.out)
