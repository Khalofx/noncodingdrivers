#!/usr/bin/env python3
"""Run a frozen OncodriveFML synthetic probe. No production workflow imports this file.

A digest allowlist binds every accepted artifact to the measured seven-ID fixture.
The original score directory is site-specific. Stage only the verified score file
and index, replacing its directory in the local config without changing options.
"""

import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import subprocess
from pathlib import Path

# Private audit receipts. Only digests go into the repository.
LOCK = {
    "elements.tsv": "c20c72fff12fe08f811ac8ae2c94cdbec08360fd4bfeb70ee447e0e39b272606",
    "context.json": "206765c6f0860aa060ce31cbb57963e24075edc6b371bf7031624c216cd7256f",
    "roster.tsv": "58a73d3a94fa7615c25e665bc4849c28167d37d9dfac3a1de996637e40431985",
    "ghost.tsv": "81b04c92fea0b17d7d70f6898569e88ad56f2c83c0912bcc698f95f66b8e5e42",
    "baseline.tsv": "57b322512aeec80ff312977dc42b3daa2f6bc30a82b77e04817a6c4489a767bb",
    "existing.tsv": "947581b2636653d072bdbfb9d5c87b71e2ddea71f8f4d215fc4222f51d7d41e1",
    "complete.conf": "b257937016b18137fec714200c3e852dbf4bb35ac25b933ccd683480165f2dad",
    "complete.scores.tsv.gz": "a57d474bd8dca1a15961d490668e348e9fb4de4ee069ae910f0c83b48868d525",
    "complete.scores.tsv.gz.tbi": "f1d18579f263656cb3ad556c8f32c6b0d1c60989f84283adf4e4c9b306ec6523",
    "missing.conf": "1da1ecb5fa38f9a69d1abba2c3ad939c7ab2d4523a92b3450b9afcaaa31a8154",
    "missing.scores.tsv.gz": "56ca30ec9c7293d211e7708240bc71b108a5ff70815908ea7c5f5116a7894c17",
    "missing.scores.tsv.gz.tbi": "ff8ecd9a0d8dcee8686e85404e454fbb770738934958308f96c6ad87e70a3bb3",
    "positive.json": "698b72b55893e0142f557efd0f79212a1ae105bc04719159db45674b4c9defec",
    "zero.json": "c0073b304023fef232d70c2b8172014746f5d40c33e684ba9e2098ebac7106d8",
}
ARMS = {f"{x}_{y}" for x in ("baseline", "existing", "ghost") for y in ("file", "pooled")} | {
    "ghost_zero",
    "ghost_miss",
}
CHANNELS = {a + b + c + ">" + d for a, b, c, d in itertools.product("ACGT", repeat=4) if b != d}


def unique(pairs):
    if len(dict(pairs)) != len(pairs):
        raise ValueError("Duplicate signature keys")
    return dict(pairs)


def validate_weights(raw, observed, pools):
    """Require 192 explicit directional weights and support on eligible occurrences."""
    weights = json.loads(raw, object_pairs_hook=unique)
    if not isinstance(weights, dict) or weights.keys() != CHANNELS:
        raise ValueError("Expected 192 oriented trimer>ALT keys")
    for value in weights.values():
        if type(value) not in (int, float) or value < 0 or value > 1 or not math.isfinite(value):
            raise ValueError("Invalid signature mass")
    if abs(math.fsum(weights.values()) - 1) > 1e-12:
        raise ValueError("Expected normalized channel weights")
    if any(weights[key] <= 0 for key in observed):
        raise ValueError("Observed allele outside signature support")
    if not pools or any(math.fsum(weights[key] for key in group) <= 0 for group in pools):
        raise ValueError("Empty score pool or zero sampling mass")
    return weights


def frozen(path, key):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != LOCK[key]:
        raise ValueError(f"Wrong frozen fixture digest for {key}")
    return data


def plan(fixture, arm, signature, work):
    if arm not in ARMS:
        raise ValueError("Unsupported fixture arm")
    branch, mode = arm.split("_")
    if (mode == "pooled") != (signature is None):
        raise ValueError("File arm requires one signature. Pooled arm forbids one.")
    profile = "missing" if mode == "miss" else "complete"
    events, scores, conf = f"{branch}.tsv", f"{profile}.scores.tsv.gz", f"{profile}.conf"
    names = ["elements.tsv", "context.json", "roster.tsv", events, scores, scores + ".tbi", conf]
    data = {name: frozen(fixture / name, name) for name in names}
    argv = ["oncodrivefml", "-i", events, "-e", "elements.tsv", "-c", conf, "-o", "output"]
    zeros = []
    if signature is not None:
        signature_key = "zero.json" if mode == "zero" else "positive.json"
        data["signature.json"] = frozen(signature, signature_key)
        names.append(signature_key)
        context = json.loads(data["context.json"])

        def rows(name):
            return csv.DictReader(data[name].decode().splitlines(), delimiter="\t")

        observed = [context[row["POSITION"]] + ">" + row["ALT"] for row in rows(events)]
        pools = {}
        score_rows = list(csv.reader(gzip.decompress(data[scores]).decode().splitlines(), delimiter="\t"))
        for region in rows("elements.tsv"):
            start, end = int(region["START"]), int(region["END"])
            pool = pools.setdefault(region["ELEMENT"], [])
            pool.extend(context[p] + ">" + alt for _, p, _, alt, *_ in score_rows if start < int(p) <= end)
        weights = validate_weights(data["signature.json"], observed, list(pools.values()))
        zeros = [key for key, mass in weights.items() if mass == 0]
        argv += ["--signature", "signature.json", "--signature-correction", "wg"]

    # Resolve only the locked score basename. Ignore the historical directory.
    lines = data[conf].decode().splitlines(keepends=True)
    (i,) = [i for i, line in enumerate(lines) if line.startswith("file = ")]
    lines[i] = f"file = '{scores}'\n"
    data[conf] = "".join(lines).encode()
    work.mkdir()
    for name, content in data.items():
        (work / name).write_bytes(content)
        (work / name).chmod(0o400)
    return {
        "argv": argv,
        "arm": arm,
        "source": {name: LOCK[name] for name in names},
        "staged": {name: hashlib.sha256(raw).hexdigest() for name, raw in data.items()},
        "scope": "synthetic_common_support_only",
        "publication_qualified": False,
        "provenance": "pooled complement" if mode == "pooled" else "frozen directional base-4 modulo-17 weights",
        "zero_channels": zeros,
        "seed": 123,
    }


class Once(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest) is not None:
            parser.error(f"Repeated option {option_string}")
        setattr(namespace, self.dest, values)


def main(args=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--fixture", type=Path, action=Once, required=True)
    parser.add_argument("--arm", choices=sorted(ARMS), action=Once, required=True)
    parser.add_argument("--audit_signature", type=Path, action=Once)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--licensed", action="store_true", help="Explicit confirmation of private authorized use")
    opts = parser.parse_args(args)
    if opts.execute and not opts.licensed:
        parser.error("Execution requires explicit licence confirmation")
    work = Path("native")
    receipt = plan(opts.fixture, opts.arm, opts.audit_signature, work)
    if opts.execute:
        import oncodrivefml

        if oncodrivefml.__version__ != "2.5.0":
            parser.error("Unverified OncodriveFML version")
    receipt["execute"] = opts.execute
    with Path("command.json").open("x") as handle:
        json.dump(receipt, handle, sort_keys=True, indent=2)
    if opts.execute:
        code = subprocess.run(receipt["argv"], cwd=work, check=False).returncode
        Path("exit.txt").write_text(f"{code}\n")
        if code or len(list((work / "output").glob("*.tsv.gz"))) != 1:
            raise RuntimeError(f"Incomplete native execution, exit {code}")


if __name__ == "__main__":
    main()
