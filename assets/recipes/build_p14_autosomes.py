"""Build an inactive, autosome-only evaluation bundle from a pinned UCSC two-bit file.

Requires py2bit and pysam. Never changes the workflow datasheet or any existing directory.
The generated evaluation.yml is a recipe descriptor, outside the workflow input schema.
"""

import argparse
import hashlib
import json
from pathlib import Path

NAME = "GRCh38.p14-ucsc-autosomes-v1"
SOURCE = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/p14/hg38.p14.2bit"
MD5 = "b8d9242d82c126839c02ede0b62aadf0"
SHA256 = "6f23a18a52857ecf34bacdb14e9e42634056d5bdcc83ed934e5cbadc9b927c62"
CONTIGS = tuple(f"chr{i}" for i in range(1, 23))


def digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def emit(handle, name, bases):
    """Write uppercase, LF-terminated 60-column FASTA. Ambiguity is never recoded."""
    raw = bases.upper().encode("ascii")
    if name not in CONTIGS or not raw or set(raw) - set(b"ACGTN"):
        raise ValueError("Invalid contig or non-two-bit sequence")
    handle.write(f">{name}\n".encode())
    for offset in range(0, len(raw), 600000):
        block = raw[offset : offset + 600000]
        handle.write(
            b"\n".join(block[i : i + 60] for i in range(0, len(block), 60)) + b"\n"
        )
    return {
        "length": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "md5": hashlib.md5(raw).hexdigest(),
    }


def build(source, destination):
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(destination)
    if digest(source) != SHA256 or digest(source, "md5") != MD5:
        raise ValueError("Source identity failed")
    import py2bit
    import pysam

    two = py2bit.open(str(source))
    destination.mkdir()
    fasta = destination / "genome.fa"
    seqs = {}
    try:
        with fasta.open("xb") as handle:
            for name in CONTIGS:
                seqs[name] = emit(
                    handle, name, two.sequence(name, 0, two.chroms()[name])
                )
    finally:
        two.close()
    pysam.faidx(str(fasta))
    with (
        pysam.FastaFile(str(fasta)) as reader,
        (destination / "genome.dict").open("x") as f,
    ):
        print("@HD\tVN:1.6\tSO:unsorted", file=f)
        if tuple(reader.references) != CONTIGS:
            raise ValueError("Unexpected index order")
        for name, info in seqs.items():
            if hashlib.sha256(reader[name].encode()).hexdigest() != info["sha256"]:
                raise ValueError("Indexed sequence mismatch")
            print(f"@SQ\tSN:{name}\tLN:{info['length']}\tM5:{info['md5']}", file=f)
    config = {
        "name": NAME,
        "assembly": "GRCh38",
        "patch": "p14",
        "GenBank": "GCA_000001405.29",
        "RefSeq": "GCF_000001405.40",
        "source": SOURCE,
        "source_md5": MD5,
        "source_sha256": SHA256,
        "coordinates": "SNV POS1, BED0 half-open",
        "representation": "UCSC primary chr1–22 only, uppercase including N, no alternate or decoy sequences",
        "purpose": "evaluation_only",
        "active": False,
        "publication_qualified": False,
        "identity": "exact",
        "fasta": "genome.fa",
    }
    (destination / "evaluation.yml").write_text(json.dumps(config, indent=2) + "\n")
    assets = {
        p: digest(destination / p)
        for p in ("genome.fa", "genome.fa.fai", "genome.dict", "evaluation.yml")
    }
    lock = {
        **config,
        "contigs": seqs,
        "assets": assets,
        "recipe_sha256": digest(Path(__file__)),
    }
    (destination / "reference_lock.json").write_text(json.dumps(lock, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build(args.source, args.destination)
