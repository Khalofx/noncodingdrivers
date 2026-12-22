"""BED0 interval and reference checks for the strict SNV input profile."""

import bisect
import gzip
import hashlib
import itertools
import json
import re
from collections import Counter, defaultdict

import numpy as np

from resolve_donors import ID, lines, require, table

# Uppercase sequence identity of the autosomes in the pinned GRCh38 datasheet FASTA.
GRCH38 = {
    "chr1": [248956422, "68a7731692bde93299f5994c938d6ba4eaa2890eaabe1564b52d895a6f9ad78f"],
    "chr2": [242193529, "527764010b8dc4cd80029d7f8212f92453379a1b2fe588c29ddc808b7c5c1e19"],
    "chr3": [198295559, "75fd8635511d01a22193b4f395915a24b78195782cfc716d11cd3eccdeb8974f"],
    "chr4": [190214555, "96ce28671a89c99b101293628ab9b492d95f7420632c0eedfa697b8ef3cb641b"],
    "chr5": [181538259, "44f8f14d04419abf590a151126693ad05706746c8c930315c3c1fd9895a470ad"],
    "chr6": [170805979, "9893618330289268c7a104789a596f24661e661e6d878f51e72ee7643f0187b4"],
    "chr7": [159345973, "c25c9c04835b7474378b0a14714117818300e2cd585013cf2d22a58d8d1dadc8"],
    "chr8": [145138636, "334965118a901898c62cd9e12942357b60b98ca490be82974efc4bb45a3febce"],
    "chr9": [138394717, "aeb223b40833e9e330842df3bd61e2762695b793db9c3403b96de15f9f962b27"],
    "chr10": [133797422, "f2fc213e24fc5cce33c9a297bdb579df0d70f50415a7f0d75bb5ac8383fa1285"],
    "chr11": [135086622, "a395f42c213ff69eb9006fe47e8a77d81888e2c1e4670ce955a1c920b1e086c3"],
    "chr12": [133275309, "d5b16810c731cfc3384f193a186b8690befb0ccb3cfa55c7837ac5d2abc788de"],
    "chr13": [114364328, "fb90899c2f5d6503bac7cdc1ccd300fe4bd6f35c1ffe71921bef673b2aecbe0e"],
    "chr14": [107043718, "632f14973bb7db20db274194ee51f8f46031fccddbfc74298b8c530e8731412c"],
    "chr15": [101991189, "31a87949b658e2c22c248519782365f287af1092b7edcd4499ae2d82c4094acf"],
    "chr16": [90338345, "b2ced23208b860591e9d5bba9c32372677e31c4a325df16dc02e2e8ca02c2e19"],
    "chr17": [83257441, "5678ed55c2e32611c7d82b72033be22b07ed4955594f9021d1eac4277c9f1765"],
    "chr18": [80373285, "cd3f3ca2b1bf59f93defed0c6828adabd7765042deac52c10c0ffedcbd157f20"],
    "chr19": [58617616, "accf9a2898dcaa3f135d9b68179900f3fabe7d42db78bc43328b65e844b63347"],
    "chr20": [64444167, "2442701218d3b2f7e2d7cacd78774e1628fd48a7a13b58bee53ab8b7cb3d1af4"],
    "chr21": [46709983, "ff47a5bff4a148bc684e444e4c52eaceec1290cb6531b2d8c613becdebbad23c"],
    "chr22": [50818468, "0bb5731b1621f31f18b7e7063407d60cb36d6d74102e5a9eff143f5d4044602c"],
}

AUTOSOMES = ["chr" + str(i) for i in range(1, 23)]
BASES = "ACGT"
COMP = str.maketrans("ACGT", "TGCA")


def sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


STRICT_PINS = {
    "elements.bed": "044ace94145768db556775f0a71fd55782b93d4250a058f5d0890249cd964d7d",
    "classes.tsv": "c70481634eb22528bfd574cd31e485cd70cd6c969ae84a3659cdca6085a6273a",
    "cds.bed": "b999e111cd70fb085ca3b8a56fd2c4c6b908420b17b0cdd52f5d3d42b24f0482",
}
FIXTURE_PINS = {
    "cds.bed": "e97cd2ba5a718daeac32df889bca35236f8554bb229f6d57487d1bfa06d84472",
    "classes.tsv": "1e6ab444c2a0c28f8000e6fefc8038f5d0dbc0700de46440b9c21fa7b6eea505",
    "d1.bed": "2ad5b1f5da773f54b7321babab9da928b822751c4e995d07b79d6c0af0689ed7",
    "d2.bed": "042b942a3afbad6140edb946fb5a6ab7c7c2d9d9af45a61042063697208617cf",
    "d3.bed": "9f18bf1d666a8e7882a564c4cbd3bcc3dbbc36c6fb401a495ed09f0e029c4d13",
    "d4.bed": "5a9a73527afcb8632e18144ebbb6c5b6dd1af6f962466304d6224079c85664ad",
    "d5.bed": "c1fddaa54d9a8ec7d16fd3369fddcbafcbbfd839c52ea68c7b9354e13ba35d29",
    "d6.bed": "5b587f5a201fd6ad616760b0d6f2004ac97207d34f670613a0495a8cad3dbf3c",
    "d7.bed": "05d708f4d5025628d997db9dd5b8fab1c6173e298ac097840755dfc2e2dba1db",
    "d8.bed": "15ca7db23f0e35ec31c2e4f6c3d5b94e7f0f950251656f1293b931a479ef4337",
    "elements.bed": "fd4b0aa477cc75559888d7b71b47b71157050bb3467f3d0fbaf439d9659d5c05",
    "genome.fa": "2d7e2c91700afa91a2b7ce7f6b0893d664a95b889b8455d7b303df4cee391119",
    "genome.fa.fai": "b64f0ab1d9a2d85346bcd05e92ee04825cac85ea0e30fe1bb1fb9a4ba0fe0dbb",
    "lowmap.bed": "7feab4264b4d1230d4803513f778b26a6fe7561f901a1cdad50f1a479e0b9094",
}
IMAGE_PINS = {
    "utils": "sha256:9c8a5f128d8c64e581c977d58950ac700b6aabf9903e40af77e2e25db6599c6f",
    "activedriverwgs": "sha256:56d69a0bb7489510a314fb812f0d5758926b637761cf7bf6708f8d7ebd82d5c7",
}


def check_policy(lock):
    require(lock["images"] == IMAGE_PINS, "unreviewed image")
    if lock["scope"] == "input_only":
        require(lock["cds_policy"] == "strict-grch38-v1", "unexpected coding policy")
        for name, digest in STRICT_PINS.items():
            require(lock["assets"][name]["sha256"] == digest, "unreviewed strict catalogue component")
    else:
        require(lock["cds_policy"] == "synthetic_exclude", "unexpected synthetic coding policy")


def verify(root, datasheet, sources, caller):
    lock = json.loads((root / "lock.json").read_text())
    require(
        lock["assembly"] == "GRCh38" and lock["scope"] in {"synthetic", "input_only"}, "unknown lock profile"
    )
    require(lock["datasheet_sha256"] == sha(datasheet), "reference datasheet mismatch")
    require(
        set(lock)
        == {
            "assembly",
            "scope",
            "assets",
            "images",
            "lengths",
            "catalogue_sha256",
            "cds_policy",
            "datasheet_sha256",
        },
        "unexpected lock fields",
    )
    check_policy(lock)
    lock["bundle_sha256"] = sha(root / "lock.json")
    assets = lock["assets"]
    for name, item in assets.items():
        require(
            ID.fullmatch(name) and all(item.get(k) for k in ("source", "license", "version", "format")),
            f"unidentified asset {name}",
        )
        require(sha(sources.get(name, root / name)) == item["sha256"], f"checksum mismatch for {name}")
    needed = {
        "manifest.tsv",
        "genome.fa",
        "genome.fa.fai",
        "elements.bed",
        "classes.tsv",
        "cds.bed",
        "lowmap.bed",
    }
    require(needed.union(sources) <= assets.keys(), "incomplete reference or input lock")
    require(
        lock["cds_policy"] and lock["catalogue_sha256"] == assets["elements.bed"]["sha256"],
        "catalogue mismatch",
    )
    lengths = lock["lengths"]
    require(lengths and set(lengths) <= set(AUTOSOMES), "only GRCh38 autosomes allowed")
    if lock["scope"] == "input_only":
        require(set(lengths) == set(AUTOSOMES), "incomplete autosome set")
    index = {}
    for line in lines(root / "genome.fa.fai"):
        c, n, offset, bases, width = line.split("\t")
        require(c not in index, "duplicate FASTA index record")
        index[c] = tuple(map(int, (n, offset, bases, width)))
    require(set(index) == set(lengths), "FASTA index contig mismatch")
    seq = {}
    with open(root / "genome.fa", "rb") as stream:
        for c, (n, offset, bases, width) in index.items():
            require(
                stream.readline().split()[0] == b">" + c.encode() and stream.tell() == offset,
                "wrong FAI offset",
            )
            require(
                n == lengths[c] and n > 0 and bases > 0 and width - bases in (1, 2), "wrong contig length"
            )
            raw = stream.read(n + (n - 1) // bases * (width - bases))
            require(stream.readline() in (b"\n", b"\r\n", b""), "incorrect FASTA length")
            content = raw.replace(b"\n", b"").replace(b"\r", b"").upper()
            require(
                len(content) == n and re.fullmatch(b"[ACGTRYSWKMBDHVN]+", content), "invalid FASTA sequence"
            )
            sep = b"\n" if width == bases + 1 else b"\r\n"
            require(
                all(raw[i : i + len(sep)] == sep for i in range(bases, len(raw), width)),
                "FAI line width mismatch",
            )
            seq[c] = content
        require(not stream.read(1), "unindexed FASTA sequence")
    digests = {c: hashlib.sha256(s).hexdigest() for c, s in seq.items()}
    if lock["scope"] == "input_only":
        require(
            all([lengths[c], digests[c]] == GRCH38[c] for c in AUTOSOMES), "GRCh38 autosome identity mismatch"
        )
    if caller:
        actual = {}
        for line in lines(caller):
            c, n, digest = line.split()
            require(c not in actual and lengths.get(c) == int(n), "caller sequence length mismatch")
            actual[c] = digest
        require(digests == actual, "BSgenome sequence mismatch")
    lock.update(sequence_sha256=digests, caller_sequence_verified=bool(caller))
    return lock, seq


def bed(path, seq, elements=False):
    result = defaultdict(lambda: defaultdict(list))
    prev = {}
    for line in lines(path):
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        c, start, end = fields[:3]
        a, b = int(start), int(end)
        require(c in seq and 0 <= a < b <= len(seq[c]), f"out-of-bounds BED in {path.name}")
        name = fields[3] if elements else "."
        require(not elements or ID.fullmatch(name), "invalid element ID")
        if not elements:
            require(a >= prev.get(c, 0), f"overlapping or unsorted mask {path.name}")
            prev[c] = b
        result[name][c].append((a, b))
    return {name: {c: merge(iv) for c, iv in v.items()} for name, v in result.items()}


def merge(intervals):
    out = []
    for a, b in sorted(intervals):
        if out and out[-1][1] >= a:
            out[-1] = (out[-1][0], max(b, out[-1][1]))
        else:
            out.append((a, b))
    return out


def clip(regions, mask):
    result = defaultdict(list)
    for c, pairs in regions.items():
        intervals = mask.get(c, [])
        for a, b in pairs:
            j = max(0, bisect.bisect_right(intervals, (a, float("inf"))) - 1)
            while j < len(intervals) and intervals[j][0] < b:
                x, y = intervals[j]
                if y > a:
                    result[c].append((max(x, a), min(y, b)))
                j += 1
    return dict(result)


def inside(mask, c, p):
    v = mask.get(c, [])
    idx = bisect.bisect_right(v, (p - 1, float("inf"))) - 1
    return idx >= 0 and p <= v[idx][1]


def size(mask):
    return sum(b - a for v in mask.values() for a, b in v)


def write_mask(path, mask):
    with gzip.open(path, "wt") as out:
        for c in AUTOSOMES:
            for a, b in mask.get(c, []):
                print(c, a, b, sep="\t", file=out)


def acgt_intervals(seq):
    return {c: [m.span() for m in re.finditer(b"[ACGT]+", s)] for c, s in seq.items()}


def contexts(mask, seq):
    """Count opportunities by pyrimidine-oriented trinucleotide without a genome-sized array."""
    lut = np.full(256, 64, np.uint8)
    lut[list(b"ACGT")] = np.arange(4)
    counts = np.zeros(64, dtype=np.int64)
    for c, iv in mask.items():
        for a, b in iv:
            for start in range(max(a, 1), min(b, len(seq[c]) - 1), 1000000):
                end = min(b, start + 1000000, len(seq[c]) - 1)
                x = lut[np.frombuffer(seq[c], dtype="u1", offset=start - 1, count=end - start + 2)]
                valid = (x[:-2] < 4) & (x[1:-1] < 4) & (x[2:] < 4)
                codes = x[:-2] * 16 + x[1:-1] * 4 + x[2:]
                counts += np.bincount(codes[valid], minlength=64)
    result = Counter()
    for tri, n in zip(itertools.product(BASES, repeat=3), counts):
        s = "".join(tri)
        if s[1] in "AG":
            s = s.translate(COMP)[::-1]
        for alt in BASES:
            if alt != s[1]:
                result[f"{s[0]}[{s[1]}>{alt}]{s[2]}"] += int(n)
    return result


def catalogue(root, seq):
    elements = bed(root / "elements.bed", seq, True)
    cds = bed(root / "cds.bed", seq).get(".", {})
    classes = {}
    for row in table(root / "classes.tsv", ["element_id", "element_class"]):
        k = row["element_id"]
        require(k not in classes and ID.fullmatch(row["element_class"]), "duplicate or missing class")
        classes[k] = row["element_class"]
    require(elements and elements.keys() == classes.keys(), "class and element IDs disagree")
    for k, v in elements.items():
        require(len(v) == 1 and not clip(v, cds), f"cross-contig or CDS-overlapping element {k}")
    return elements, classes
