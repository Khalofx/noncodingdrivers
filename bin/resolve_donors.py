"""Strict roster and source adapters. One analysis specimen per study and donor."""

import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

FIELDS = """cohort_id study_id donor_id tumour_id normal_id selected assay assembly caller caller_version
somatic_filter_provenance source_profile variant_uri callable_bed_uri callability_source sequencing_batch
purity_if_available specimen_selection_reason""".split()
ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def lines(path, lengths=None):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as stream:
        for line in stream:
            if lengths and line.startswith("##contig=<"):
                tags = dict(field.split("=", 1) for field in line.strip()[10:-1].split(",") if "=" in field)
                name = tags.get("ID")
                if name in lengths and "length" in tags:
                    require(int(tags["length"]) == lengths[name], "incompatible VCF contig length")
            if lengths and line.startswith("##reference="):
                require(not re.search("hg19|GRCh37", line, re.I), "incompatible VCF reference")
            if not line.startswith(("##", "#version", "# ")):
                yield line.rstrip("\r\n")


def table(path, required):
    reader = csv.DictReader(lines(path), delimiter="\t")
    names = reader.fieldnames or []
    require(set(required) <= set(names) and len(names) == len(set(names)), f"invalid header in {path}")
    for row in reader:
        require(None not in row and None not in row.values(), f"truncated or extra fields in {path}")
        yield row


def roster(path, cohort):
    chosen, specimens, normals = {}, set(), {}
    files = defaultdict(dict)
    donors = set()
    for row in table(path, FIELDS):
        require(all(row[k].strip() for k in FIELDS), "incomplete specimen record")
        study, donor, tumour, normal = (row[k + "_id"] for k in ("study", "donor", "tumour", "normal"))
        for name in (study, donor, tumour, normal, cohort):
            require(
                ID.fullmatch(name)
                and "__" not in name
                and not name.endswith("_")
                and name.lower() not in {"na", "unknown", "none"},
                f"invalid or ambiguous identity {name}",
            )
        require(
            row["cohort_id"] == cohort and row["assembly"] == "GRCh38" and row["assay"] == "WGS",
            "strict input requires one native GRCh38 WGS cohort",
        )
        require(row["selected"] in {"yes", "no"}, "selected must be yes or no")
        key = study + "__" + donor
        donors.add(key)
        require((study, tumour) not in specimens, "duplicate tumour specimen")
        specimens.add((study, tumour))
        require(normals.setdefault((study, normal), key) == key, "normal mapped to multiple donors")
        require(
            row["purity_if_available"] == "NA" or 0 <= float(row["purity_if_available"]) <= 1,
            "invalid purity",
        )
        require(
            row["somatic_filter_provenance"].split(":", 1)[0] == "matched_signed_PASS",
            "missing source certification",
        )
        require(
            all(
                row[k].lower() not in {"na", "unknown", "."}
                for k in ("caller", "caller_version", "sequencing_batch", "specimen_selection_reason")
            ),
            "incomplete calling or selection provenance",
        )
        for field in ("variant_uri", "callable_bed_uri"):
            require(ID.fullmatch(row[field]), "use an unambiguous staged basename")
        row["sample"] = key
        source = files[row["variant_uri"]]
        require(tumour not in source, "ambiguous sample in shared input")
        source[tumour] = row
        if row["selected"] == "yes":
            require(key not in chosen, "multiple selected tumours")
            chosen[key] = row
    require(not specimens.intersection(normals), "tumour and normal identity collision")
    require(chosen and set(chosen) == donors, "select exactly one tumour per donor")
    return chosen, files


def gt(fields, names, sample, n_alt):
    fmt = fields[8].split(":")
    values = fields[names.index(sample)].split(":")
    if "GT" not in fmt or len(values) <= fmt.index("GT"):
        return None
    parts = re.split(r"[/|]", values[fmt.index("GT")])
    if "." in parts:
        return None
    require(all(x.isdigit() and int(x) <= n_alt for x in parts), "invalid genotype index")
    return {int(x) for x in parts}


def evidence(fmt, values, index):
    """Retain reported fields only. AD and AF have different VCF cardinalities."""
    data = dict(zip(fmt.split(":"), values.split(":")))

    def allele(name, i):
        parts = data.get(name, "").split(",")
        return parts[i] if len(parts) > i and parts[i] not in (".", "") else "NA"

    return (data.get("GT", "NA"), data.get("DP", "NA"), allele("AD", index), allele("AF", index - 1))


def vcf(path, records, entry, tumour, lengths):
    data = lines(path, lengths)
    names = next(data, "").split("\t")
    require(
        names[:8] == "#CHROM POS ID REF ALT QUAL FILTER INFO".split() and len(set(names)) == len(names),
        "invalid or duplicated VCF columns",
    )
    sites = len(names) == 8
    if sites:
        require(len(records) == 1 and entry == "vcf", "certified sites must be single-tumour VCF")
    else:
        require(names[8] == "FORMAT" and len(names) > 9, "invalid FORMAT")
    if tumour:
        require(set(records) == {tumour}, "samplesheet and manifest tumour mismatch")
    if entry == "sarek":
        require(tumour, "Sarek requires vcf_tumour_id")
    bindings = {}
    for t, r in records.items():
        if not sites:
            for sample, role in [(t, "tumour"), (r["normal_id"], "normal")]:
                binding = (r.get("study_id"), r.get("donor_id"), role)
                require(bindings.setdefault(sample, binding) == binding, "ambiguous VCF sample binding")
    for t, r in records.items():
        if sites:
            require(r["source_profile"] == "certified_sites", "uncertified sites-only VCF")
        else:
            require(
                r["source_profile"] == "paired_gt" and {t, r["normal_id"]} <= set(names[9:]),
                "paired_gt requires identified tumour and matched normal",
            )
    for line in data:
        f = line.split("\t")
        require(len(f) == len(names), "truncated VCF record")
        alts = f[4].split(",")
        require(len(set(alts)) == len(alts), "duplicate ALT")
        info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        require(
            sum(x.split("=", 1)[0] == "AS_FilterStatus" for x in f[7].split(";")) <= 1,
            "duplicate allele filters",
        )
        filters = (
            info.get("AS_FilterStatus", "").split("|") if "AS_FilterStatus" in info else ["PASS"] * len(alts)
        )
        require(len(filters) == len(alts), "ambiguous allele filters")
        if sites:
            require(len(alts) == 1, "certified sites require biallelic records")
        for t, row in records.items():
            if not sites:
                case = gt(f, names, t, len(alts))
                control = gt(f, names, row["normal_id"], len(alts))
            for i, alt in enumerate(alts, 1):
                reason = ""
                if f[6] != "PASS":
                    reason = "site_filter"
                elif filters[i - 1] != "PASS":
                    reason = "allele_filter"
                elif not sites:
                    if case is None or control is None:
                        reason = "missing_gt"
                    elif i not in case:
                        reason = "reference_only" if case == {0} else "other_alt"
                    elif i in control:
                        reason = "normal_alt"
                quality = (f[6], filters[i - 1] if "AS_FilterStatus" in info else "NA", i)
                if sites:
                    quality += ("NA",) * 8
                else:
                    quality += evidence(f[8], f[names.index(t)], i)
                    quality += evidence(f[8], f[names.index(row["normal_id"])], i)
                yield row, f[0], f[1], f[3], alt, "SNP", quality, reason


def variants(path, records, entry, tumour=None, lengths=None):
    if entry in ("vcf", "sarek"):
        yield from vcf(path, records, entry, tumour, lengths)
        return
    require(
        entry in ("mutations", "maf")
        and all(r["source_profile"] == "certified_table" for r in records.values()),
        "MAF and canonical tables require certified_table",
    )
    columns = (
        "sample chrom pos ref alt vtype"
        if entry == "mutations"
        else "Tumor_Sample_Barcode Chromosome Start_Position Reference_Allele Tumor_Seq_Allele2 Variant_Type"
    ).split()
    for data in table(Path(path), columns):
        t, chrom, p, ref, alt, kind = (data[k] for k in columns)
        require(t in records, "unregistered specimen in mutation table")
        row = records[t]
        require(
            data.get("Matched_Norm_Sample_Barcode", row["normal_id"]) == row["normal_id"],
            "wrong matched normal",
        )
        require(data.get("NCBI_Build", "GRCh38") in {"GRCh38", "hg38", "38"}, "incompatible assembly")
        if entry == "maf" and kind == "SNP":
            require(data.get("End_Position", p) == p, "SNP spans multiple bases")
        quality = (data.get("FILTER", "certified"), "NA", "NA")
        for prefix in ("t_", "n_"):
            quality += (
                "NA",
                data.get(prefix + "depth", "NA"),
                data.get(prefix + "alt_count", "NA"),
                data.get(prefix + "vaf", "NA"),
            )
        yield (
            row,
            chrom,
            p,
            ref,
            alt,
            kind,
            quality,
            "" if data.get("FILTER", "PASS") == "PASS" else "site_filter",
        )
