"""bin/indel_process.py (INDELPROCESS, D64): the binomial tail, Benjamini-Hochberg, the gene test and the element statuses."""
import importlib.util
import os
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "bin", "indel_process.py")
spec = importlib.util.spec_from_file_location("indel_process", SCRIPT)
ip = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ip)


def test_binomial_tail_matches_scipy():
    stats = pytest.importorskip("scipy.stats")
    grid = [(0, 10, 0.3), (1, 10, 0.3), (3, 10, 0.3), (10, 10, 0.3), (11, 10, 0.3), (5, 1000, 0.001), (40, 1000, 0.001),
            (58, 66, 0.143), (45, 66, 0.143), (2, 5_000_000, 1e-7), (60, 5_000_000, 1e-7), (300, 600_000_000, 2e-8),
            (7, 600_000_000, 2e-8), (12, 12, 0.5), (150, 400, 0.4), (200, 400, 0.4)]
    for k, n, p in grid:
        want = float(stats.binom.sf(k - 1, n, p))
        got = ip.binom_sf(k, n, p)
        assert got == pytest.approx(want, rel=1e-9, abs=1e-300), (k, n, p)
    assert ip.binom_sf(3, 10, 0.0) == 0.0 and ip.binom_sf(3, 10, 1.0) == 1.0


def test_benjamini_hochberg():
    p = [0.01, 0.04, 0.03, 0.5, 0.0005, 1.0]
    m = len(p)
    order = sorted(range(m), key=lambda i: p[i])
    want = [0.0] * m
    for rank, i in enumerate(order, start=1):
        want[i] = min(p[j] * m / r for r, j in enumerate(order, start=1) if r >= rank)
    assert ip.bh(p) == pytest.approx([min(1.0, x) for x in want])
    assert ip.bh([]) == []


@pytest.fixture(scope="module")
def toy(tmp_path_factory):
    """20 patients. G_PROC: indels all over a 20 kb gene, mostly 2-5 bases (a process). G_FOCAL: 12 indels of 2-5 bases
    in one 500 bp element, none elsewhere in the gene (a focal excess). 40 background genes with a few 1-base indels."""
    d = tmp_path_factory.mktemp("indel_process")
    gtf, muts, bed, cons = d / "genes.gtf", d / "m.tsv", d / "elements.bed", d / "consensus.tsv"
    g = ['chr1\tX\tgene\t1001\t21000\t.\t+\t.\tgene_id "G1"; gene_type "protein_coding"; gene_name "G_PROC";',
         'chr1\tX\tgene\t100001\t120000\t.\t+\t.\tgene_id "G2"; gene_type "lncRNA"; gene_name "G_FOCAL";',
         'chr1\tX\tgene\t100001\t120000\t.\t+\t.\tgene_id "G3"; gene_type "processed_pseudogene"; gene_name "G_IGNORED";',
         'chr1\tX\ttranscript\t1001\t21000\t.\t+\t.\tgene_id "G1"; gene_type "protein_coding"; gene_name "G_PROC";']
    rows = ["sample\tchrom\tpos\tref\talt\tvtype"]
    for i in range(20):                                           # every patient is in the table
        rows.append(f"S{i + 1}\tchr2\t{500 + i}\tA\tC\tSNP")
    for i in range(30):                                           # G_PROC: 30 indels spread over the gene, 24 of 2-5 bases
        ref = "ACG" if i % 5 else "A"
        rows.append(f"S{i % 20 + 1}\tchr1\t{1500 + i * 600}\t{ref}\t-\tDEL")
    for i in range(12):                                           # G_FOCAL: 12 indels of 2 bases inside E_FOCAL only
        rows.append(f"S{i + 1}\tchr1\t{105010 + i * 30}\t-\tAC\tINS")
    for k in range(40):                                           # background genes: 2 one-base deletions each
        s = 1_000_001 + k * 50_000
        g.append(f'chr1\tX\tgene\t{s}\t{s + 19999}\t.\t-\t.\tgene_id "B{k}"; gene_type "protein_coding"; gene_name "BG{k}";')
        rows += [f"S{k % 20 + 1}\tchr1\t{s + 100}\tA\t-\tDEL", f"S{(k + 7) % 20 + 1}\tchr1\t{s + 9000}\tT\t-\tDEL"]
    for i in range(5):                                            # one identical insertion in 5 patients, outside every gene
        rows.append(f"S{i + 1}\tchr3\t7000\t-\tT\tINS")
    rows += ["S1\tchr1\t1600\tAC\tGT\tDNP", "S1\tchr1\t1700\tACN\t-\tDEL", "S2\tchr1\t1800\tAC\tA\tDEL"]   # not counted
    gtf.write_text("\n".join(g) + "\n")
    muts.write_text("\n".join(rows) + "\n")
    bed.write_text("chr1\t2000\t3000\tE_PROC\nchr1\t4000\t4700\tE_PROC\nchr1\t105000\t105500\tE_FOCAL\n"
                   "chr1\t1000050\t1000200\tE_BG\nchr3\t6900\t7100\tE_SITE\nchr9\t10\t20\tE_UNUSED\n")
    cons.write_text("element_id\tconsensus_q\nE_FOCAL\t0.001\nE_PROC\t0.002\nE_BG\t0.9\nE_SITE\t0.5\nE_NO_ROW\t1\n")
    go, eo = d / "genes.tsv", d / "elements.tsv"
    subprocess.run([sys.executable, SCRIPT, "--mutations", str(muts), "--gtf", str(gtf), "--elements", str(bed), "--consensus", str(cons),
                    "--genes-out", str(go), "--elements-out", str(eo)], check=True)
    read = lambda p: [dict(zip(open(p).readline().rstrip("\n").split("\t"), line.rstrip("\n").split("\t"))) for line in list(open(p))[1:]]   # noqa: E731
    return {r["gene_name"]: r for r in read(go)}, {r["element_id"]: r for r in read(eo)}, [r["element_id"] for r in read(eo)]


def test_gene_test_counts_and_flags(toy):
    stats = pytest.importorskip("scipy.stats")
    genes, _, _ = toy
    assert len(genes) == 42 and "G_IGNORED" not in genes               # protein_coding and lncRNA gene records only
    proc, focal, bg = genes["G_PROC"], genes["G_FOCAL"], genes["BG0"]
    assert (proc["n_indels"], proc["n_indels_2to5"]) == ("30", "24")   # the DNP, the N allele and the VCF-style row are not counted
    assert (focal["n_indels"], focal["n_indels_2to5"]) == ("12", "12") and (bg["n_indels"], bg["n_indels_2to5"]) == ("2", "0")
    n_all, n25, bp = 30 + 12 + 80, 24 + 12, 42 * 20000
    assert float(proc["cohort_share_2to5"]) == pytest.approx(n25 / n_all, rel=1e-5)
    assert float(proc["p_share"]) == pytest.approx(stats.binom.sf(23, 30, n25 / n_all), rel=1e-5)
    assert float(proc["p_rate"]) == pytest.approx(stats.binom.sf(29, 20000 * 20, n_all / (bp * 20)), rel=1e-5)
    assert float(proc["indels_per_mb_per_patient"]) == pytest.approx(30 / (20000 * 20) * 1e6, rel=1e-5)
    assert proc["indel_process"] == "true" and focal["indel_process"] == "true"      # the gene test alone flags the focal excess too
    assert all(r["indel_process"] == "false" for name, r in genes.items() if name.startswith("BG"))
    assert all(0 <= float(r["q_rate"]) <= 1 for r in genes.values())


def test_element_statuses_and_site_counts(toy):
    _, el, order = toy
    assert order == ["E_FOCAL", "E_PROC", "E_BG", "E_SITE", "E_NO_ROW"]             # the consensus elements, in its order
    # E_PROC fragments 2001-3000 and 4001-4700: G_PROC indels at 1500 + 600 i -> 2100, 2700 and 4500
    assert (el["E_PROC"]["n_indels"], el["E_PROC"]["n_indel_patients"], el["E_PROC"]["n_indel_sites"]) == ("3", "3", "3")
    assert el["E_PROC"]["indel_process_status"] == "flagged" and el["E_PROC"]["indel_process_genes_without_element"] == "G_PROC"
    assert el["E_PROC"]["indel_process_genes_rate_without_element"] == "G_PROC" and el["E_FOCAL"]["indel_process_genes_rate_without_element"] == "."
    assert (el["E_FOCAL"]["n_indels"], el["E_FOCAL"]["n_indels_2to5"], el["E_FOCAL"]["share_2to5"]) == ("12", "12", "1")
    assert el["E_FOCAL"]["indel_process_genes"] == "G_FOCAL" and el["E_FOCAL"]["indel_process_genes_without_element"] == "."
    assert el["E_FOCAL"]["indel_process_status"] == "flagged_only_with_element"
    assert el["E_BG"]["indel_process_status"] == "not_flagged" and el["E_BG"]["n_indels"] == "1"
    site = el["E_SITE"]                                                             # one insertion shared by five patients
    assert (site["n_indels"], site["n_indel_patients"], site["n_indel_sites"], site["max_patients_per_indel_site"]) == ("5", "5", "1", "5")
    assert site["indel_process_status"] == "not_flagged" and site["indel_process_genes"] == "."
    none = el["E_NO_ROW"]                                                           # in the consensus table, not in the catalogue
    assert (none["n_indels"], none["share_2to5"], none["indel_process_status"]) == ("0", "NA", "not_flagged")
