# khalofx/noncodingdrivers: Citations

## [nf-core](https://pubmed.ncbi.nlm.nih.gov/32055031/)

> Ewels PA, Peltzer A, Fillinger S, Patel H, Alneberg J, Wilm A, Garcia MU, Di Tommaso P, Nahnsen S. The nf-core framework for community-curated bioinformatics pipelines. Nat Biotechnol. 2020 Mar;38(3):276-278. doi: 10.1038/s41587-020-0439-x. PubMed PMID: 32055031.

## [Nextflow](https://pubmed.ncbi.nlm.nih.gov/28398311/)

> Di Tommaso P, Chatzou M, Floden EW, Barja PP, Palumbo E, Notredame C. Nextflow enables reproducible computational workflows. Nat Biotechnol. 2017 Apr 11;35(4):316-319. doi: 10.1038/nbt.3820. PubMed PMID: 28398311.

## Pipeline tools

- ActiveDriverWGS — Zhu H, et al. Mol Cell 2020. doi:10.1016/j.molcel.2019.12.027
- OncodriveFML — Mularoni L, et al. Genome Biol 2016. doi:10.1186/s13059-016-0994-0
- OncodriveCLUSTL — Arnedo-Pac C, et al. Bioinformatics 2019;35(22):4788-4790. doi:10.1093/bioinformatics/btz501; erratum Bioinformatics 2019;35(24):5396. doi:10.1093/bioinformatics/btz588
- CADD v1.7 (functional-impact scores for OncodriveFML; non-commercial terms, supplied by the user) — Schubach M, et al. Nucleic Acids Res 2024. doi:10.1093/nar/gkad989
- MutEnricher — Soltis AR, et al. BMC Bioinformatics 2020. doi:10.1186/s12859-020-03695-z
- IntOGen (hypermutator rule of the cohort filter) — Martínez-Jiménez F, et al. Nat Rev Cancer 2020. doi:10.1038/s41568-020-0290-x
- Empirical Brown's method — Poole W, et al. Bioinformatics 2016. doi:10.1093/bioinformatics/btw438; Brown MB. Biometrics 1975. doi:10.2307/2529826
- ACAT — Liu Y, et al. Am J Hum Genet 2019. doi:10.1016/j.ajhg.2019.01.002; Liu Y, Xie J. J Am Stat Assoc 2020. doi:10.1080/01621459.2018.1554485
- RobustRankAggreg — Kolde R, et al. Bioinformatics 2012. doi:10.1093/bioinformatics/btr709
- Benjamini–Hochberg FDR — Benjamini Y, Hochberg Y. J R Stat Soc B 1995. doi:10.1111/j.2517-6161.1995.tb02031.x
- BCFtools — Danecek P, et al. GigaScience 2021. doi:10.1093/gigascience/giab008
- BEDTools — Quinlan AR, Hall IM. Bioinformatics 2010. doi:10.1093/bioinformatics/btq033
- BEDOPS — Neph S, et al. Bioinformatics 2012. doi:10.1093/bioinformatics/bts277
- csvtk — https://github.com/shenwei356/csvtk
- EBI vcf-validator (vcf_assembly_checker) — https://github.com/EBIvariation/vcf-validator
- Picard — https://broadinstitute.github.io/picard/
- vcf2maf / maf2vcf — https://github.com/mskcc/vcf2maf
- GNU Awk — https://www.gnu.org/software/gawk/
- Ensembl VEP — McLaren W, et al. Genome Biol 2016. doi:10.1186/s13059-016-0974-4
- motifbreakR — Coetzee SG, et al. Bioinformatics 2015. doi:10.1093/bioinformatics/btv470
- AlphaGenome (AVI scores, `--run_alphagenome_avi`) — Avsec Ž, et al. Advancing regulatory variant effect prediction with AlphaGenome. Nature 2026;649:1206–1218. doi:10.1038/s41586-025-10014-0; Cheng J, et al. AlphaGenome Atlas: in silico mutagenesis of the entire human genome improves prioritization and interpretation of non-coding variants. medRxiv 2026 (preprint). doi:10.64898/2026.09.16.26363192
- OpenCRAVAT (`--run_opencravat`) — Pagel KA, et al. Integrated informatics analysis of cancer-related variants. JCO Clin Cancer Inform 2020;(4):310–317. doi:10.1200/CCI.19.00132
- universalmotif — https://bioconductor.org/packages/universalmotif/
- JASPAR — Rauluseviciute I, et al. Nucleic Acids Res 2024. doi:10.1093/nar/gkad1059
- PCAWG non-coding drivers — Rheinbay E, et al. Nature 2020. doi:10.1038/s41586-020-1965-x
- PCAWG consensus somatic mutation calls (validation cohorts; open-tier ICGC data, not redistributed) — ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium. Pan-cancer analysis of whole genomes. Nature 2020;578:82–93. doi:10.1038/s41586-020-1969-6
- Ensembl Regulatory Build — Zerbino DR, et al. Genome Biol 2015. doi:10.1186/s13059-015-0621-5
- GENCODE — Frankish A, et al. Nucleic Acids Res 2023. doi:10.1093/nar/gkac1071
- miRBase (mature miRNA elements) — Kozomara A, Birgaoanu M, Griffiths-Jones S. Nucleic Acids Res 2019. doi:10.1093/nar/gky1141
- tRNAscan-SE 2.0 (GENCODE predicted tRNA genes) — Chan PP, et al. Nucleic Acids Res 2021. doi:10.1093/nar/gkab688
- ENCODE (regulatory context peak files, ENCODE-rE2G and SCREEN V4 files) — ENCODE Project Consortium. Nature 2020. doi:10.1038/s41586-020-2493-4
- ENCODE-rE2G (enhancer-gene links, `--run_enhancer_gene_links`) — Gschwind AR, et al. Nature 2026;657:179-190. doi:10.1038/s41586-026-10781-4
- SCREEN Registry V4 cCREs (`--run_ccre_overlay`) — Moore JE, et al. Nature 2026. doi:10.1038/s41586-025-09909-9
- COSMIC (Non-Coding Variants; user-supplied, `--run_cosmic_context`) — Sondka Z, et al. Nucleic Acids Res 2024;52(D1):D1210-D1217. doi:10.1093/nar/gkad986
- COSMIC Cancer Gene Census (when given as `--cancer_gene_list`) — Sondka Z, et al. Nat Rev Cancer 2018;18(11):696-705. doi:10.1038/s41568-018-0060-1
- echtvar — Pedersen BS, et al. Nucleic Acids Res 2023. doi:10.1093/nar/gkac931
- gnomAD v4.1 genomes — Chen S, et al. Nature 2024. doi:10.1038/s41586-023-06045-0; https://gnomad.broadinstitute.org (this tool includes data from the gnomAD v4.1 release)
- ENCODE Blacklist v2 — Amemiya HM, Kundaje A, Boyle AP. Sci Rep 2019. doi:10.1038/s41598-019-45839-z
- GIAB genome stratifications v3.6 — Dwarshuis N, et al. Nat Commun 2024. doi:10.1038/s41467-024-53260-y
- Umap — Karimzadeh M, et al. Nucleic Acids Res 2018. doi:10.1093/nar/gky677
- SigProfilerMatrixGenerator (optional QC) — Bergstrom EN, et al. BMC Genomics 2019. doi:10.1186/s12864-019-6041-2
- SigProfilerExtractor (optional QC) — Islam SMA, et al. Cell Genom 2022. doi:10.1016/j.xgen.2022.100179
- SigProfilerAssignment (optional QC) — Díaz-Gay M, et al. Bioinformatics 2023. doi:10.1093/bioinformatics/btad756

- [MultiQC](https://pubmed.ncbi.nlm.nih.gov/27312411/)

> Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics. 2016 Oct 1;32(19):3047-8. doi: 10.1093/bioinformatics/btw354. Epub 2016 Jun 16. PubMed PMID: 27312411; PubMed Central PMCID: PMC5039924.

## Software packaging/containerisation tools

- [Anaconda](https://anaconda.com)

  > Anaconda Software Distribution. Computer software. Vers. 2-2.4.0. Anaconda, Nov. 2016. Web.

- [Bioconda](https://pubmed.ncbi.nlm.nih.gov/29967506/)

  > Grüning B, Dale R, Sjödin A, Chapman BA, Rowe J, Tomkins-Tinch CH, Valieris R, Köster J; Bioconda Team. Bioconda: sustainable and comprehensive software distribution for the life sciences. Nat Methods. 2018 Jul;15(7):475-476. doi: 10.1038/s41592-018-0046-7. PubMed PMID: 29967506.

- [BioContainers](https://pubmed.ncbi.nlm.nih.gov/28379341/)

  > da Veiga Leprevost F, Grüning B, Aflitos SA, Röst HL, Uszkoreit J, Barsnes H, Vaudel M, Moreno P, Gatto L, Weber J, Bai M, Jimenez RC, Sachsenberg T, Pfeuffer J, Alvarez RV, Griss J, Nesvizhskii AI, Perez-Riverol Y. BioContainers: an open-source and community-driven framework for software standardization. Bioinformatics. 2017 Aug 15;33(16):2580-2582. doi: 10.1093/bioinformatics/btx192. PubMed PMID: 28379341; PubMed Central PMCID: PMC5870671.

- [Docker](https://dl.acm.org/doi/10.5555/2600239.2600241)

  > Merkel, D. (2014). Docker: lightweight linux containers for consistent development and deployment. Linux Journal, 2014(239), 2. doi: 10.5555/2600239.2600241.

- [Singularity](https://pubmed.ncbi.nlm.nih.gov/28494014/)

  > Kurtzer GM, Sochat V, Bauer MW. Singularity: Scientific containers for mobility of compute. PLoS One. 2017 May 11;12(5):e0177459. doi: 10.1371/journal.pone.0177459. eCollection 2017. PubMed PMID: 28494014; PubMed Central PMCID: PMC5426675.
