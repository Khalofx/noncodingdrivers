# Strict demonstration inputs

The original artificial mutations, donor roster, intervals and masks are covered by the repository MIT licence. There are no patient calls, licensed score tables or chain files in this fixture.

The FASTA contains [NC_000005.10](https://www.ncbi.nlm.nih.gov/nuccore/NC_000005.10) bases 1–80,000 from the GRCh38 analysis sequence, uppercased and wrapped at 80 bases. Its index describes this layout. See the [NCBI molecular data policy](https://www.ncbi.nlm.nih.gov/home/about/policies/). Credit the Genome Reference Consortium and NCBI. This reference sequence has separate source terms.

Run `python3 assets/recipes/build_strict_fixture.py /path/to/indexed/GRCh38.fa fresh_demo` with Python 3.11 and pysam. Use chr-prefixed contigs. Each freshly reconstructed asset must match the reviewed SHA256 in lock.json. The demonstration is deterministic and intended only for engineering checks.
