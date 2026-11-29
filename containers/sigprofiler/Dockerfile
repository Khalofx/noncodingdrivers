# SigProfiler runtime of the optional signature QC (`--run_sigprofiler`, nf-core `sigprofiler`).
#
# Replaces the nf-core module's image, whose SigProfilerMatrixGenerator 1.3.5 carries the GRCh38
# checksums of the legacy reference archive: the Alexandrov lab FTP now serves the corrected
# GRCh38 archive, so the in-task genome install failed every chromosome checksum
# (SigProfilerMatrixGenerator issue #262; fixed from 1.4.0, which names the old set GRCh38_Legacy).
#
# requirements.txt is the full lock (pip freeze of the first build). PyTorch, which
# SigProfilerExtractor imports, is the CPU-only wheel. poppler-utils provides pdftoppm for
# pdf2image (SigProfilerAssignment plots); procps provides ps for Nextflow's task metrics.
FROM python:3.12.16-slim-bookworm

LABEL org.opencontainers.image.title="noncodingdrivers-sigprofiler" \
      org.opencontainers.image.version="1.6.1" \
      org.opencontainers.image.description="SigProfilerExtractor 1.6.1, SigProfilerAssignment 1.1.6, SigProfilerMatrixGenerator 1.6.0, sigProfilerPlotting 1.6.0" \
      org.opencontainers.image.licenses="BSD-2-Clause" \
      org.opencontainers.image.source="https://github.com/Khalofx/noncodingdrivers"

RUN apt-get update && apt-get install -y --no-install-recommends procps poppler-utils \
    && rm -rf /var/lib/apt/lists/*

COPY requirements.txt /opt/sigprofiler/requirements.txt
RUN pip install --no-cache-dir --no-deps --extra-index-url https://download.pytorch.org/whl/cpu \
        -r /opt/sigprofiler/requirements.txt \
    && pip check

# Fail the build rather than ship an image whose entry points do not start
RUN SigProfilerMatrixGenerator install --help > /dev/null \
    && SigProfilerExtractor sigprofilerextractor --help > /dev/null \
    && python -c "from SigProfilerAssignment import Analyzer" \
    && pdftoppm -v 2> /dev/null; ps --version

WORKDIR /data
