# ============================================================
# racon 1.5.0-bounded, compiled from source for amd64 and arm64
# ============================================================
# A stage of its own: only the binary and the licences go into the image (COPY
# --from=racon below). The patch leaves out alignment work that cannot change
# the result; docs/code-overview.md (step 05) says when that saves time. racon
# and its libraries have the versions that racon's own build file names, fixed
# by commit. After a change here, compare step 05 of a real run with the
# results of the previous image, file by file.
#
# -march is a fixed level and never "native", which would tie the image to the
# processor it was built on: AVX2 on amd64, as in the bioconda package used
# until v1.2.10, and plain ARMv8 on arm64, so that racon also runs in Docker
# Desktop on Apple Silicon.
FROM mcr.microsoft.com/devcontainers/base:ubuntu-22.04 AS racon
RUN apt-get update && apt-get install -y --no-install-recommends g++ patch zlib1g-dev
WORKDIR /build
COPY .devcontainer/build/racon-1.5.0-bounded.patch ./
RUN set -e; \
    get() { mkdir "$1"; curl -fsSL "https://github.com/$2/archive/$3.tar.gz" | tar -xz -C "$1" --strip-components=1; }; \
    get racon       lbcb-sci/racon     a2cfcac281d312a73912a97d6d960404f516c389; \
    get spoa        rvaser/spoa        464ec7d0bcf3f3f9d4734b943cc237432f6bbfdf; \
    get bioparser   rvaser/bioparser   1a7be4f57967a6d7446fb5ec0b9bd33f517f60c1; \
    get biosoup     rvaser/biosoup     38181f09854ff42cbd9632200a2ec9fb37a4b7b6; \
    get edlib       martinsos/edlib    ec2310eda1841ab48c14cd3d866778a4f5eb1491; \
    get thread_pool rvaser/thread_pool 6af80b2862dc95d596a645af8d0aedfa2259a62e; \
    patch -d racon -p1 < racon-1.5.0-bounded.patch; \
    case "$(uname -m)" in x86_64) march=x86-64-v3 ;; aarch64) march=armv8-a ;; esac; \
    g++ -std=c++11 -O3 -DNDEBUG -march="$march" -w -DVERSION='"1.5.0-bounded"' \
        -Iracon/src -Ispoa/include -Ibioparser/include -Ibiosoup/include \
        -Iedlib/edlib/include -Ithread_pool/include \
        racon/src/main.cpp racon/src/logger.cpp racon/src/polisher.cpp \
        racon/src/overlap.cpp racon/src/sequence.cpp racon/src/window.cpp \
        edlib/edlib/src/edlib.cpp \
        spoa/src/alignment_engine.cpp spoa/src/graph.cpp \
        spoa/src/sisd_alignment_engine.cpp spoa/src/simd_alignment_engine_dispatcher.cpp \
        -lz -lpthread -o racon-bounded
# The licence of every part must go with the binary.
RUN mkdir licences; for part in racon spoa bioparser biosoup edlib thread_pool; do \
        cp $part/LICENSE licences/$part.txt || exit 1; \
    done
# The build stops here when this racon gives other sequences than the original.
COPY tests/check_racon.sh tests/
COPY tests/data/racon/ tests/data/racon/
RUN bash tests/check_racon.sh ./racon-bounded 1.5.0-bounded

FROM mcr.microsoft.com/devcontainers/base:ubuntu-22.04

# Locale + bioinformatics system packages
RUN apt-get update && apt-get install -y --no-install-recommends \
    locales \
    ncbi-blast+ \
    tmux \
    && sed -i '/en_US.UTF-8/s/^# //' /etc/locale.gen \
    && locale-gen en_US.UTF-8 \
    && apt-get clean && rm -rf /var/lib/apt/lists/*
ENV LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8

# ============================================================
# Miniforge (conda/mamba) — community installer, no licensing issues
# ============================================================
RUN arch=$(uname -m) \
    && curl -fsSL "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-${arch}.sh" \
       -o /tmp/miniforge.sh \
    && bash /tmp/miniforge.sh -b -p /opt/miniforge \
    && rm /tmp/miniforge.sh
ENV PATH="/opt/miniforge/bin:$PATH"

# ============================================================
# seqkit v2.9.0
# ============================================================
RUN ARCH=$(dpkg --print-architecture) \
    && wget -q "https://github.com/shenwei356/seqkit/releases/download/v2.9.0/seqkit_linux_${ARCH}.tar.gz" \
       -O /tmp/seqkit.tar.gz \
    && tar -xzf /tmp/seqkit.tar.gz -C /usr/local/bin/ \
    && rm /tmp/seqkit.tar.gz

# ============================================================
# longread_umi conda environment
# ============================================================
# perl is pinned with parallel: under conda-forge perl 5.44.0, every
# `parallel --pipe` block writer (step 04 UMI binning) dies with glibc
# "munmap_chunk(): invalid pointer" (SIGABRT, core dump) after writing its
# block. Output stayed complete in tests, but parallel ignores that child's
# exit status, so the pin keeps the perl of the v1.2.1 image (and of the
# current dev container images).
# Available for linux-64 and linux-aarch64. Check: tests/test_docker_image.sh
RUN mamba create -y -n longread_umi -c conda-forge -c bioconda \
    parallel=20260122 \
    perl=5.32.1 \
    minimap2=2.28 \
    gawk=5.3.1 \
    cutadapt=4.9 \
    bwa=0.7.18 \
    samtools=1.20 \
    vsearch=2.30.4 \
    && mamba clean -afy

COPY --from=racon /build/racon-bounded /opt/miniforge/envs/longread_umi/bin/racon
COPY --from=racon /build/licences/ /opt/miniforge/envs/longread_umi/share/licenses/racon/
RUN bash -c 'source activate longread_umi \
    && [ "$(command -v racon)" = "$CONDA_PREFIX/bin/racon" ] \
    && version=$(racon --version) \
    && [ "$version" = 1.5.0-bounded ]'

# Install L3Rseq's bundled longread_umi scripts (modified from upstream)
COPY longread_umi_L3Rseq/ /tmp/longread_umi_L3Rseq/
RUN bash -c "source activate longread_umi \
    && cp -r /tmp/longread_umi_L3Rseq \$CONDA_PREFIX/longread_umi \
    && find \$CONDA_PREFIX/longread_umi/ -name '*.sh' -exec chmod +x {} \; \
    && ln -s \$CONDA_PREFIX/longread_umi/longread_umi.sh \$CONDA_PREFIX/bin/longread_umi \
    && rm -rf /tmp/longread_umi_L3Rseq"

# ============================================================
# UMIC-seq conda environment
# ============================================================
RUN mamba create -y -n UMIC-seq -c conda-forge -c bioconda \
    python=3.12.4 \
    biopython=1.83 \
    scikit-bio=0.6.1 \
    tqdm=4.66.4 \
    matplotlib=3.8.4 \
    parallel=20260122 \
    perl=5.32.1 \
    && mamba clean -afy

COPY UMIC-seq_L3Rseq/UMIC-seq_fastq_v2.py /tmp/UMIC-seq_fastq_v2.py
RUN bash -c "source activate UMIC-seq \
    && mkdir -p \$CONDA_PREFIX/UMIC-seq \
    && curl -fsSL https://github.com/fhlab/UMIC-seq/archive/refs/heads/master.tar.gz \
       | tar -xz -C \$CONDA_PREFIX/UMIC-seq --strip-components=1 \
    && gunzip \$CONDA_PREFIX/UMIC-seq/example/example_clusterreads.fastq.gz \
    && cp /tmp/UMIC-seq_fastq_v2.py \$CONDA_PREFIX/UMIC-seq/ \
    && rm /tmp/UMIC-seq_fastq_v2.py"

# ============================================================
# analysis — lightweight env for plot_umi_bins.py
# ============================================================
RUN mamba create -y -n analysis -c conda-forge matplotlib numpy \
    && mamba clean -afy

# ============================================================
# cutadaptenv
# ============================================================
RUN mamba create -y -n cutadaptenv -c conda-forge -c bioconda cutadapt=4.9 \
    && mamba clean -afy

# ============================================================
# NanoporeMap conda environment
# ============================================================
RUN mamba create -y -n NanoporeMap -c conda-forge -c bioconda \
    python=3.12.3 \
    minimap2=2.28 \
    bcftools=1.20 \
    samtools=1.20 \
    && mamba clean -afy

RUN bash -c "source activate NanoporeMap \
    && mkdir -p \$CONDA_PREFIX/NanoporeMap/Refs"

# ============================================================
# LoFreq conda environment
# lofreq 2.1.5 may lack an arm64 bioconda build; fall back to
# pip install (builds from source via htslib bundled in the wheel).
#
# bcftools is named in BOTH commands. A version given only to `mamba create`
# is not kept by the later `mamba install lofreq`: the old `bcftools=1.21`
# became 1.24 (htslib 1.24) on fresh builds, while the v1.2.1 image has 1.21
# (htslib 1.23.1). 1.24 is the version the step-08 checks were run with
# (tests/test_docker_image.sh). The last two commands stop the build if the
# pin did not hold or lofreq is missing.
# ============================================================
RUN mamba create -y -n LoFreq -c conda-forge -c bioconda \
    bcftools=1.24 \
    python=3.12 \
    && (mamba install -y -n LoFreq -c conda-forge -c bioconda lofreq=2.1.5 bcftools=1.24 \
        || /opt/miniforge/envs/LoFreq/bin/pip install lofreq) \
    && mamba clean -afy \
    && /opt/miniforge/envs/LoFreq/bin/bcftools --version | head -1 | grep -qx 'bcftools 1\.24\(\.[0-9]*\)\?' \
    && /opt/miniforge/envs/LoFreq/bin/lofreq version

# ============================================================
# Entrez conda environment
# Not used by the pipeline itself, but useful for fetching reference
# sequences from NCBI (e.g., efetch -db nucleotide -id ... -format fasta).
# ============================================================
RUN mamba create -y -n Entrez -c conda-forge -c bioconda \
    entrez-direct=22.4 \
    && mamba clean -afy

# ============================================================
# l3rseq_py — Python development env (pipeline modernization)
# Houses the algorithmic core (cigar/walk/variants/splice modules under
# src/l3rseq/) and dev tooling. pysam/pyranges/snakemake support the
# Phase 1b BAM I/O layer and the Phase 2 Snakefile wrapping the existing
# bash steps. Kept separate from pipeline-tool envs to avoid conflicts
# with longread_umi / NanoporeMap / etc.
#
# Loose version pins (>=) so conda picks the latest patch available at
# build time, since this image is rebuilt over months and the floor
# versions are what we tested against.
# ============================================================
RUN mamba create -y -n l3rseq_py -c conda-forge -c bioconda \
    python=3.12 \
    'pysam>=0.22' \
    'biopython>=1.84' \
    'pyranges>=0.1' \
    'snakemake-minimal>=8' \
    'pandas>=2' \
    'scipy>=1.13' \
    'pytest>=8' \
    'pytest-cov>=5' \
    'ruff>=0.6' \
    'mypy>=1.11' \
    && mamba clean -afy

# ============================================================
# Node.js (for IGV.js alignment viewer)
# ============================================================
RUN curl -fsSL https://deb.nodesource.com/setup_24.x | bash - \
    && apt-get install -y --no-install-recommends nodejs \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

# ============================================================
# Chromium libs (for Puppeteer headless screenshots / dev testing)
# Puppeteer downloads its own Chrome; we just need the shared libs.
# ============================================================
RUN apt-get update && apt-get install -y --no-install-recommends \
    fonts-liberation \
    libatk-bridge2.0-0 libatk1.0-0 libcups2 libdbus-1-3 \
    libdrm2 libgbm1 libnspr4 libnss3 libxcomposite1 \
    libxdamage1 libxfixes3 libxrandr2 libxkbcommon0 libpango-1.0-0 \
    libcairo2 libasound2 libxshmfence1 xdg-utils \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

# Data mount points for bind-mounted input/output
RUN mkdir -p /data/input /data/output && chmod 777 /data/output

# Allow arbitrary UIDs (from --user flag) to read conda environments
RUN chmod -R a+rX /opt/miniforge

# Add L3Rseq to PATH so it's callable without full path in docker run
ENV PATH="/workspace:$PATH"

# Pipeline code — standalone docker run / docker compose without workspace bind mount.
# In devcontainers the workspace bind-mount masks this layer, so a path missing
# here only breaks standalone users. Every top-level path the dispatcher reads
# via $SCRIPT_DIR must be COPYed here AND allowlisted in .dockerignore
# (enforced by tests/python/test_docker_packaging.py). src/ holds the Python
# step 09 / step 11 / --config-file code (missing in v1.2.0-v1.2.1).
WORKDIR /workspace
COPY L3Rseq config.sh ./
COPY scripts/ scripts/
COPY src/ src/
COPY UMIC-seq_L3Rseq/ UMIC-seq_L3Rseq/
COPY resources/ resources/
COPY igv_viewer/ igv_viewer/
# The UMI scripts are installed once, in the conda environment above. The
# tests call them by their path in the repository, which is this link.
RUN ln -s /opt/miniforge/envs/longread_umi/longread_umi longread_umi_L3Rseq
RUN cd igv_viewer && npm install --silent

# Initialize conda for the vscode user
USER vscode
RUN conda init zsh bash
