# ===== STAGE 1: Builder =====
FROM ubuntu:24.04 AS builder

# Prevent interactive prompts during installation
ENV DEBIAN_FRONTEND=noninteractive

# Install build dependencies only needed for compilation
RUN apt-get update && apt-get install -y \
    wget \
    git \
    build-essential \
    zlib1g-dev \
    libhts-dev \
    curl \
    && rm -rf /var/lib/apt/lists/*

# Install Rust via rustup (system cargo is too old for v4 lockfiles)
RUN curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y
ENV PATH="/root/.cargo/bin:${PATH}"

# Build Ironthrone
COPY rust /tmp/ironthrone
RUN cd /tmp/ironthrone && \
    cargo build --release

# ===== STAGE 2: Runtime =====
FROM ubuntu:24.04

# Install uv from official image
COPY --from=ghcr.io/astral-sh/uv:latest /uv /uvx /bin/

ENV UV_CACHE_DIR=/tmp/uv-cache
ENV UV_PYTHON_INSTALL_DIR=/tmp/uv-python

# Prevent interactive prompts during installation
ENV DEBIAN_FRONTEND=noninteractive

# Install only runtime dependencies (no build tools)
RUN apt-get update && apt-get install -y \
    wget \
    curl \
    unzip \
    ca-certificates \
    zlib1g \
    libhts3 \
    libgomp1 \
    samtools \
    bcftools \
    tabix \
    bwa \
    python3 \
    python3-venv \
    && rm -rf /var/lib/apt/lists/*

# Create tools directory
RUN mkdir -p /opt/tools

# Install fastp
RUN wget http://opengene.org/fastp/fastp && \
    chmod a+x ./fastp && \
    mv fastp /opt/tools/

# Install ironthrone
COPY --from=builder /tmp/ironthrone/target/release/ironthrone /opt/tools/ironthrone

# Add tools to PATH
ENV PATH="/usr/local/bin:/opt/tools:${PATH}"

WORKDIR /workspace

# Default command
CMD ["/bin/bash"]
