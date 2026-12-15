# GROMACS job-kind container image (see prothub/core/gromacs_jobkind.py).
#
# GROMACS is LGPL-2.1, so unlike NAMD nothing here is registration-gated:
# this Dockerfile builds the pinned release tarball from ftp.gromacs.org and
# is buildable by anyone, including CI, from this file alone (no `dist/`
# staging step). It is built from source because the official
# `gromacs/gromacs` Docker Hub images stopped at 2022.2 (CUDA 11.6).
#
# One published image with both binary variants baked in side by side
# (/opt/gromacs/cpu and /opt/gromacs/cuda), not two tags: which one a run
# needs is known exactly by gromacs_jobkind.py at script-generation time
# (from the ClusterTarget's exec_style), and entrypoint.sh switches on
# GROMACS_VARIANT rather than probing node hardware, which would be
# ambiguous -- a node can have a GPU present without the job being
# allocated it.
#
# Both builds use GROMACS's thread-MPI, its own default for a single node.
# Multi-node MPI needs a separate gmx_mpi build and is rejected by
# gromacs_jobkind.py.
#
# The SIMD level is fixed rather than detected: detecting it would bake in
# whatever CPU the image happens to be built on, and a node without that
# instruction set would die with "illegal instruction". AVX2_256 runs on
# every x86-64 node since about 2014. Rebuild with
# `--build-arg GMX_SIMD=AVX_512` (or SSE4.1 for very old nodes) for a
# different target.

ARG GROMACS_VERSION=2024.3
ARG GROMACS_SHA256=bbda056ee59390be7d58d84c13a9ec0d4e3635617adf2eb747034922cba1f029
ARG GMX_SIMD=AVX2_256

# ---------------------------------------------------------------------------
# source tarball, checksum-verified once and shared by both builds
# ---------------------------------------------------------------------------
FROM ubuntu:22.04 AS source
ARG GROMACS_VERSION
ARG GROMACS_SHA256
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends ca-certificates curl \
    && rm -rf /var/lib/apt/lists/*
RUN curl -fsSL -o /gromacs.tar.gz "https://ftp.gromacs.org/gromacs/gromacs-${GROMACS_VERSION}.tar.gz" \
    && echo "${GROMACS_SHA256}  /gromacs.tar.gz" | sha256sum -c - \
    && mkdir /src && tar -xzf /gromacs.tar.gz -C /src --strip-components=1

# ---------------------------------------------------------------------------
# CPU-only build
# ---------------------------------------------------------------------------
FROM ubuntu:22.04 AS build-cpu
ARG GMX_SIMD
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake ca-certificates \
    && rm -rf /var/lib/apt/lists/*
COPY --from=source /src /src
RUN cmake -S /src -B /build \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX=/opt/gromacs/cpu \
        -DGMX_BUILD_OWN_FFTW=ON \
        -DGMX_SIMD=${GMX_SIMD} \
        -DGMX_GPU=OFF \
        -DGMX_MPI=OFF \
        -DBUILD_SHARED_LIBS=ON \
        -DGMXAPI=OFF \
        -DREGRESSIONTEST_DOWNLOAD=OFF \
    && cmake --build /build -j"$(nproc)" \
    && cmake --install /build

# ---------------------------------------------------------------------------
# CUDA build (same options, GPU kernels on)
# ---------------------------------------------------------------------------
FROM nvidia/cuda:12.4.1-devel-ubuntu22.04 AS build-cuda
ARG GMX_SIMD
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends cmake ca-certificates \
    && rm -rf /var/lib/apt/lists/*
COPY --from=source /src /src
RUN cmake -S /src -B /build \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX=/opt/gromacs/cuda \
        -DGMX_BUILD_OWN_FFTW=ON \
        -DGMX_SIMD=${GMX_SIMD} \
        -DGMX_GPU=CUDA \
        -DGMX_MPI=OFF \
        -DBUILD_SHARED_LIBS=ON \
        -DGMXAPI=OFF \
        -DREGRESSIONTEST_DOWNLOAD=OFF \
    && cmake --build /build -j"$(nproc)" \
    && cmake --install /build

# ---------------------------------------------------------------------------
# runtime image: CUDA runtime libraries plus both installs
# ---------------------------------------------------------------------------
FROM nvidia/cuda:12.4.1-runtime-ubuntu22.04
# Links the published package to this repository on GitHub.
LABEL org.opencontainers.image.source="https://github.com/noahrick1/ProtHub"

# Noninteractive: apt-get can otherwise block waiting on a debconf prompt
# with no TTY attached during a `docker build`.
ENV DEBIAN_FRONTEND=noninteractive
# libgomp1: GROMACS's OpenMP threading. bash/coreutils/findutils: the
# generated workflow scripts and the entrypoint.
RUN apt-get update && apt-get install -y --no-install-recommends \
        bash coreutils findutils libgomp1 \
    && rm -rf /var/lib/apt/lists/*

COPY --from=build-cpu /opt/gromacs/cpu /opt/gromacs/cpu
COPY --from=build-cuda /opt/gromacs/cuda /opt/gromacs/cuda

COPY entrypoint.sh /opt/gromacs/entrypoint.sh
RUN chmod +x /opt/gromacs/entrypoint.sh

# Fail the build, not a cluster job, if either install cannot start.
RUN LD_LIBRARY_PATH=/opt/gromacs/cpu/lib:/opt/gromacs/cpu/lib64 /opt/gromacs/cpu/bin/gmx --version \
    && LD_LIBRARY_PATH=/opt/gromacs/cuda/lib:/opt/gromacs/cuda/lib64 /opt/gromacs/cuda/bin/gmx --version

ENTRYPOINT ["/opt/gromacs/entrypoint.sh"]
