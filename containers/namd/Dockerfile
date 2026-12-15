# NAMD job-kind container image (see prothub/core/namd_jobkind.py).
#
# NAMD's own license requires that "Licensee agrees to provide the Software
# only to any other person or entity who has registered with Illinois" --
# this Dockerfile assumes that permission has been secured (see the email
# exchange this branch was cut to explore), but does NOT itself vendor a
# NAMD binary: the University of Illinois tarball is registration-gated and
# cannot be fetched from a public URL at build time. Place your own
# downloaded tarballs at dist/<NAMD_TARBALL_CPU>/<NAMD_TARBALL_CUDA> (see
# README.md in this directory) before building -- dist/ is gitignored,
# never committed.
#
# One image, both binary variants baked in side by side (not two published
# tags): a CPU multicore build and a CUDA build are genuinely different
# binaries, not a runtime flag on the same one, but which one a given run
# needs is already known precisely by namd_jobkind.py at script-generation
# time (from the exec_style the user picked for that ClusterTarget) -- no
# reason to make that a second image to pull/pin when the real per-run
# choice is just "which of two directories goes on PATH." entrypoint.sh
# switches on NAMD_VARIANT (set by namd_jobkind.py's own
# ContainerJobSpec.env alongside NAMDEXECUTION) rather than probing the
# node's hardware at run time, which would be a real source of ambiguity a
# node can have a GPU present without the job actually being allocated it.
FROM nvidia/cuda:12.4.1-runtime-ubuntu22.04
# Links the published package to this repository on GitHub.
LABEL org.opencontainers.image.source="https://github.com/noahrick1/ProtHub"

# Noninteractive: apt-get can otherwise block waiting on a debconf prompt
# (tzdata, locales, ...) with no TTY attached during a `docker build` -- a
# real, common cause of a build silently hanging partway through package
# installation, not a hypothetical one to guard against.
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        bash tcl coreutils findutils gawk \
    && rm -rf /var/lib/apt/lists/*

ARG NAMD_TARBALL_CPU
ARG NAMD_TARBALL_CUDA
COPY dist/${NAMD_TARBALL_CPU} /tmp/namd-cpu.tar.gz
COPY dist/${NAMD_TARBALL_CUDA} /tmp/namd-cuda.tar.gz
RUN mkdir -p /opt/namd/cpu /opt/namd/cuda \
    && tar -xzf /tmp/namd-cpu.tar.gz -C /opt/namd/cpu --strip-components=1 \
    && tar -xzf /tmp/namd-cuda.tar.gz -C /opt/namd/cuda --strip-components=1 \
    && rm /tmp/namd-cpu.tar.gz /tmp/namd-cuda.tar.gz

COPY entrypoint.sh /opt/namd/entrypoint.sh
RUN chmod +x /opt/namd/entrypoint.sh

ENTRYPOINT ["/opt/namd/entrypoint.sh"]
