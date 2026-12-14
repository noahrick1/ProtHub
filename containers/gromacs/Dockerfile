# GROMACS job-kind container image (see prothub/core/gromacs_jobkind.py).
#
# GROMACS is LGPL-2.1 and distributed as official, public Docker images
# under `gromacs/gromacs` on Docker Hub (built by the GROMACS team itself,
# one tag per release, separate CPU and CUDA-enabled tags) -- Boltz-2's
# licensing pattern (containers/README.md §7), not NAMD's: nothing here is
# registration-gated, so this Dockerfile is buildable by anyone, including
# CI, from this file alone, with no `dist/` staging step.
#
# One published image, both binary variants baked in side by side (not two
# tags) -- same rationale as containers/namd/Dockerfile: which one a given
# run needs is already known precisely by gromacs_jobkind.py at script-
# generation time (from the exec_style the user picked for that
# ClusterTarget), so there's no reason to make that a second image to
# pull/pin when the real per-run choice is just "which of two directories
# goes on PATH." entrypoint.sh switches on GROMACS_VARIANT (set by
# gromacs_jobkind.py's own ContainerJobSpec.env) rather than probing the
# node's hardware at run time, which would be ambiguous -- a node can have
# a GPU present without the job actually being allocated it.
#
# NOT YET BUILT/run-verified against the real `gromacs/gromacs` tags (no
# Docker/network access in the environment this was authored in) --
# containers/README.md §8's closing item applies here same as it did for
# NAMD/Boltz-2: budget for a real build + a real Rosa run to confirm the
# exact tag names, the official image's own install prefix
# (`/usr/local/gromacs`, GROMACS's own default `CMAKE_INSTALL_PREFIX`) and
# library layout (`lib` vs `lib64`) before trusting this in production.
# Pin exact tags once confirmed -- ":2024.3"/":2024.3-cuda12.4"-style
# placeholders below are the GROMACS project's own documented tagging
# convention, not verified against a real `docker pull` here.

FROM gromacs/gromacs:2024.3 AS cpu
FROM gromacs/gromacs:2024.3-cuda12.4 AS cuda

FROM nvidia/cuda:12.4.1-runtime-ubuntu22.04

# Noninteractive: apt-get can otherwise block waiting on a debconf prompt
# (tzdata, locales, ...) with no TTY attached during a `docker build` -- a
# real, common cause of a build silently hanging partway through package
# installation, not a hypothetical one to guard against.
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        bash coreutils findutils \
    && rm -rf /var/lib/apt/lists/*

COPY --from=cpu /usr/local/gromacs /opt/gromacs/cpu
COPY --from=cuda /usr/local/gromacs /opt/gromacs/cuda

COPY entrypoint.sh /opt/gromacs/entrypoint.sh
RUN chmod +x /opt/gromacs/entrypoint.sh

ENTRYPOINT ["/opt/gromacs/entrypoint.sh"]
