# Boltz-2 job-kind container image (see prothub/core/boltz2_jobkind.py).
#
# Boltz's own code and weights are MIT-licensed -- "can be freely used for
# both academic and commercial purposes" (github.com/jwohlwend/boltz) -- so
# unlike NAMD, this image is fully self-contained and freely redistributable:
# no bring-your-own-binary step, nothing gitignored, buildable from this
# Dockerfile alone.
# -runtime is enough: boltz[cuda]'s accelerated path (cuequivariance / trifast
# triangular-multiplication kernels) is JIT-compiled by Triton on the first
# real prediction, and a real run on Rosa died there with "RuntimeError:
# Failed to find C compiler". But that is the *only* thing missing -- Triton
# (runtime/build.py) just needs `gcc` (or $CC), Python.h, and its own bundled
# CUDA headers; the actual kernel compile uses Triton's bundled ptxas, not
# nvcc, and it links -lcuda against the host driver that --nv injects at run
# time, not anything from the image. So a C toolchain covers it -- no need for
# the ~4 GB -devel base. (If a future site's --nv doesn't create the
# unversioned libcuda.so symlink, the fix is TRITON_LIBCUDA_PATH, still not
# -devel.)
FROM nvidia/cuda:12.4.1-runtime-ubuntu22.04
# Links the published package to this repository on GitHub.
LABEL org.opencontainers.image.source="https://github.com/noahrick1/ProtHub"

# Noninteractive: apt-get can otherwise block waiting on a debconf prompt
# (tzdata, locales, ...) with no TTY attached during a `docker build` -- a
# real, common cause of a build silently hanging partway through package
# installation, not a hypothetical one to guard against.
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        python3 python3-pip python3-dev build-essential \
    && rm -rf /var/lib/apt/lists/*

# Triton's build step checks $CC before probing PATH, and the error it raised
# on Rosa names this env var explicitly as the fix.
ENV CC=gcc CXX=g++

RUN pip install --no-cache-dir -U "boltz[cuda]"

# Weights are NOT pre-fetched at build time here -- that was the original
# design (see DEVELOPMENT_PLAN.md M27 for the full history: a build-time
# warmup prediction, deliberately CPU-only, to force the download-and-cache
# path so a locked-down compute node with no outbound network access at run
# time wouldn't fail on its first real job), but running it locally means
# actually downloading a multi-GB checkpoint *and* running real inference
# during the build -- real memory/CPU load, not just a slow download, which
# is exactly what it caused on the machine this was first built on. Per
# explicit decision, this build only builds; weights download on the
# container's first real run instead.
#
# No $BOLTZ_CACHE override -- boltz's own default (~/.boltz) is deliberately
# left alone. A fixed in-image path (/opt/boltz_cache) was tried first, on
# the theory that it would be more predictable than depending on whatever
# $HOME resolves to -- but confirmed for real against Rosa (this image's
# actual target), that fixed path is exactly wrong: Apptainer/Singularity
# mounts a SIF image read-only at run time (unlike `docker run`'s writable
# container layer), so `boltz predict` crashed trying to mkdir a cache
# directory inside the image itself (`OSError: [Errno 30] Read-only file
# system: '/opt/boltz_cache'`). $HOME, by contrast, is auto-bind-mounted
# read-write by Apptainer/Singularity by default -- confirmed directly with
# a real write on Rosa -- and is the one thing guaranteed to be a real,
# writable, persistent (and, per this project's own earlier Rosa spike,
# login/compute-node-shared) location on the actual site this runs on.

COPY entrypoint.sh /opt/boltz/entrypoint.sh
RUN chmod +x /opt/boltz/entrypoint.sh

ENTRYPOINT ["/opt/boltz/entrypoint.sh"]
