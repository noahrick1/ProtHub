# NAMD container image

NAMD-specific build/licensing steps. For the general procedure this follows
(and for adding a *different* tool the same way), see `../README.md`.

Builds a single container image that bundles both real `namd3` binary
variants (CPU multicore and CUDA) side by side, for use as ProtHub's
`"namd"` job kind (`prothub/core/namd_jobkind.py`). One image, not two --
`entrypoint.sh` picks which variant to actually put on `PATH` at run time
via `NAMD_VARIANT`, which `namd_jobkind.py` sets explicitly from the
`exec_style` it already knows at script-generation time. Not a runtime
hardware probe: a node can have a GPU physically present without a given
job actually being allocated it, so guessing from the hardware would be
genuinely ambiguous in a way an explicit env var isn't.

## License

NAMD is distributed under the University of Illinois's own license, which
requires that "Licensee agrees to provide the Software only to any other
person or entity who has registered with Illinois." Building and
distributing this image (e.g. pushing it to GHCR for others to pull) needs
that registration/permission secured directly with the NAMD team first.

**ProtHub does not publish this image, and the NAMD tarballs are not part of
this repository** (`dist/` is gitignored). This directory is the recipe for
someone who holds a NAMD license: download the tarballs yourself into `dist/`,
build and push the image to a registry you control, then set
`PROTHUB_NAMD_IMAGE` to its reference. Without it, use the Jobs tab's
**Export folder…** to get a prepared simulation folder for your own NAMD.

## Getting the binary

The NAMD tarball is registration-gated and can't be fetched from a public
URL, so it isn't vendored here or fetched by the Dockerfile. Download your
own licensed copy from `https://www.ks.uiuc.edu/Research/namd/` and place it
at:

```
containers/namd/dist/NAMD_<version>_Linux-x86_64-multicore.tar.gz        # CPU
containers/namd/dist/NAMD_<version>_Linux-x86_64-multicore-CUDA.tar.gz   # GPU
```

`dist/` is gitignored -- the tarball itself must never be committed to this
(or any) repository, license question aside: a binary artifact this large
has no reason to live in git history.

## Building

```
docker build \
  --build-arg NAMD_TARBALL_CPU=NAMD_3.0.3_Linux-x86_64-multicore.tar.gz \
  --build-arg NAMD_TARBALL_CUDA=NAMD_3.0.3_Linux-x86_64-multicore-CUDA.tar.gz \
  -t prothub-namd:latest containers/namd
```

Adjust the tarball filenames to whatever version you actually downloaded --
they only need to match the `--build-arg` values, extraction is generic
(`tar --strip-components=1`, so it doesn't care what the top-level directory
inside either tarball is named). Both build args are required -- the image
is built as one unit, not incrementally.

## What this image does and doesn't contain

`namd3` (+ its runtime shared libraries) in two variants -- `/opt/namd/cpu/`
(multicore) and `/opt/namd/cuda/`, plus `entrypoint.sh`. The vendored
simulation-setup pipeline (`prothub/resources/namd_engine/`) is **not**
baked in here; it's bind-mounted into the container at run time as part of
the staged job directory, exactly as it always was for a bare-host NAMD
run. This keeps the image itself small and means an engine-pipeline change
never requires rebuilding/republishing the image.

## Multi-node MPI

`exec_style="multi_node_mpi"` runs `mpirun namd3` *inside* this same
container (Apptainer/Singularity's own "bind model" for MPI -- bind-mounting
the host's MPI installation into the container so the containerized
`mpirun`/`namd3` use the host's real network fabric drivers). This is real,
standard Apptainer functionality, but genuinely site-dependent: it only
works if this image's own MPI is ABI-compatible with whatever MPI stack the
target cluster's `ClusterTarget.modules` load. Untested in this exploration
branch (no real multi-node cluster access) -- treat it as a documented,
unverified capability, not a proven one, until it's actually been run
against a real multi-node allocation.
