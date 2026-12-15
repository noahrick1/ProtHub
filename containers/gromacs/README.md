# GROMACS container image

Built from the pinned GROMACS source release (`gromacs-<version>.tar.gz` from
ftp.gromacs.org, checksum-verified in the `Dockerfile`). GROMACS is LGPL-2.1, so
unlike NAMD this needs no registration, no gated download, and no `dist/`
staging step. Buildable by anyone, including CI, from `Dockerfile` alone. It is
compiled from source because the official `gromacs/gromacs` Docker Hub images
stopped at 2022.2.

One image, both binary variants baked in side by side: a CPU-only build
(`/opt/gromacs/cpu`) and a CUDA-enabled build (`/opt/gromacs/cuda`, CUDA 12.4).
The SIMD level is fixed (`AVX2_256` by default, `--build-arg GMX_SIMD=...` to
change it), not detected on the build machine, so the image does not die with
"illegal instruction" on a node with an older CPU than the builder.
`entrypoint.sh` picks which one goes on `PATH` via the
`GROMACS_VARIANT` environment variable (set by
`prothub/core/gromacs_jobkind.py` from the job's `ClusterTarget.exec_style`),
not by probing the node's hardware at run time.

## Multi-node MPI

Not supported by this job kind, on purpose: real multi-node MPI GROMACS
needs a `gmx_mpi` build and a whole-container `mpirun` launch coordinated
across nodes, neither of which this first cut implements.
`gromacs_jobkind.py` rejects a `ClusterTarget` with
`exec_style == "multi_node_mpi"` outright, with a clear error, rather than
silently staging a job that would run (at best) as a single-node job with
no cross-node parallelism. `single_node` (thread-MPI, GROMACS's own default
for one node) and `gpu` are both supported.

## Status

Built from source and smoke-tested (`gmx --version` for both variants runs as
the last step of the image build). Not yet run against a real cluster job: a
real run on a GPU node is still needed to confirm the CUDA build detects and
uses the device.
