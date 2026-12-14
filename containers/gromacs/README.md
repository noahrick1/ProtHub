# GROMACS container image

Built from the GROMACS project's own official public Docker Hub images
(`gromacs/gromacs`) -- GROMACS is LGPL-2.1, so unlike NAMD this needs no
registration, no gated download, and no `dist/` staging step. Buildable by
anyone, including CI, from `Dockerfile` alone.

One image, both binary variants baked in side by side: a CPU-only build
(`/opt/gromacs/cpu`) and a CUDA-enabled build (`/opt/gromacs/cuda`), copied
in from the upstream `gromacs/gromacs:<tag>` / `gromacs/gromacs:<tag>-cudaX.Y`
images. `entrypoint.sh` picks which one goes on `PATH` via the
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

Not yet built or run-verified against the real upstream tags (see
`Dockerfile`'s own comment) -- the exact tag names and the upstream image's
install prefix/library layout need confirming against a real `docker pull`
and a real cluster run before this is production-trustworthy, the same
"budget for at least one real Rosa run" caveat NAMD and Boltz-2's own
images needed.
