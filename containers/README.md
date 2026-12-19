# Adding a containerized tool to ProtHub's Jobs tab

This is the standard procedure for wiring a new external program into the
Jobs tab as its own "job kind" — staged, run (locally or on an HPC cluster),
monitored, and pulled back, the same way NAMD, Boltz-2 and GROMACS already
are. It exists so the pattern behind those doesn't have to be reverse-engineered
from `docs/DEVELOPMENT_NOTES.md`'s milestone history (M24–M31) every time a new
tool gets added.

Read this top to bottom once; after that, use §8's checklist and copy
whichever of these is the closest match for your tool:

- `containers/boltz2/`: a redistributable tool installed from a package index.
- `containers/gromacs/`: a redistributable tool compiled from source in the
  `Dockerfile` (pinned, checksum-verified release; CPU and CUDA variants side by
  side), with its own README.
- `containers/namd/`: a tool whose binary is licensed and has to be supplied by
  the user (§7).

## 0. Do you need any of this at all?

If your tool already has a public container image and needs no input
files/generated config beyond a shell command, **you don't need to write any
code**. The Jobs tab's generic "container" job kind
(`core/container_jobkind.py`) already runs an arbitrary
`apptainer exec --nv docker://<image> <command>` on the connected resource —
just type the image ref and command into its section. Only build a dedicated
job kind (the rest of this document) when the tool needs structured inputs
(a sequence, a structure file, per-run parameters), needs its outputs
recognized and offered back into ProtHub (load a predicted structure, chain
a trajectory), or needs resource requirements (`needs_gpu`, `min_cpus`) that
a plain "container job" has no way to express.

## 1. The moving pieces

Everything HPC-side is job-kind-agnostic and lives in `core/hpc_engine.py`
(local staging), `core/hpc.py` (SSH/SFTP/sbatch/squeue), `core/hpc_cluster.py`
(cluster-script templating), `core/job_status.py` (status/output contract).
None of those files know anything about NAMD or Boltz-2 specifically — they
only consume a `StagePlan` and a `JobKind` (both `core/hpc_jobkind.py`). A new
tool is: an image, a small `core/<tool>_jobkind.py` producing those two
objects, one registration call, and — optionally — a UI section.

```
containers/<tool>/
  Dockerfile        the image
  entrypoint.sh      status.json contract + actually runs the tool
  dist/              (only if the tool's binary is licensed, see §7 — gitignored)
  README.md          (only if there's something tool-specific to say, e.g. licensing steps)

prothub/core/<tool>_jobkind.py
  <Tool>Project        a plain dataclass: whatever fields the UI needs to fill in
  validate_project()   -> List[str] of problems, [] means ready to run
  _plan_stage()         (project, ClusterTarget) -> hpc_jobkind.StagePlan
  register()            JK.register(JK.JobKind(...))

prothub/core/hpc_engine.py
  one new `<tool>_jobkind.register()` call, in the desired job-kind-picker order

prothub/ui/panels/jobs_panel.py + prothub/ui/controllers/hpc_controller.py
  (only if the tool needs its own input fields — see §6)
```

## 2. The image

Base it on the tool's own recommended CUDA/runtime image (`nvidia/cuda:*` for
anything GPU-bound). Two rules that already cost real debugging time on
Boltz-2's image, worth applying from the start:

- `ENV DEBIAN_FRONTEND=noninteractive` before any `apt-get install` — without
  it, a package that touches debconf (tzdata, locales) blocks forever on a
  prompt with no TTY attached, which looks exactly like a hung build.
- Pick `-runtime` unless the tool genuinely needs `nvcc`/system CUDA headers
  at run time. It usually doesn't, even if it JIT-compiles GPU kernels
  (Triton bundles its own headers and links against the driver `--nv`
  injects at run time) — installing a plain `build-essential`/`python3-dev`
  is normally the actual fix for "no compiler", not the ~4 GB `-devel` base.
  Don't reach for `-devel` defensively; verify what's actually missing first
  (`containers/boltz2/Dockerfile`'s own comment walks through exactly this).

Weights/model-checkpoint downloads: don't fetch them at build time even if
that seems more "self-contained." A build-time warmup prediction to force a
multi-GB checkpoint download once measurably thrashed the machine building
it (real swap exhaustion, not a hypothetical) and Apptainer/Singularity
mounts a SIF image read-only at run time anyway, so anything written to a
fixed in-image path fails outright the first real run. Let the tool download
its own weights into `$HOME` (Apptainer auto-bind-mounts it read-write by
default) on first use instead.

`ENTRYPOINT ["/opt/<tool>/entrypoint.sh"]` — always an entrypoint script, not
a bare binary invocation, so the status contract in §5 has somewhere to live.

Put `LABEL org.opencontainers.image.source="https://github.com/noahrick1/ProtHub"`
in the Dockerfile (every image here has it). GitHub links a published
container package to a repository only through this label: without it the
package is not listed under the repo, and publishing it as public does not fix
that.

## 3. Input handling

`StagePlan` gives you three ways to get something into the directory the
container will see as its own working directory (bind-mounted 1:1, both for
a local run and a pushed remote one — a relative path in a generated file or
in `cluster_invocation`'s own command is exactly what the container sees at
`./`):

| Field | Use for |
|---|---|
| `copy_files: [(source_path, dest_relpath), ...]` | An existing file the project already has — a structure, a template, a parameter file (Boltz-2's `template_path`, NAMD's `psf_path`/`pdb_path`) |
| `copy_trees: [(source_dir, dest_relpath), ...]` | A whole directory to bind-mount rather than bake into the image — NAMD's vendored `02_Simulation_Setup/` pipeline is bind-mounted this way specifically so changing it never requires an image rebuild |
| `generated_files: {dest_relpath: text}` | Text ProtHub itself builds from the project object — Boltz-2's `job.yaml`, NAMD's workflow shell script |

Build validation (`validate_project`) *before* staging, not inside
`_plan_stage` — return a list of human-readable problem strings; an empty
list is the "ready" signal `HpcController._on_run_<tool>_job` checks before
calling `stage_project`. Reject the impossible early (missing required
field, wrong file extension the tool can't read) rather than letting the
container discover it minutes into a queued Slurm job.

## 4. Output handling

Declare what a finished run produces once, at registration time, as
`JobKind.outputs: List[JobOutputSpec]` — never sniff a pulled-back directory
after the fact to guess what's in it.

```python
JK.JobOutputSpec(
    key="structure", kind="structure", label="Predicted structure",
    discover=JK.glob_output("results/<tool>_output.cif"),
)
```

- `kind` is a fixed vocabulary the UI already knows what to do with —
  `"structure"` (offered to load into the Structures panel), `"trajectory"`
  (chained onto an already-loaded topology), `"file"` (copied back, left
  alone). Don't invent a fourth.
- `discover(run_dir, job_name) -> List[Path]` — `JK.glob_output(pattern)`
  covers the common fixed-pattern case; write a real function only when the
  layout needs it (NAMD's restart-numbered, per-stage trajectory files).
  Return `[]`, not an error, when nothing has been produced yet (a normal
  state for a still-running or failed job).
- **Get the real output path from the tool's own actual behavior, not its
  docs** — Boltz-2's own docs page didn't mention the `boltz_results_<stem>/`
  wrapping directory its CLI actually creates; the first declared glob came
  back empty against a genuine completed run until that was corrected
  against the real pulled directory. Confirm the pattern against one real
  run before considering the output spec done.

`job_status.collect_outputs(kind, run_dir, job_name)` resolves every declared
spec generically after a pull — this needs no job-kind-specific code on the
Python side at all once `outputs` is declared correctly.

## 5. Running & monitoring on HPC

**Don't hand-write an `apptainer exec` line.** Build a
`core.container_jobkind.ContainerJobSpec(image_ref, command, bind_paths=[], env={})`
and call `invocation_for(spec)` — this is the one place that knows the
`command -v apptainer || command -v singularity` runtime-name detection (site
binary naming genuinely varies) and the unconditional `--nv` flag (a safe
no-op without a GPU present, real GPU access when one is). Pass that
callable as `StagePlan.cluster_invocation`.

`core.hpc_cluster.generate_cluster_script(target, cluster_invocation, *,
containerized=, needs_gpu=, min_cpus=)` renders the rest — the `#SBATCH`
preamble from the user's `ClusterTarget` (account/partition/walltime/GPU
count/modules, all user-configured, never hardcoded to one site) plus your
job kind's own tail. Three `StagePlan` fields shape that preamble instead of
your job kind needing to template it directly:

- **`containerized=True`** for essentially every container-backed kind: it
  drops the target's host module-load list (a NAMD-era artefact — the image
  already carries the software) and NAMD's own `SLURM_CPU_BIND=none` tweak.
  Rendering an unrelated NAMD module into a different tool's script is
  exactly the bug this flag exists to prevent.
- **`needs_gpu=True`** if the tool cannot run at all without one (Boltz-2:
  PyTorch Lightning aborts outright on CPU). Forces `#SBATCH --gres=gpu:1`
  even when the target preset itself specifies no GPU count — don't depend
  on the user remembering to set it on every target they might run this on.
  Always `--gres=gpu:<spec>`, never the newer `--gpus=<spec>`: confirmed
  directly against a real site whose Slurm predates `select/cons_tres` and
  rejects `--gpus` outright, and `--gres` is universally understood GRES
  syntax, so it's the portable choice everywhere, not a site-specific one.
- **`min_cpus=N`** as a floor (the target's own larger value still wins) for
  a tool whose behavior degrades on a bare 1-CPU allocation — a Python
  `DataLoader` with worker subprocesses is the concrete case that motivated
  this (PyTorch's own warning: "might get DataLoader running slow or even
  freeze" on a 1-CPU cgroup with `num_workers=2`), and a 1-CPU request also
  gets minimal per-job memory on a `DefMemPerCPU` scheduler.

### Where a run lives

A run is written to `<work_dir>/<job kind key>/<run name>/` on the connected
resource (for example `namd/test_equi`, `boltz2/my_prediction`). ProtHub checks
whether the job-kind folder exists when a job is launched and creates it if
not; the Runs list reads only the folders named after registered job kinds, so
the `containers/` folder and anything else in the work directory is never
mistaken for a run. The `key` you give your `JobKind` is therefore also the folder
name users see: choose a short, folder-safe name and keep it stable, since
renaming it would orphan the runs already under the old name.

### The status.json contract

The entrypoint script — not ProtHub, not Slurm's own exit code — decides and
reports success/failure, because it has zero-latency access to whatever log
the tool actually produces, and a batch script's own exit code has already
proven untrustworthy once (NAMD's un-containerized invocation swallowed a
FATAL ERROR's real exit status behind its own `|| echo ...` fallback, leaving
Slurm's COMPLETED state meaningless — see `job_status.py`'s module
docstring for the full incident). Every container-backed entrypoint
maintains, in its own current working directory (already the staged/pulled
job directory, locally and remotely, via Apptainer's default bind
behavior — no extra `--bind` needed):

```json
{"state": "running"|"completed"|"failed", "message": "...", "updated_at": "<ISO8601>"}
```

`state` is the only field the Python side branches on; `message` is shown to
the user as-is (make it a real progress string — "Predicting structure
(recycle 2/3)", not a static "running"); `updated_at` isn't consumed yet but
costs nothing to write correctly.

The shape every entrypoint follows (see `containers/boltz2/entrypoint.sh` for
the short version, `containers/namd/entrypoint.sh` for one that also derives
its own verdict from log content rather than trusting the tool's exit code):

1. `set -uo pipefail` — **never `-e`**. The whole point is writing a
   `"failed"` status when the tool fails; `-e` would kill the script before
   it gets there.
2. Write `status.json` state `"running"` immediately, before the tool starts.
3. Start a backgrounded tracker: `while :; do <read the tool's own log>;
   write_status running "<latest line/stage>"; sleep 5; done &` — this is
   what makes the Jobs tab's live message meaningful instead of static
   "running" for the job's whole duration.
4. Run the tool, capture its real exit code (`RC=$?` on the very next line —
   nothing in between).
5. Kill the tracker (`kill "$TRACKER_PID"; wait "$TRACKER_PID" 2>/dev/null`).
6. Write the final `"completed"`/`"failed"` status from the tool's own real
   exit code if it's trustworthy (most well-behaved CLIs, Boltz-2 included),
   or from parsing its log for a real completion/failure marker if it isn't
   (NAMD's case — a FATAL ERROR is only visible in the log text). `exit`
   with a matching code either way, since Slurm's own accounting still wants
   a real one even though ProtHub itself now reads `status.json` instead.

Use `$BASHPID`, not `$$`, in any temp-file name the tracker's own writes use
— `$$` reports the top-level script's PID even from inside a backgrounded
subshell, so the main script's initial/final writes and the tracker's
periodic ones can otherwise race on the same temp filename (a real collision
this pattern hit once, not a hypothetical).

`job_status.local_job_status`/`remote_job_status` are what the Jobs tab polls
— a missing file means "not started yet" (`state="unknown"`), never an
error, so a queued-but-not-launched job reads correctly with nothing tool-kind-specific.

### Getting a "Download" button for free

Set `JobKind.image_ref` to your image's fixed ref, and set `use_sif=True` on the `ContainerJobSpec` your
`plan_stage` builds. The kind then gets a **Download** button in the Jobs tab's job-kind list, and stays
grey and unselectable until its image is on the connected resource. Every registered kind with `image_ref`
is handled generically (`HpcController._container_refs()`); nothing to build.

How it works (`core/image_pull.py`): each resource keeps its images in the visible folder
`<work_dir>/containers/`, one `<name>.sif` per image (the name is the sanitized image ref) and, beside it,
`<name>.download/` with that download's script and log. Connecting to a resource, or switching
resource or work directory, lists that folder and shows which images are there, with their sizes and a
**Delete** button. **Download** sends a one-line pull to the resource (by default detached on the login node
over SSH; optionally a small Slurm job; a subprocess locally) that writes
`<name>.sif.part` and renames it to `<name>.sif` only when the pull succeeded, so an existing `.sif` is a
complete image; while it runs, the row shows its progress. A job then runs that file
(`"$PROTHUB_CONTAINER_DIR/<name>.sif"`, with the variable defined by every generated cluster script), so it
never pulls at run time. The download route has not yet been run end to end on a
real cluster, so check it (a real **Download** on a real resource, then a run of
the kind) before relying on it for a new image; a resource's saved target can be switched
from the login-node route to the Slurm one with `pull_method` (`"login"` or `"job"`) in its JSON.
Leave `image_ref` as `None` only for a kind with no single fixed image of its own
(the generic "container" kind: the image is user-typed per project, has no download step, and is always
selectable).

## 6. UI wiring — only if the tool needs its own inputs

Skip this section entirely if §0 already covers your tool. Otherwise, three
small, mechanical additions:

1. **`jobs_panel.py`**: one `CollapsibleSection` for the tool's own fields
   (a `QPlainTextEdit`, file pickers, whatever the project dataclass needs),
   registered via `self._scope_to_job_kinds(section, {"<tool>"})` so it's
   only visible when that job kind is selected in the picker — this is the
   *only* place a job kind's own config visibility is decided; nothing else
   needs an `if kind == "<tool>"` branch.
2. **`hpc_controller.py`**: one branch in `_build_current_project()`
   constructing your `<Tool>Project` from the panel's current field state;
   one `_on_run_<tool>_job()` (validate → `_run_staged_job`); and one more
   explicit branch for it in `_on_run_simulation()`'s own kind dispatch
   (deliberately no unconditional trailing `else` there, so a kind that
   forgets to add its branch fails loudly instead of silently reusing
   another kind's project/validation shape).
3. **`hpc_engine.py`**: add `<tool>_jobkind.register()` to the explicit,
   ordered registration list (this also decides the job-kind picker's
   left-to-right order — it is *not* import order; two job kinds importing
   `container_jobkind` for its shared building blocks would otherwise
   register it first regardless of what order this file lists its own
   imports in, a real bug this explicit-call pattern exists to prevent).

## 7. Licensing — pick the matching pattern

**Redistributable license (MIT/BSD/Apache-2.0/…) — Boltz-2's pattern.**
The Dockerfile installs the tool from its own public package index
(`pip install`, `apt`, a public download URL) with no extra input needed.
Buildable by anyone, including CI, from the Dockerfile alone.
`.github/workflows/build-containers.yml` builds and pushes this kind of
image on every push to `main` touching `containers/**`, using the runner's
own `GITHUB_TOKEN` — no PAT, no manual `docker push` needed as the normal
path (a local `docker push` needs its own `write:packages`-scoped
credential and, for an image this size, has real potential to thrash a
laptop during the build — CI is the supported route, not a fallback).

**Registration-gated or otherwise non-redistributable — NAMD's pattern.**
The binary itself is *never* fetched by the Dockerfile and *never*
committed to the repository, regardless of whether it's technically
possible to script the download — see `containers/namd/README.md` for the
concrete license text and the exact registration step this assumes is
already secured. Concretely:
- The tarball/binary is dropped by hand into `containers/<tool>/dist/`,
  which must be gitignored (the general rule `containers/*/dist/` already
  covers a new tool automatically — no per-tool `.gitignore` edit needed).
- The Dockerfile takes it via `COPY dist/<file> ...` (optionally parameterized
  with `ARG`s, as NAMD's two binary variants are), never a `curl`/`wget` of a
  gated URL.
- Document the license text and the exact registration/permission step in
  `containers/<tool>/README.md` — don't assume it's obvious later whether
  redistributing the built image is actually covered.
- In `build-containers.yml`, leave that tool's job `if: false` (see NAMD's
  own entry) until a real secret-based fetch step exists — CI has no
  standing permission to download a gated binary on your behalf, and a
  build step that silently no-ops on a missing file is worse than one that's
  visibly disabled.

Either way, the *image* that gets published to `ghcr.io` bundles a real
binary and is what actually runs — being explicit in `containers/<tool>/README.md`
about which license class applies is what makes it safe to keep publishing
that image later without re-deriving the question each time.

## 8. Checklist

- [ ] Does the generic "container" job kind already cover this? (§0) If yes, stop here.
- [ ] `containers/<tool>/Dockerfile` — noninteractive apt, `-runtime` unless proven otherwise needed, no build-time weight/model warmup, and the `org.opencontainers.image.source` label (§2).
- [ ] `containers/<tool>/entrypoint.sh` — status.json contract (§5), `set -uo pipefail`, tracker loop, real exit code.
- [ ] Which licensing pattern (§7)? Redistributable → nothing extra. Gated → `dist/` + `containers/<tool>/README.md` + `if: false` CI job.
- [ ] `prothub/core/<tool>_jobkind.py` — Project dataclass, `validate_project`, `_plan_stage` -> `StagePlan` (`copy_files`/`copy_trees`/`generated_files` for inputs, `containerized`/`needs_gpu`/`min_cpus` for resource shaping), `outputs`, `register()`.
- [ ] Confirm the real output path/filename against one actual completed run, not just the tool's docs.
- [ ] `hpc_engine.py` — add the `register()` call, in the desired picker order. The kind's `key` is also its run-folder name (§5), so choose it carefully.
- [ ] `JobKind.image_ref` and `use_sif=True` on the `ContainerJobSpec`, so the kind gets its **Download** button (§5).
- [ ] UI (§6) — only if the tool needs its own input fields beyond image+command.
- [ ] `.github/workflows/build-containers.yml` — add the build/push job (mirror Boltz-2's; NAMD's `if: false` variant for a gated binary).
- [ ] `tests/test_hpc.py` — validation edge cases, `_plan_stage`'s real StagePlan shape, a `stage_project()` end-to-end round trip (see `test_boltz2_jobkind`, `test_container_stage_project`).
- [ ] A real **Download** of the image on a real resource, then a real run on it, before calling it done — every job kind added so far (NAMD, Boltz-2) needed at least one real Rosa run to find something the design alone didn't catch (missing `--nv`, wrong GRES flag, a wrong assumed output path, a DataLoader deadlock, a missing compiler). Budget for it.
