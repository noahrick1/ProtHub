#!/usr/bin/env bash
# Run the ProtHub headless test suite. Rendering (WebGL) is not covered — see
# docs/DEVELOPMENT_NOTES.md §4. Usage: ./tests/run_tests.sh
#
# Test files run in parallel (bounded by CPU count) -- they're independent
# processes with no shared fixed paths (everything real goes through
# tempfile.mkdtemp()), so this is safe and cuts wall time roughly to the
# single slowest file instead of the sum of all of them. The former
# monolithic tests/test_ui.py (35 phases in one process, ~157s serial) was
# split by controller (tests/test_ui_session.py, test_ui_structure_repair.py,
# test_ui_system_build.py, test_ui_refinement.py, test_ui_analysis.py,
# test_ui_hpc.py, test_ui_layout.py) specifically so this parallelism has
# something to actually spread across instead of one file being the whole
# suite's tail -- verified directly: the 7 files together run in ~88s
# wall-clock versus ~157s as one file. A change scoped to one controller
# now also only needs `.venv/bin/python tests/test_ui_X.py` for its own
# area, not the full former monolith.
# Output is buffered per file and printed in list order once everything
# finishes, so a failure is still easy to find even though execution order
# isn't left-to-right.
#
# When to run this vs. a single file directly (`<PY> tests/test_X.py`):
# a full run is a few dozen seconds of wall-clock but adds up fast when
# invoked after every small edit -- reserve it for an end-of-task gate, not
# a per-edit habit. Run the whole suite when: (1) the change touches a
# foundational/shared module many things import (app.py, viewer_boot.py,
# settings.py, core/tunables.py, core/assembly.py, core/commands.py,
# ui/main_window.py, ui/theme.py, ui/context.py, or this script itself),
# (2) a file was renamed/moved (repo-wide import paths can silently break),
# (3) the change set spans more than ~6 files in one piece of work, or
# (4) you're closing out a task/feature, not mid-edit. Otherwise: run just
# the test file(s) that actually cover what changed -- grep for the touched
# symbol's other referrers first if a signal/attribute/method name changed,
# and run each of *their* test files too; that's still a handful of files,
# not the whole suite. See docs/DEVELOPMENT_NOTES.md and this repo's Claude
# memory (feedback-testing-policy) for the full reasoning.
set -uo pipefail
cd "$(dirname "$0")/.."

# Runs against the conda `prothub` env by default -- the runtime users actually
# get (Python 3.12, the PyPI PySide6 wheel). PROTHUB_PYTHON=.venv/bin/python
# for the pip-only checkout. Same resolution order as run.sh.
PY=""
for cand in \
  "${PROTHUB_PYTHON:-}" \
  "$(cat .prothub_python 2>/dev/null || true)" \
  "$HOME/anaconda3/envs/prothub/bin/python" \
  "$HOME/miniconda3/envs/prothub/bin/python" \
  "$HOME/miniforge3/envs/prothub/bin/python" \
  "$HOME/mambaforge/envs/prothub/bin/python" \
  ".venv/bin/python"
do
  if [ -n "$cand" ] && [ -x "$cand" ]; then PY="$cand"; break; fi
done
[ -n "$PY" ] || { echo "no interpreter found; set PROTHUB_PYTHON" >&2; exit 1; }
echo "test runtime: $PY"
export PYTHONPATH=.
export QT_QPA_PLATFORM=offscreen
export QTWEBENGINE_CHROMIUM_FLAGS="--no-sandbox --disable-gpu --disable-software-rasterizer --in-process-gpu"

TESTS=(tests/test_settings.py tests/test_tunables.py tests/test_core.py tests/test_selections.py tests/test_merge.py tests/test_transforms.py tests/test_recent_items.py tests/test_pdb_id_dialog.py tests/test_recent_files_dialog.py tests/test_clashes.py tests/test_clash_minimize.py tests/test_hydrogen_minimize.py tests/test_conformers.py tests/test_implicit_membrane.py tests/test_membrane_embed.py tests/test_membrane_download.py tests/test_hydrate.py tests/test_align.py tests/test_normal_modes.py tests/test_rebuild.py tests/test_residue_splice.py tests/test_toppar.py tests/test_trajectory.py tests/test_psf.py tests/test_hetero_renumber.py tests/test_psf_longnames.py tests/test_glycolipid_patch.py tests/test_altlocs.py tests/test_solvent.py tests/test_labels.py tests/test_pdb_header.py tests/test_rcsb_fetch.py tests/test_construct.py tests/test_charmm_stream.py tests/test_openmm_psf.py tests/test_protonation.py tests/test_residue_charge.py tests/test_solvate.py tests/test_cif_convert.py tests/test_io_cif.py tests/test_docking.py tests/test_interactions.py tests/test_interaction_diagram.py tests/test_provenance.py tests/test_mol2.py tests/test_cli.py tests/test_background.py tests/test_stall_watchdog.py tests/test_hpc.py tests/test_repo_hygiene.py tests/test_gromacs.py tests/test_amber_ff.py tests/test_amber_ligand.py tests/test_ui_session.py tests/test_ui_structure_repair.py tests/test_ui_system_build.py tests/test_ui_refinement.py tests/test_ui_analysis.py tests/test_ui_hpc.py tests/test_job_kind_list.py tests/test_ui_containers.py tests/test_ui_gromacs.py tests/test_ui_stage_tick.py tests/test_ui_responsiveness.py tests/test_ui_namd_export.py tests/test_ui_layout.py)

outdir=$(mktemp -d)
# Parallelism: PROTHUB_TEST_JOBS overrides, else all CPUs. Cap it on a machine
# where the full fan-out starves the desktop (each UI test spins an offscreen
# Chromium): PROTHUB_TEST_JOBS=3 ./tests/run_tests.sh
max_jobs=${PROTHUB_TEST_JOBS:-$(nproc 2>/dev/null || echo 4)}

running=0
for t in "${TESTS[@]}"; do
  name=$(basename "$t" .py)
  ( $PY "$t" >/dev/null 2>"$outdir/$name.err"; echo $? >"$outdir/$name.status" ) &
  running=$((running + 1))
  if [ "$running" -ge "$max_jobs" ]; then
    wait -n
    running=$((running - 1))
  fi
done
wait

fail=0
for t in "${TESTS[@]}"; do
  name=$(basename "$t" .py)
  echo "=== $t ==="
  status=$(cat "$outdir/$name.status" 2>/dev/null || echo 1)
  if [ "$status" -ne 0 ]; then
    echo "FAILED: $t"
    grep -avE "gpu|GPU|GLES|libGL|swiftshader|Vulkan|dawn|fontconfig|WebGL|THREE|bus.cc" \
      "$outdir/$name.err" | tail -15
    fail=1
  fi
done
rm -rf "$outdir"

[ "$fail" -eq 0 ] && echo "ALL SUITES PASSED" || echo "SOME SUITES FAILED"
exit $fail
