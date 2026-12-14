#!/bin/bash
# GROMACS container entrypoint -- the status.json/output-manifest contract's
# tracker half (see prothub/core/job_status.py's module docstring). Baked
# into the image (containers/gromacs/Dockerfile); ProtHub only ever invokes
# it with one argument, the generated workflow script's filename (the
# chained `gmx grompp`/`gmx mdrun` stages -- see
# gromacs_jobkind.py's _generate_workflow_script).
#
# Like Boltz-2's entrypoint (not NAMD's): `gmx grompp`/`gmx mdrun` are
# well-behaved CLIs that already report failure via a real nonzero exit
# code -- no log-content sniffing needed to get a trustworthy verdict, only
# to surface some progress *while* the workflow script runs.
set -uo pipefail

WORKFLOW="$1"
STATUS_FILE="status.json"
LOG_FILE="gromacs_run.log"
: > "$LOG_FILE"

# Which binary variant this run actually needs was already decided by
# gromacs_jobkind.py at script-generation time, from the ClusterTarget's own
# exec_style -- not probed from the node's hardware here, which would be
# ambiguous (a node can have a GPU present without the job actually being
# allocated it). lib64 is included alongside lib since the official
# gromacs/gromacs images' own library directory naming hasn't been
# confirmed against a real build yet (see Dockerfile's own caveat); an
# empty/missing path component here is harmless.
case "${GROMACS_VARIANT:-cpu}" in
    cuda)
        export PATH="/opt/gromacs/cuda/bin:$PATH"
        export LD_LIBRARY_PATH="/opt/gromacs/cuda/lib:/opt/gromacs/cuda/lib64:${LD_LIBRARY_PATH:-}"
        ;;
    *)
        export PATH="/opt/gromacs/cpu/bin:$PATH"
        export LD_LIBRARY_PATH="/opt/gromacs/cpu/lib:/opt/gromacs/cpu/lib64:${LD_LIBRARY_PATH:-}"
        ;;
esac

json_escape() {
    printf '%s' "$1" | sed -e 's/\\/\\\\/g' -e 's/"/\\"/g'
}

write_status() {
    local state="$1" message="$2"
    # $BASHPID, not $$ -- $$ reports the top-level script's PID even from
    # inside a forked ( ) subshell, so this script's own initial/final
    # write_status calls and the background tracker's periodic ones could
    # otherwise race on the same temp filename (a real collision, confirmed
    # live in namd/entrypoint.sh's own copy of this same pattern).
    local tmp="${STATUS_FILE}.tmp.${BASHPID}"
    printf '{"state":"%s","message":"%s","updated_at":"%s"}\n' \
        "$state" "$(json_escape "$message")" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$tmp"
    mv -f "$tmp" "$STATUS_FILE"
}

write_status running "Starting GROMACS run."

(
    while :; do
        last=$(tail -n 1 "$LOG_FILE" 2>/dev/null)
        [ -n "$last" ] && write_status running "$last"
        sleep 5
    done
) &
TRACKER_PID=$!

# The workflow script's own stdout/stderr (in turn whatever gmx
# grompp/mdrun print on theirs, unless a stage redirects its own) is the
# one combined log the tracker above tails -- same "one log file to watch"
# convention as Boltz-2's entrypoint, just wrapping the whole multi-stage
# chain instead of a single command.
bash "$WORKFLOW" >>"$LOG_FILE" 2>&1
RC=$?

kill "$TRACKER_PID" 2>/dev/null
wait "$TRACKER_PID" 2>/dev/null

if [ "$RC" -eq 0 ]; then
    write_status completed "GROMACS run finished."
else
    write_status failed "workflow script exited with code ${RC} -- see ${LOG_FILE}."
fi
exit "$RC"
