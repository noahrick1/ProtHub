#!/bin/bash
# Boltz-2 container entrypoint -- the status.json/output-manifest contract's
# tracker half (see prothub/core/job_status.py's module docstring). Baked
# into the image (containers/boltz2/Dockerfile); ProtHub only ever invokes
# it with one argument, the input YAML's filename (see boltz2_jobkind.py).
#
# Unlike NAMD's own entrypoint, `boltz predict` is a well-behaved CLI that
# already reports failure via a real nonzero exit code -- no log-content
# sniffing needed to get a trustworthy verdict, only to surface some
# progress *while* it runs (Boltz logs its own progress to stdout, which
# this tails into status.json's message field).
set -uo pipefail

INPUT="$1"
STATUS_FILE="status.json"
LOG_FILE="boltz_run.log"
: > "$LOG_FILE"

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

write_status running "Starting Boltz-2 prediction."

(
    while :; do
        last=$(tail -n 1 "$LOG_FILE" 2>/dev/null)
        [ -n "$last" ] && write_status running "$last"
        sleep 5
    done
) &
TRACKER_PID=$!

# --num_workers 0: run the prediction DataLoader in the main process. A
# prediction job has a single pre-processed input, so worker subprocesses buy
# nothing -- and boltz's default of 2 deadlocks against a small Slurm CPU
# allocation ("might get DataLoader running slow or even freeze", PyTorch's
# own warning), which is exactly where a real run on Rosa hung at 0%.
boltz predict "$INPUT" --use_msa_server --num_workers 0 >>"$LOG_FILE" 2>&1
RC=$?

kill "$TRACKER_PID" 2>/dev/null
wait "$TRACKER_PID" 2>/dev/null

if [ "$RC" -eq 0 ]; then
    write_status completed "Prediction finished."
else
    write_status failed "boltz predict exited with code ${RC} -- see ${LOG_FILE}."
fi
exit "$RC"
