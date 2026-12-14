#!/usr/bin/env bash
# Launch ProtHub. Picks an interpreter and runs `python -m prothub.app` -- that
# is *all* it does; every environment tweak lives in prothub/app.py /
# prothub/viewer_boot.py so the desktop icon and `prothub` command get them too
# (docs/DEVELOPMENT_NOTES.md §4).
set -euo pipefail
cd "$(dirname "$0")"

# Interpreter, first that exists: an explicit override, the path install.sh
# recorded, a conda `prothub` env in a standard location, then the pip-only
# fallback `.venv`. The conda env is the reference runtime -- `run.sh` and the
# `prothub` launcher then run byte-identical.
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
if [ -z "$PY" ]; then
  echo "error: no ProtHub interpreter found." >&2
  echo "  run ./install.sh, or follow the pip-only path in README.md," >&2
  echo "  or set PROTHUB_PYTHON=/path/to/python" >&2
  exit 1
fi

# Two Chromium/Three.js log lines are harmless noise on every launch (GPU
# backend selection; a Three.js deprecation notice from the vendored ngl.js).
# Chromium-stderr only -- filtering them never affects behaviour. Real
# tracebacks/errors still pass through, line-buffered.
exec 2> >(grep --line-buffered -vE \
  "GBM is not supported with the current configuration|useLegacyLights has been deprecated" >&2)

exec "$PY" -m prothub.app "$@"
