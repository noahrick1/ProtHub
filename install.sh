#!/usr/bin/env bash
# One-command ProtHub install: creates (or updates) the `prothub` conda
# environment from environment.yml, then sets things up so ProtHub is a real
# app afterward -- `prothub` works as a plain terminal command (no
# `conda activate` needed for daily use) and it shows up in your
# application menu/search with an icon. Also sets up the optional ProMod3
# gap-fill backend's own separate environment (see the PROMOD3_ENV_NAME
# section below for why it has to be separate) unless --skip-promod3 is
# passed.
#
# User-level only (~/.local/...) -- no sudo, nothing system-wide.
set -euo pipefail
cd "$(dirname "$0")"

ENV_NAME=prothub
PROMOD3_ENV_NAME=prothub-promod3
SKIP_PROMOD3=0
for arg in "$@"; do
  case "$arg" in
    --skip-promod3) SKIP_PROMOD3=1 ;;
  esac
done

CONDA_CMD=""
for c in mamba conda; do
  if command -v "$c" >/dev/null 2>&1; then CONDA_CMD="$c"; break; fi
done
if [ -z "$CONDA_CMD" ]; then
  echo "error: neither mamba nor conda found on PATH." >&2
  echo "See README.md's pip-only install path if you don't want to use conda." >&2
  exit 1
fi

if "$CONDA_CMD" env list | grep -qE "^${ENV_NAME}[[:space:]]"; then
  echo "Environment '$ENV_NAME' already exists -- updating it from environment.yml..."
  "$CONDA_CMD" env update -n "$ENV_NAME" -f environment.yml --prune
else
  echo "Creating the '$ENV_NAME' environment from environment.yml (this can take a"
  echo "while the first time)..."
  "$CONDA_CMD" env create -f environment.yml
fi

ENV_PREFIX="$("$CONDA_CMD" run -n "$ENV_NAME" python -c 'import sys; print(sys.prefix)')"
REAL_PROTHUB_BIN="$ENV_PREFIX/bin/prothub"
if [ ! -x "$REAL_PROTHUB_BIN" ]; then
  echo "error: 'prothub' not found in the '$ENV_NAME' environment after install (expected $REAL_PROTHUB_BIN)." >&2
  exit 1
fi

# Record the env's python so ./run.sh and ./tests/run_tests.sh target the same
# runtime as the desktop launcher without hardcoding a conda location (gitignored).
printf '%s\n' "$ENV_PREFIX/bin/python" > .prothub_python

# -- ProMod3 gap-fill backend (Structure repair tab): a real, open-source
# loop-closure tool that cannot live in the '$ENV_NAME' environment above --
# promod3/openstructure genuinely conflict with the qt6-webengine/rdkit
# packages just installed there (confirmed by four separate solve attempts,
# not a version-pin fix; see environment.yml's own comment, or
# docs/DEVELOPMENT_NOTES.md's Phase 6b, for the full record). It runs as a
# subprocess against this separate environment instead
# (core/gapfill_promod3.py), the same pattern already used for VMD/tleap/
# antechamber. Best-effort: a failure here is a warning, not a fatal error --
# the rest of ProtHub doesn't depend on it, and the "Fill using" picker just
# shows ProMod3 disabled with instructions if it's missing.
if [ "$SKIP_PROMOD3" -eq 1 ]; then
  echo
  echo "Skipping the ProMod3 gap-fill backend (--skip-promod3). Set it up later with:"
  echo "  $CONDA_CMD create -n $PROMOD3_ENV_NAME -c bioconda -c conda-forge promod3 \"openmm=8.5.*\""
else
  echo
  echo "Setting up the ProMod3 gap-fill backend's own environment (a real,"
  echo "open-source loop-closure tool -- ~640MB, can take a few minutes)..."
  if "$CONDA_CMD" env list | grep -qE "^${PROMOD3_ENV_NAME}[[:space:]]"; then
    if ! "$CONDA_CMD" install -y -n "$PROMOD3_ENV_NAME" -c bioconda -c conda-forge promod3 "openmm=8.5.*"; then
      echo "warning: updating '$PROMOD3_ENV_NAME' failed -- ProMod3 gap-fill will show" >&2
      echo "as unavailable until this is fixed manually. The rest of ProtHub is unaffected." >&2
    fi
  else
    if ! "$CONDA_CMD" create -y -n "$PROMOD3_ENV_NAME" -c bioconda -c conda-forge promod3 "openmm=8.5.*"; then
      echo "warning: creating '$PROMOD3_ENV_NAME' failed -- ProMod3 gap-fill will show" >&2
      echo "as unavailable until you create it manually:" >&2
      echo "  $CONDA_CMD create -n $PROMOD3_ENV_NAME -c bioconda -c conda-forge promod3 \"openmm=8.5.*\"" >&2
      echo "The rest of ProtHub is unaffected." >&2
    fi
  fi
fi

# -- terminal command: a thin wrapper on PATH, so plain `prothub` works without
# activating the conda environment first --
# Deliberately a bare exec, not `conda activate` + exec: activation switches
# the viewer's EGL vendor discovery to the system GPU driver, which on an older
# GPU + the env's newer bundled Chromium hits a DMA-BUF acquisition failure and
# the 3D pane never paints. The env's software Mesa GL, though slower, is the
# reliable path, and the tools ProtHub shells out to (VMD) are found from
# `sys.executable`, not `$PATH` (see docs/DEVELOPMENT_NOTES.md's $CONDA_PREFIX note).
BIN_DIR="$HOME/.local/bin"
mkdir -p "$BIN_DIR"
cat > "$BIN_DIR/prothub" <<WRAPPER
#!/usr/bin/env bash
exec "$REAL_PROTHUB_BIN" "\$@"
WRAPPER
chmod +x "$BIN_DIR/prothub"

case ":$PATH:" in
  *":$BIN_DIR:"*) ;;
  *)
    echo
    echo "note: $BIN_DIR isn't on your PATH in this shell, so plain 'prothub' won't"
    echo "resolve yet -- add it in your shell profile (e.g. ~/.bashrc:"
    echo "  export PATH=\"\$HOME/.local/bin:\$PATH\""
    echo ") and open a new terminal. The application-menu icon works regardless."
    ;;
esac

# -- desktop launcher (menu/search), with an icon --
APPS_DIR="$HOME/.local/share/applications"
ICON_DIR="$HOME/.local/share/icons/hicolor/scalable/apps"
mkdir -p "$APPS_DIR" "$ICON_DIR"
cp prothub/resources/icon.svg "$ICON_DIR/prothub.svg"
sed "s#^Exec=prothub#Exec=$BIN_DIR/prothub#" prothub.desktop > "$APPS_DIR/prothub.desktop"
if command -v update-desktop-database >/dev/null 2>&1; then
  update-desktop-database "$APPS_DIR" >/dev/null 2>&1 || true
fi

echo
echo "Done. Start ProtHub by running 'prothub' in a terminal, or from your"
echo "application menu/search (look for \"ProtHub\")."

# VMD is proprietary (UIUC, non-commercial license) and is never installed or
# fetched by this script. ProtHub runs without it; only the VMD/psfgen-based
# PSF build and a few offline membrane tools are disabled.
if ! command -v vmd >/dev/null 2>&1; then
  echo
  echo "note: VMD was not found on your PATH. It is optional but needed for the"
  echo "CHARMM PSF build via psfgen. Get it yourself from"
  echo "https://www.ks.uiuc.edu/Research/vmd/ (registration required), then put"
  echo "'vmd' on PATH or set its path in ProtHub's Settings. See VMD.md."
fi
