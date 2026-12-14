# Contributing to ProtHub

Thanks for helping. This page covers setting up, running the tests, and the few rules
that are easy to break without noticing.

## Set up

```bash
git clone https://github.com/noahrick1/ProtHub.git
cd ProtHub
./install.sh            # conda env "prothub" with everything except VMD
```

Run the app with `prothub` (or `./run.sh`). `prothub --doctor` prints the resolved runtime.

## Run the tests

```bash
./tests/run_tests.sh                       # the whole suite, headless, in parallel
.venv/bin/python tests/test_core.py        # or one file, with your own interpreter
```

The suite runs offscreen, so 3D rendering is not covered; check visual changes by hand.
Every push also runs the full suite on GitHub (`.github/workflows/tests.yml`) in a clean
environment: no VMD, no downloaded CHARMM36 pool, default fonts.

**Tests must pass, or skip with a message, on a clean machine.** A check that needs VMD, the
CHARMM36 pool or a specific font should skip when it is absent: see `tests/_charmm36.py`
(`have_pool`, `have_topologies`) and how `test_ui_layout.py` pins its font. Test your change
under those conditions, not only on your own machine.

## Layout

```
prothub/
  core/       model, commands and undo, selections, alignment, clashes, I/O, HPC job kinds (Qt-free)
  builds/     build targets: charmm/ (PSF), amberff/, gromacsprep/, docking/ (Qt-free)
  viewer/     embedded NGL viewer (QtWebEngine) and the Python<->JS bridge
  ui/         PySide6 main window, panels (widgets) and controllers (wiring)
  resources/  vendored ngl.js, NAMD stage scripts (see NOTICE), user parameter drop-ins
tests/        headless tests; test_ui_*.py drive the real window offscreen
docs/         design notes and the milestone log (DEVELOPMENT_NOTES.md)
```

`core/` and `builds/` must stay free of Qt, so they can be tested without a display.

## Rules that are easy to break

- **Keep the UI responsive.** A slow call made from a slot freezes the window, and the desktop then
  offers to kill it. Run it through `prothub.ui.background.run_blocking(parent, fn, *args)`.
  The function must not touch widgets: read widget values in the *arguments*, at the call site.
  If it has to show a dialog (a confirmation callback), wrap that callback in `on_main_thread`.
  Native code that holds Python's GIL can still stall the UI; the stall watchdog logs the stack
  of any freeze over 2 s to `~/.local/state/prothub/ui-stalls.log`.
- **Popup menus can fail to render on some Wayland sessions.** Prefer a dialog for anything the
  user must be able to see.
- **Never commit licensed files.** NAMD and VMD distribution files (`libpsfgen.so`, `namdcph/`,
  `fep.tcl`), CHARMM36 parameter files, downloaded pools and paper PDFs stay out of the
  repository. `tests/test_repo_hygiene.py` checks the most obvious cases.
- **Persisted UI state uses `QSettings`**, but store lists as JSON text: the INI backend splits
  one-item lists into characters and cannot round-trip an empty list (`ui/recent_items.py`).
- **Document what you build.** Add an entry to the milestone log in
  `docs/DEVELOPMENT_NOTES.md`: what changed, why, and what is still open.

## Pull requests

Keep a change focused, add or update a test, and say in the description what you ran. CI must be
green. By contributing you agree your work is licensed under the project's Apache-2.0 license.

## Reporting bugs

Use the bug-report form. It asks for `prothub --version`, `prothub --doctor` and, for a freeze,
`~/.local/state/prothub/ui-stalls.log`: those three usually point straight at the cause.
