"""ProtHub — interactive MD system-preparation GUI.

Deliberately has no other imports: ``prothub.viewer_boot`` (stdlib-only, so
it can set up the Qt/Chromium environment before any PySide6 import) is
reached via ``from prothub import viewer_boot``, which runs this file first
-- anything heavy here would run before that setup regardless of how
"early" it looks. See prothub/core/__init__.py for the actual package-init
side effect (MDAnalysis selection-keyword registration), which doesn't have
that constraint.
"""
