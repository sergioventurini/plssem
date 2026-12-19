#!/usr/bin/env python3
"""Quarto post-render step: mirror website/_site into docs/ for GitHub Pages.

Quarto renders into website/_site (inside the project, as it expects); this script
replaces docs/ with a copy of it and writes docs/.nojekyll. Run automatically by
`quarto render` (see post-render in _quarto.yml); do not edit docs/ by hand.
Skipped when only some files are rendered (QUARTO_PROJECT_RENDER_ALL unset), so
that docs/ always holds a complete site.
"""
import os
import shutil
from pathlib import Path

SITE = Path(__file__).resolve().parent.parent
SRC = SITE / "_site"
DOCS = SITE.parent / "docs"

if os.environ.get("QUARTO_PROJECT_RENDER_ALL") != "1":
    print("publish_docs: partial render, docs/ not updated")
else:
    if DOCS.exists():
        shutil.rmtree(DOCS)
    shutil.copytree(SRC, DOCS)
    (DOCS / ".nojekyll").touch()
    size = sum(f.stat().st_size for f in DOCS.rglob("*") if f.is_file())
    print(f"publish_docs: docs/ updated ({size / 1e6:.1f} MB)")
    if size > 50e6:
        print("publish_docs: WARNING docs/ is larger than 50 MB")
