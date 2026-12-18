#!/usr/bin/env python3
"""WCAG 2.x contrast ratios for the text/background pairs of the site palette.

Usage: python3 website/_tools/check_contrast.py
Reads the colour variables from theme-light.scss and theme-dark.scss and fails
(exit 1) if a pair used for text is below 4.5:1 (3:1 for the 'large/UI' pairs).
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent

# (foreground var, background var, minimum ratio, what)
PAIRS = [
    ("body-text", "background", 4.5, "body text on page"),
    ("body-text", "surface", 4.5, "code text on code block / card"),
    ("link", "background", 4.5, "link on page"),
    ("link", "surface", 4.5, "link on card"),
    ("link-hover", "background", 4.5, "hovered link on page"),
    ("muted", "background", 4.5, "muted text on page"),
    ("muted", "surface", 4.5, "muted text on card"),
    ("navbar-fg", "navbar-bg", 4.5, "navbar text"),
    ("navbar-accent", "navbar-bg", 3.0, "active-item underline (UI component)"),
    ("primary", "background", 4.5, "heading accent on page"),
]


def lum(hexcol):
    h = hexcol.lstrip("#")
    rgb = [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]
    lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in rgb]
    return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]


def ratio(a, b):
    la, lb = sorted((lum(a), lum(b)), reverse=True)
    return (la + 0.05) / (lb + 0.05)


def palette(path):
    vars_ = dict(re.findall(r"^\$pal-([a-z-]+):\s*(#[0-9A-Fa-f]{6})", path.read_text(), re.M))
    return vars_


def main():
    bad = 0
    for mode in ("light", "dark"):
        pal = palette(HERE / f"theme-{mode}.scss")
        print(f"{mode} mode")
        for fg, bg, minimum, what in PAIRS:
            r = ratio(pal[fg], pal[bg])
            ok = r >= minimum
            bad += not ok
            print(f"  {'ok  ' if ok else 'FAIL'} {r:5.2f}:1 (>= {minimum})  {what}: "
                  f"{pal[fg]} on {pal[bg]}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
