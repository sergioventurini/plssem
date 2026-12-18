#!/usr/bin/env python3
"""Check that the reference pages document exactly the options of the help files.

Usage: python3 website/_tools/check_options.py      (exit status 1 on any difference)

1. For every help file, the option names are read from the raw SMCL (the options
   table of the Syntax section; for the postestimation help files, the syntax line of
   each estat subcommand and of predict), with regular expressions independent of
   sthlp2md.py.
2. For every reference page, the {{< include >}} files are expanded and the option
   names are read from the option tables (<table data-cmd="..."> rows, first cell).
3. The two sets must be equal, table by table. Every public command (inventory.json)
   must have a reference page listed in reference/index.qmd.
"""
import html
import json
import re
import sys
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
SITE = TOOLS.parent
ROOT = SITE.parent
REF = SITE / "reference"

NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


def flatten(col):
    """'{cmd:no}{cmdab:head:er}' -> 'noheader'; '{opth bin:ary(x:y)}' -> 'binary(x:y)'."""
    s = col.replace("[{cmd:no}]", "")
    s = re.sub(r"\{cmdab:([A-Za-z0-9_]*):([^{}]*)\}", r"\1\2", s)
    s = re.sub(r"\{cmdab:([^{}]*)\}", r"\1", s)
    s = re.sub(r"\{opth? ([A-Za-z0-9_]*):([^{}]*)\}", r"\1\2", s)
    s = re.sub(r"\{opth? ([^{}]*)\}", r"\1", s)
    s = re.sub(r"\{(cmd|it|bf):([^{}]*)\}", r"\2", s)
    s = s.lstrip("*[ ").strip()
    m = NAME.match(s)
    return m.group(0) if m else s


def first_col(line, directive):
    """Text of the first column of a {synopt:...} line (balanced braces)."""
    m = re.match(r"\{" + directive + r"\s*:", line)
    i = m.end()
    depth, j = 1, i
    while depth and j < len(line):
        depth += {"{": 1, "}": -1}.get(line[j], 0)
        j += 1
    return line[i:j - 1]


def read(path):
    return path.read_bytes().decode("utf-8", "replace").replace("\r\n", "\n")


def help_options(stem):
    """{table key: set of option names} from the raw help file."""
    text = read(ROOT / f"{stem}.sthlp")
    out = {}
    if stem.endswith("_postestimation"):
        for m in re.finditer(r"\{cmd:estat\}\s*\{cmdab:([a-z]+):?([a-z0-9]*)\}(.*?)(?=\n\n|\{marker)",
                             text, re.S):
            sub = m.group(1) + m.group(2)
            body = m.group(3)
            names = set()
            for chunk in re.findall(r"\{(?:opt|opth|cmdab)[ :][^{}]*\}", body):
                names.add(flatten(chunk))
            out[f"{stem}:estat {sub}"] = names
        pred = re.search(r"\{title:Syntax for predict\}(.*?)\{title:", text, re.S).group(1)
        out[f"{stem}:predict"] = {flatten(first_col(l, "synopt")) for l in pred.split("\n")
                                  if re.match(r"\{synopt\s*:", l)}
        return out
    syntax = re.search(r"\{title:Syntax\}(.*?)\{title:", text, re.S).group(1)
    names = set()
    for line in syntax.split("\n"):
        for d in ("synopt", "p2coldent"):
            if re.match(r"\{" + d + r"\s*:", line):
                names.add(flatten(first_col(line, d)))
    out[stem] = names
    return out


def expand(path, seen=None):
    seen = seen or set()
    text = path.read_text()
    def rep(m):
        inc = (path.parent / m.group(1).strip()).resolve()
        if inc in seen:
            return ""
        seen.add(inc)
        return expand(inc, seen) if inc.exists() else f"<!-- MISSING INCLUDE {inc} -->"
    return re.sub(r"\{\{<\s*include\s+(\S+)\s*>\}\}", rep, text)


def page_options(text):
    out = {}
    for m in re.finditer(r'<table class="[^"]*opt-table[^"]*" data-cmd="([^"]+)">(.*?)</table>', text, re.S):
        names = set()
        for cell in re.findall(r'<td class="opt">(.*?)</td>', m.group(2), re.S):
            flat = html.unescape(re.sub(r"<[^>]+>", "", cell))
            flat = flat.replace("[no]", "").lstrip("* ").strip()
            nm = NAME.match(flat)
            names.add(nm.group(0) if nm else flat)
        out.setdefault(m.group(1), set()).update(names)
    return out


def main():
    problems = []
    pages = {p.stem: expand(p) for p in REF.glob("*.qmd")}
    for stem, text in pages.items():
        for miss in re.findall(r"MISSING INCLUDE (\S+)", text):
            problems.append(f"reference/{stem}.qmd: missing include {miss}")

    documented = {}
    for text in pages.values():
        for key, names in page_options(text).items():
            documented.setdefault(key, set()).update(names)

    expected = {}
    for f in sorted(ROOT.glob("*.sthlp")):
        expected.update(help_options(f.stem))

    for key in sorted(expected):
        if key not in documented and key.startswith("plssemc_postestimation:"):
            # the estat and predict pages document plssem and plssemc together, with the
            # tables of plssem_postestimation.sthlp
            shared = key.replace("plssemc_postestimation:", "plssem_postestimation:")
            if shared in documented:
                documented[key] = documented[shared]
        if key not in documented:
            problems.append(f"{key}: no options table on any reference page")
            continue
        missing = expected[key] - documented[key]
        extra = documented[key] - expected[key]
        if missing:
            problems.append(f"{key}: in the help file, not on the page: {sorted(missing)}")
        if extra:
            problems.append(f"{key}: on the page, not in the help file: {sorted(extra)}")
        if not missing and not extra:
            print(f"ok    {key}: {len(expected[key])} options")
    for key in sorted(set(documented) - set(expected)):
        problems.append(f"{key}: options table on a page but no such help file/table")

    # public commands -> pages, all listed in the index
    sys.path.insert(0, str(TOOLS))
    import smcl
    inv = json.loads((TOOLS / "inventory.json").read_text())
    index = (REF / "index.qmd").read_text()
    for c in inv["commands"]:
        if c["class"] in ("internal",):
            continue
        page = "estat" if c["command"].endswith("_estat") else (
            "predict" if c["command"] == "plssem_p" else smcl.PAGES.get(c["command"]))
        if page is None or page not in pages:
            problems.append(f"public command {c['command']}: no reference page")
        elif f"({page}.qmd)" not in index:
            problems.append(f"public command {c['command']}: reference/{page}.qmd not in reference/index.qmd")
        if c["class"] not in ("implementation",) and page and f"`{c['command']}`" not in pages.get(page, ""):
            problems.append(f"public command {c['command']}: not named on reference/{page}.qmd")

    if problems:
        print("\nPROBLEMS:")
        for p in problems:
            print("  " + p)
        sys.exit(1)
    print("\nall option tables match the help files; every public command has a page")


if __name__ == "__main__":
    main()
