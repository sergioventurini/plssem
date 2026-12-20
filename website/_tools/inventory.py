#!/usr/bin/env python3
"""Build website/_tools/inventory.json from the plssem repository.

Usage: python3 website/_tools/inventory.py   (from anywhere inside the repository)
"""
import json
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import smcl  # noqa: E402

ROOT = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"],
                                    cwd=Path(__file__).parent, text=True).strip())
OUT = Path(__file__).resolve().parent / "inventory.json"

PATTERNS = (".ado", ".sthlp", ".mata", ".do", ".dta", ".pkg", ".toc", ".mlib", ".html")
DOC_PREFIXES = ("README", "CITATION", "NEWS", "CHANGELOG", "LICENSE")

# Commands documented inside another command's help file (not their own .sthlp).
# 'estat'/'predict' are implemented by e(estat_cmd)/e(predict) programs.
IMPLEMENTS = {"plssem_estat": "estat (after plssem)",
              "plssemc_estat": "estat (after plssemc)",
              "plssem_p": "predict (after plssem and plssemc)"}


def git_files():
    out = subprocess.check_output(["git", "ls-files"], cwd=ROOT, text=True).split("\n")
    files = [f for f in out if f and not f.startswith(("website/", "docs/"))]
    sel = [f for f in files if f.endswith(PATTERNS) or Path(f).name.startswith(DOC_PREFIXES)]
    return sorted(sel)


def ado_version(path):
    head = (ROOT / path).read_text(errors="replace").split("\n")[:5]
    ver = next((re.sub(r"^\*!\s*", "", l).strip() for l in head if re.match(r"^\*!.*version", l)), None)
    stata = None
    for l in (ROOT / path).read_text(errors="replace").split("\n")[:40]:
        m = re.match(r"^\s*version\s+([0-9.]+)", l)
        if m:
            stata = m.group(1)
            break
    return ver, stata


def plain(s):
    t = smcl.Renderer("html").render(s, in_code=True)
    t = re.sub(r"<[^>]+>", "", t)
    import html
    return re.sub(r"\s+", " ", html.unescape(t)).strip()


def help_info(path):
    text = smcl.read(ROOT / path)
    ver, date = smcl.header_version(text)
    info = {"file": path, "help_version": ver, "help_date": date,
            "title": "", "syntax": [], "options": [], "stored_results": [],
            "datasets": [], "see_also": re.findall(r'\{vieweralsosee "([^"]+)"', text)}
    for title, marker, bl in smcl.sections(text):
        if title == "Title":
            info["title"] = plain(" ".join(b.text for b in bl if b.kind != "marker"))
        if title.startswith("Syntax"):
            for b in bl:
                if b.kind == "p" and "{cmd:" in b.text[:40]:
                    info["syntax"].append(plain(b.text))
        if title.startswith("Syntax") or title.startswith("Postestimation"):
            for b in bl:
                if b.kind in ("synopt", "p2coldent") and b.col1:
                    name = smcl.opt_name(b.col1)
                    if name not in info["options"]:
                        info["options"].append(name)
        if title.startswith("Stored results"):
            for b in bl:
                if b.kind == "synopt" and b.col1:
                    info["stored_results"].append(plain(b.col1))
        if title == "Examples":
            for b in bl:
                for m in re.finditer(r"\{cmd:\.\s*(sysuse|webuse|use)\s+([A-Za-z0-9_]+)", b.text):
                    if m.group(2) not in info["datasets"]:
                        info["datasets"].append(m.group(2))
    # estat subcommands from the syntax lines
    subs = re.findall(r"\{cmd:estat\}\s*\{cmdab:([a-z]+):([a-z0-9]*)\}", text)
    subs += [(s, "") for s in re.findall(r"\{cmd:estat\}\s*\{cmdab:([a-z0-9]+)\}", text)]
    if subs:
        info["estat_subcommands"] = [a + b for a, b in subs]
    return info


def main():
    files = git_files()
    toc = (ROOT / "stata.toc").read_text().split("\n")
    pkg = (ROOT / "plssem.pkg").read_text().split("\n")
    pkg_files = [l[2:].strip() for l in pkg if l.startswith("F ")]
    readme = (ROOT / "README.md").read_text()
    rel = re.search(r"Current release:\s*([0-9.]+)", readme)
    req = re.search(r"Requires: Stata version ([0-9.]+)", "\n".join(pkg))
    dist = re.search(r"Distribution-Date:\s*(\d+)", "\n".join(pkg))

    ados = {Path(f).stem: f for f in files if f.endswith(".ado")}
    helps = {Path(f).stem: f for f in files if f.endswith(".sthlp")}
    hinfo = {k: help_info(v) for k, v in helps.items()}

    # which commands are documented where (syntax lines of every help file)
    documented_in = {}
    for stem, h in hinfo.items():
        for line in h["syntax"]:
            m = re.match(r"([A-Za-z_][A-Za-z0-9_]*)", line)
            if m:
                documented_in.setdefault(m.group(1), stem)

    commands = []
    for stem, f in sorted(ados.items()):
        ver, stata = ado_version(f)
        entry = {"command": stem, "ado": f, "version_line": ver, "version_statement": stata,
                 "in_pkg": f in pkg_files, "help": helps.get(stem),
                 "documented_in": documented_in.get(stem)}
        if stem in IMPLEMENTS:
            entry["class"] = "implementation"
            entry["implements"] = IMPLEMENTS[stem]
        elif stem.startswith(("_", "mk")) or stem == "plssem_example":  # help-file "click to run" helper
            entry["class"] = "internal"
        elif stem in ("plssem", "plssemc", "plssemmat", "plssemcmat", "plssem_mi", "plssemc_mi"):
            entry["class"] = "estimation"
        elif stem == "plssemplot":
            entry["class"] = "postestimation"
        else:
            entry["class"] = "utility"
        commands.append(entry)

    surprises = []
    for c in commands:
        if c["class"] not in ("internal", "implementation") and not (c["help"] or c["documented_in"]):
            surprises.append(f"public command {c['command']} has no help")
        if not c["in_pkg"]:
            surprises.append(f"{c['ado']} not listed in plssem.pkg")
    for stem in helps:
        if stem not in ados and not stem.endswith("_postestimation"):
            surprises.append(f"help file {stem}.sthlp has no matching .ado")
    for f in pkg_files:
        if f not in files:
            surprises.append(f"plssem.pkg lists {f}, which is not in the repository")
    vs = {c["version_statement"] for c in commands if c["version_statement"]}
    if req and vs and max(vs, key=float) != req.group(1):
        surprises.append(f"plssem.pkg requires Stata {req.group(1)} but the .ado files declare "
                         f"'version {', '.join(sorted(vs))}'")
    sub_p = set(hinfo.get("plssem_postestimation", {}).get("estat_subcommands", []))
    sub_c = set(hinfo.get("plssemc_postestimation", {}).get("estat_subcommands", []))
    code_c = set(re.findall(r'substr\("([a-z0-9]+)"', (ROOT / "plssemc_estat.ado").read_text()))
    for s in sorted(code_c - sub_c):
        surprises.append(f"plssemc_estat.ado implements 'estat {s}', not documented in "
                         "plssemc_postestimation.sthlp")

    inv = {
        "package_release": rel.group(1) if rel else None,
        "toc_version_line": next((l for l in toc if l.startswith("v ")), None),
        "requires_stata": req.group(1) if req else None,
        "distribution_date": dist.group(1) if dist else None,
        "files": files,
        "pkg_files": pkg_files,
        "commands": commands,
        "help_files": hinfo,
        "estat_after_plssem": sorted(sub_p),
        "estat_after_plssemc": sorted(sub_c),
        "surprises": surprises,
    }
    OUT.write_text(json.dumps(inv, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)}: {len(files)} files, {len(commands)} ado commands, "
          f"{len(helps)} help files")
    for s in surprises:
        print("  SURPRISE:", s)


if __name__ == "__main__":
    main()
