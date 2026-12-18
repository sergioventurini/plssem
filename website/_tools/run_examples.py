#!/usr/bin/env python3
"""Run the example do-files with Stata and produce the output shown on the site.

Usage: python3 website/_tools/run_examples.py [exN_name ...]

For each website/examples/do/*.do (or only those named):
  1. a wrapper do-file puts this repository first on the ado-path (removing PLUS and
     PERSONAL, so that the code of the repository is run, not an installed copy),
     rebuilds the Mata library index and runs the do-file inside `log using`;
  2. Stata is run in batch mode; the run fails loudly if the log contains an error
     code `r(###);`;
  3. the cleaned log is saved as exN_name.out.txt, and split into chunks at the lines
     `* --- chunk: <name> ---` of the do-file. For every chunk two partials are
     written to website/examples/_out/:  exN_name-<chunk>.out.md (the output, in a
     fenced block) and exN_name-<chunk>.code.md (the code). exN_name.code.md has the
     whole do-file without the chunk markers.

The Stata executable is taken from $STATA_BIN, otherwise the first one found among
the default locations (Stata 17, the minimum version, first). Stata 17 on macOS
only starts from its own directory, so Stata is always run with that directory as
working directory, and the batch log written there is removed (it contains the
licence details, which must not be published).
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"],
                                    cwd=Path(__file__).parent, text=True).strip())
DO_DIR = ROOT / "website" / "examples" / "do"
OUT_DIR = ROOT / "website" / "examples" / "_out"
CANDIDATES = [
    "/Applications/Stata 17/StataSE.app/Contents/MacOS/stata-se",
    "/Applications/Stata 17/StataMP.app/Contents/MacOS/stata-mp",
    "/Applications/Stata 18/StataSE.app/Contents/MacOS/stata-se",
    "/Applications/StataNow/StataSE.app/Contents/MacOS/stata-se",
    "/Applications/Stata/StataMP.app/Contents/MacOS/stata-mp",
    "/Applications/Stata/StataSE.app/Contents/MacOS/stata-se",
]
CHUNK = re.compile(r"^\*\s*---\s*chunk:\s*([A-Za-z0-9_-]+)\s*---\s*$")


def stata_bin():
    if os.environ.get("STATA_BIN"):
        return Path(os.environ["STATA_BIN"])
    for c in CANDIDATES:
        if Path(c).exists():
            return Path(c)
    for name in ("stata-mp", "stata-se", "stata"):
        p = shutil.which(name)
        if p:
            return Path(p)
    sys.exit("Stata not found: set STATA_BIN")


def stata_home(binary):
    """Directory Stata must be started from (the one containing the .app bundle)."""
    for parent in binary.parents:
        if parent.suffix == ".app":
            return parent.parent
    return binary.parent


def clean(log_text, do_name):
    lines = log_text.replace("\r\n", "\n").split("\n")
    # drop the `log using` header and footer
    start = next(i for i, l in enumerate(lines) if l.startswith(". do ") and do_name in l)
    end = next((i for i in range(len(lines) - 1, -1, -1) if lines[i].startswith("end of do-file")), len(lines))
    body = lines[start + 1:end]
    while body and body[-1].strip() in ("", "."):
        body.pop()
    while body and not body[0].strip():
        body.pop(0)
    return "\n".join(l.rstrip() for l in body) + "\n"


def split_chunks(text, is_log):
    """Split a log (is_log) or a do-file at the chunk markers."""
    chunks, name, cur = [], "setup", []
    lines = text.split("\n")
    i = 0
    while i < len(lines):
        l = lines[i]
        probe = l[2:] if is_log and l.startswith(". ") else l
        m = CHUNK.match(probe.strip()) if (not is_log or l.startswith(". ")) else None
        if m:
            chunks.append((name, cur))
            name, cur = m.group(1), []
            # the log echoes an empty line after a comment line: skip it
            if is_log and i + 1 < len(lines) and not lines[i + 1].strip():
                i += 1
        else:
            cur.append(l)
        i += 1
    chunks.append((name, cur))
    out = []
    for n, ls in chunks:
        while ls and not ls[0].strip():
            ls.pop(0)
        while ls and ls[-1].strip() in ("", "."):
            ls.pop()
        if ls:
            out.append((n, "\n".join(ls) + "\n"))
    return out


def fence(body, cls):
    ticks = "````" if "```" in body else "```"
    return f"{ticks}{cls}\n{body.rstrip()}\n{ticks}\n"


def run_one(do, binary):
    stem = do.stem
    tmp = Path(tempfile.mkdtemp(prefix="plssem_ex_"))
    log = tmp / f"{stem}.log"
    wrapper = tmp / f"run_{stem}.do"
    wrapper.write_text(
        "set more off\n"
        f'quietly adopath ++ "{ROOT}"\n'
        "capture quietly adopath - PLUS\n"
        "capture quietly adopath - PERSONAL\n"
        "quietly mata: mata mlib index\n"
        f'cd "{do.parent}"\n'
        f'log using "{log}", text replace name(example)\n'
        f'do "{do}"\n'
        "log close example\n")
    home = stata_home(binary)
    batch_log = home / f"run_{stem}.log"
    try:
        subprocess.run([str(binary), "-b", "do", str(wrapper)], cwd=home, check=False)
    finally:
        if batch_log.exists():
            batch_text = batch_log.read_text(errors="replace")
            batch_log.unlink()
        else:
            batch_text = ""
    if not log.exists():
        print(batch_text[-3000:])
        raise SystemExit(f"{stem}: Stata did not produce a log")
    text = log.read_text(errors="replace")
    shutil.rmtree(tmp, ignore_errors=True)
    errors = re.findall(r"^r\((\d+)\);", text, re.M) + re.findall(r"^r\((\d+)\);", batch_text, re.M)
    if errors:
        print(text[-3000:])
        raise SystemExit(f"{stem}: Stata error r({errors[0]})")
    out = clean(text, do.name)
    (DO_DIR / f"{stem}.out.txt").write_text(out)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for old in OUT_DIR.glob(f"{stem}*.md"):
        old.unlink()
    hdr = f"<!-- Generated by website/_tools/run_examples.py from {do.name}: do not edit. -->\n\n"
    for name, body in split_chunks(out, is_log=True):
        (OUT_DIR / f"{stem}-{name}.out.md").write_text(hdr + fence(body, "{.stata-output}"))
    code = do.read_text()
    for name, body in split_chunks(code, is_log=False):
        (OUT_DIR / f"{stem}-{name}.code.md").write_text(hdr + fence(body, "stata"))
    whole = "\n".join(l for l in code.split("\n") if not CHUNK.match(l.strip()))
    whole = re.sub(r"\n{3,}", "\n\n", whole)
    (OUT_DIR / f"{stem}.code.md").write_text(hdr + fence(whole, "stata"))
    print(f"{stem}: ok ({len(out.splitlines())} lines of output)")


def main():
    binary = stata_bin()
    print(f"Stata: {binary}")
    names = set(sys.argv[1:])
    dos = sorted(p for p in DO_DIR.glob("*.do") if not names or p.stem in names)
    if not dos:
        sys.exit("no do-files to run")
    for do in dos:
        run_one(do, binary)


if __name__ == "__main__":
    main()
