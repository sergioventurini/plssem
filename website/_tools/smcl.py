"""Minimal SMCL reader for the plssem help files (standard library only).

Used by inventory.py and sthlp2md.py. It understands the subset of SMCL that the
plssem .sthlp files use; unknown directives are rendered as their content.
"""
import html
import re
from pathlib import Path

# Commands of the package that have a reference page (target -> page, relative to
# website/reference/). Help targets not listed here are rendered as plain code.
PAGES = {
    "plssem": "plssem", "plssemmat": "plssem",
    "plssemc": "plssemc", "plssemcmat": "plssemc",
    "plssem_mi": "plssem_mi", "plssemc_mi": "plssem_mi",
    "plssemplot": "plssemplot", "plssem2excel": "plssem2excel",
    "plssembuilder": "plssembuilder",
    "sem2plssem": "sem2plssem", "lavaan2plssem": "lavaan2plssem",
    "csem2plssem": "csem2plssem", "smartpls2plssem": "smartpls2plssem",
    "plssem postestimation": "estat", "plssem_postestimation": "estat",
    "plssemc postestimation": "estat", "plssemc_postestimation": "estat",
}

BLOCK = {"p", "pstd", "phang", "phang2", "pmore", "psee", "pin", "synopt",
         "p2coldent", "p2col", "syntab", "dlgtab", "title", "marker",
         "synoptset", "synopthdr", "synoptline", "p2colreset", "p2colset",
         "p2line", "smcl", "*", "vieweralsosee", "viewerjumpto"}
IGNORE = {"synoptset", "synopthdr", "synoptline", "p2colreset", "p2colset",
          "p2line", "smcl", "*", "vieweralsosee", "viewerjumpto"}


def read(path):
    """Read a .sthlp file as text with LF line endings (files may be CRLF)."""
    raw = Path(path).read_bytes()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        text = raw.decode("latin-1")
    return text.replace("\r\n", "\n").replace("\r", "\n")


def match_brace(s, i):
    """Index of the '}' matching the '{' at s[i]."""
    depth = 0
    for j in range(i, len(s)):
        if s[j] == "{":
            depth += 1
        elif s[j] == "}":
            depth -= 1
            if depth == 0:
                return j
    return len(s) - 1


NAME_RE = re.compile(r"^([A-Za-z_][A-Za-z0-9_]*|\*|\.\.\.|#|-)")


def split_directive(inner):
    """'cmd:text' -> ('cmd', 'text'); 'opt b:oot(#)' -> ('opt', 'b:oot(#)')."""
    m = NAME_RE.match(inner)
    if not m:
        return "", inner
    name = m.group(1)
    rest = inner[m.end():]
    if rest[:1] in (":", " "):
        rest = rest[1:]
    return name, rest


def tokens(s):
    """Split s into plain strings and (name, rest) directive tuples."""
    out, buf, i = [], [], 0
    while i < len(s):
        if s[i] == "{":
            j = match_brace(s, i)
            if buf:
                out.append("".join(buf))
                buf = []
            out.append(split_directive(s[i + 1:j]))
            i = j + 1
        else:
            buf.append(s[i])
            i += 1
    if buf:
        out.append("".join(buf))
    return out


# --------------------------------------------------------------------------
# inline rendering
# --------------------------------------------------------------------------

def esc_md(t):
    t = t.replace("\\", "\\\\")
    for ch in "*^~[]`":
        t = t.replace(ch, "\\" + ch)
    return t.replace("<", "&lt;").replace(">", "&gt;").replace("|", "&#124;")


def esc_html(t):
    return html.escape(t, quote=False).replace("|", "&#124;")


def link_target(target):
    """Map a help target to (page, anchor) or None."""
    base, _, anchor = target.partition("##")
    base = base.strip()
    page = PAGES.get(base)
    if page is None:
        return None
    if page == "estat":
        if anchor in ("predict", "syntax_predict", "options_predict"):
            return ("predict", "")
        if anchor in ESTAT_SUBS:
            return ("estat", "estat-" + ESTAT_SUBS[anchor])
    return (page, "")


ESTAT_SUBS = {"indirect": "indirect", "total": "total", "mediate": "mediate",
              "vif": "vif", "unobshet": "unobshet", "htmt": "htmt", "ci": "ci",
              "f2": "f2", "ic": "ic", "fit": "fit", "blind": "blindfolding"}


def opt_parts(rest):
    """'b:oot(#)' -> ('b', 'oot', '#'); 'k(#)' -> ('', 'k', '#')."""
    head, paren, args = rest.partition("(")
    if paren:
        args = args[:-1] if args.endswith(")") else args
    ab, colon, tail = head.partition(":")
    if not colon:
        ab, tail = "", head
    return ab, tail, (args if paren else None)


class Renderer:
    """Render inline SMCL. mode: 'md' (Markdown + inline HTML), 'html', 'pre'."""

    def __init__(self, mode="md", page=None):
        self.mode = mode
        self.page = page  # current page (for same-page anchors)

    def text(self, t):
        return esc_md(t) if self.mode == "md" else esc_html(t)

    def code(self, inner_html):
        if self.mode == "pre":
            return "<b>" + inner_html + "</b>"
        return "<code>" + inner_html + "</code>"

    def plain(self, s):
        """Render s with all markup reduced to escaped HTML text."""
        return Renderer("html", self.page).render(s, in_code=True)

    def opt_html(self, rest, italic_args=True, linked=False):
        ab, tail, args = opt_parts(rest)
        out = ""
        if ab:
            out += "<u>" + esc_html(ab) + "</u>"
        out += esc_html(tail)
        if args is not None:
            if linked:  # opth: 'link:text' or 'text'
                args = args.rsplit(":", 1)[-1] if "##" in args or ":" in args else args
            a = esc_html(args)
            out += "(" + ("<i>" + a + "</i>" if italic_args and args else a) + ")"
        return out

    def render(self, s, in_code=False):
        out = []
        for tok in tokens(s):
            if isinstance(tok, str):
                out.append(esc_html(tok) if in_code else self.text(tok))
                continue
            name, rest = tok
            out.append(self.directive(name, rest, in_code))
        res = "".join(out)
        res = res.replace("</code><code>", "").replace("</b><b>", "")
        return res

    def directive(self, name, rest, in_code):
        r = self.render
        if name == "cmd":
            inner = r(rest, in_code=True)
            return inner if in_code else self.code(inner)
        if name in ("bf", "hi"):
            inner = r(rest, in_code=in_code)
            if self.mode == "md" and not in_code:
                return "**" + inner + "**"
            return "<b>" + inner + "</b>"
        if name == "cmdab":
            ab, colon, tail = rest.partition(":")
            if colon:
                inner = "<u>" + esc_html(ab) + "</u>" + r(tail, in_code=True)
            else:
                inner = r(rest, in_code=True)
            return inner if in_code else self.code(inner)
        if name in ("opt", "opth"):
            inner = self.opt_html(rest, linked=(name == "opth"))
            return inner if in_code else self.code(inner)
        if name == "it":
            inner = r(rest, in_code=in_code)
            if self.mode == "md" and not in_code:
                return "*" + inner + "*"
            return "<i>" + inner + "</i>"
        if name in ("help", "helpb", "manhelp"):
            target, colon, label = rest.partition(":")
            if not colon:
                label = target
            label_html = self.plain(label) if (name == "helpb" or in_code) else None
            dest = link_target(target)
            if name == "helpb" or label.strip() in PAGES:
                shown = "<code>" + self.plain(label) + "</code>" if not in_code else self.plain(label)
            else:
                shown = r(label, in_code=in_code)
            if self.mode == "pre":
                return shown
            if dest is None:
                # same-page anchor or Stata's own help: no link
                return shown
            page, anchor = dest
            href = ("" if page == self.page else page + (".qmd" if self.mode == "md" else ".html"))
            if anchor:
                href += "#" + anchor
            if not href:
                return shown
            if self.mode == "md" and not in_code:
                return "[" + shown + "](" + href + ")"
            return '<a href="' + href + '">' + shown + "</a>"
        if name == "browse":
            m = re.match(r'"([^"]*)"(?::(.*))?$', rest, re.S)
            url, label = (m.group(1), m.group(2) or m.group(1)) if m else (rest, rest)
            label_r = r(label, in_code=in_code)
            if url.startswith("mailto:") or self.mode == "pre":
                return label_r
            if self.mode == "md" and not in_code:
                return "[" + label_r + "](" + url + ")"
            return '<a href="' + esc_html(url) + '">' + label_r + "</a>"
        if name == "stata":
            # clickable command: {stata `"cmd"':text} or {stata cmd:text}; show the text
            m = re.match(r'`"(.*?)"\'(?::(.*))?$', rest, re.S)
            if m:
                label = m.group(2) if m.group(2) is not None else m.group(1)
            else:
                cmd, colon, label = rest.partition(":")
                label = label if colon else cmd
            return r(label, in_code=in_code)
        if name == "c":
            return {"-(": "{", ")-": "}", "|": "|", "'": "'"}.get(rest.strip(), "")
        if name == "hline":
            return "&mdash;" if self.mode != "md" else "—"
        if name == "ifin":
            return "[<i>if</i>] [<i>in</i>]" if self.mode != "md" else "\\[*if*\\] \\[*in*\\]"
        if name == "#":
            return "#"
        if name == "space":
            return " " * int(rest or 1)
        if name in ("p_end", "...", "break", "*", "marker", "p2colreset", "-"):
            return ""
        if name == "dup":
            n, _, ch = rest.partition(":")
            return ch * int(n)
        return r(rest, in_code=in_code)


# --------------------------------------------------------------------------
# block parsing
# --------------------------------------------------------------------------

class Block:
    def __init__(self, kind, args="", text=""):
        self.kind, self.args, self.text = kind, args, text
        self.col1 = None  # for table rows

    def __repr__(self):
        return f"Block({self.kind!r}, {self.args!r}, {self.text[:40]!r}, col1={self.col1!r})"


def blocks(text):
    """Split SMCL text into a flat list of Blocks."""
    out, cur = [], None

    def close():
        nonlocal cur
        if cur is not None:
            cur.text = cur.text.strip("\n")
            out.append(cur)
        cur = None

    for line in text.split("\n"):
        stripped = line.strip()
        if not stripped:
            close()
            continue
        if stripped == "{hline}":
            close()
            out.append(Block("hline"))
            continue
        if line.startswith("{"):
            j = match_brace(line, 0)
            name, rest = split_directive(line[1:j])
            if name in BLOCK:
                close()
                remainder = line[j + 1:]
                if name in ("synopt", "p2coldent", "p2col") and not re.match(r"^\d", rest):
                    cur = Block(name)
                    cur.col1 = rest[1:] if rest.startswith(":") else rest  # '{synopt :x}' 
                    cur.text = remainder
                elif name == "p2col":  # group label: {p2col 5 24 28 2: Scalars}
                    cur = Block("group", text=rest.split(":", 1)[-1].strip())
                    close()
                    continue
                elif name in ("title", "syntab", "dlgtab", "marker"):
                    cur = Block(name, text=rest.strip())
                    close()
                    remainder = remainder.replace("{...}", "").strip()
                    if remainder:
                        cur = Block("pstd", text=remainder)
                    continue
                elif name in IGNORE:
                    cur = None
                    continue
                else:
                    cur = Block(name, args=rest.strip(), text=remainder)
                if "{p_end}" in remainder:
                    close()
                continue
        # continuation line
        if cur is None:
            cur = Block("pstd", text=line)
        else:
            cur.text += "\n" + line
        if "{p_end}" in line:
            close()
    close()
    return out


def sections(text):
    """[(title, marker, [blocks])] split at {title:...}; first item is preamble."""
    res = [("", "", [])]
    pending_marker = ""
    for b in blocks(text):
        if b.kind == "marker":
            pending_marker = b.text
            res[-1][2].append(b)
            continue
        if b.kind == "title":
            res.append((b.text, pending_marker, []))
            pending_marker = ""
            continue
        res[-1][2].append(b)
    return res


def header_version(text):
    m = re.search(r"\*!\s*version\s+([0-9.]+)\s+(\S+)", text)
    return (m.group(1), m.group(2)) if m else (None, None)


def opt_name(col1):
    """Option name from a synopt first column: '{cmd:no}{cmdab:head:er}' -> 'noheader'."""
    s = re.sub(r"^\*\s*", "", col1.strip())
    s = s.replace("[{cmd:no}]", "")
    flat = Renderer("html").render(s, in_code=True)
    flat = re.sub(r"<[^>]+>", "", flat)
    flat = html.unescape(flat).strip()
    m = re.match(r"\[?([A-Za-z_][A-Za-z0-9_]*)", flat)
    return m.group(1) if m else flat
