#!/usr/bin/env python3
"""Link checker for the plssem website (standard library only).

Usage:
  python3 website/_tools/check_links.py            check the rendered site in docs/
  python3 website/_tools/check_links.py --source   check the .qmd sources (no Quarto needed)
  add --offline to skip external URLs

Rendered mode: every href/src in docs/**/*.html must point to an existing file (and,
for #fragments, an existing id). Source mode: relative links and includes in the .qmd
files and generated partials must exist. In both modes external http(s) links are
requested once each (HEAD, then GET); 401/403/429 are reported as 'unverifiable'
(sites that refuse automated clients), other failures as errors.
"""
import html
import re
import sys
import urllib.request
from html.parser import HTMLParser
from pathlib import Path

SITE = Path(__file__).resolve().parent.parent
DOCS = SITE.parent / "docs"
UA = {"User-Agent": "Mozilla/5.0 (compatible; link-checker)"}
# links that exist only once the website branch is merged into master
PENDING_MERGE = ("github.com/sergioventurini/plssem/blob/master/website/",
                 "sergioventurini.github.io/plssem")


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links, self.ids = [], set()

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if "id" in a:
            self.ids.add(a["id"])
        for k in ("href", "src"):
            if a.get(k) and tag in ("a", "img", "link", "script", "source"):
                self.links.append(a[k])


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def doi_registered(u):
    """A DOI is valid if doi.org redirects it (publisher pages often refuse robots)."""
    opener = urllib.request.build_opener(NoRedirect)
    try:
        opener.open(urllib.request.Request(u, headers=UA, method="HEAD"), timeout=30)
        return True
    except urllib.error.HTTPError as e:
        return 300 <= e.code < 400
    except Exception:
        return False


def check_external(urls):
    errors, unverifiable = [], []
    for u in sorted(urls):
        if u.startswith("https://doi.org/"):
            if not doi_registered(u):
                errors.append((u, "DOI not resolved by doi.org"))
            continue
        if any(p in u for p in PENDING_MERGE):
            unverifiable.append((u, "exists only after the website branch is published"))
            continue
        status = None
        for method in ("HEAD", "GET"):
            try:
                req = urllib.request.Request(u, headers=UA, method=method)
                with urllib.request.urlopen(req, timeout=30) as r:
                    status = r.status
                break
            except urllib.error.HTTPError as e:
                status = e.code
                if method == "GET" or e.code not in (403, 404, 405, 501):
                    break
            except Exception as e:  # network error
                status = str(e)
                break
        if status in (200, 202):
            continue
        if status in (401, 403, 429):
            unverifiable.append((u, status))
        else:
            errors.append((u, status))
    return errors, unverifiable


def rendered(offline):
    if not DOCS.exists():
        sys.exit("docs/ does not exist: render the site first (cd website && quarto render)")
    pages, errors, external = {}, [], set()
    for f in DOCS.rglob("*.html"):
        p = Links()
        p.feed(f.read_text(errors="replace"))
        pages[f] = p
    for f, p in pages.items():
        for link in p.links:
            link = html.unescape(link)
            if link.startswith(("http://", "https://")):
                external.add(link.split("#")[0])
                continue
            if link.startswith(("mailto:", "javascript:", "data:")):
                continue
            path, _, frag = link.partition("#")
            target = (f.parent / path).resolve() if path else f
            if target.is_dir():
                target = target / "index.html"
            if not target.exists():
                errors.append(f"{f.relative_to(DOCS)}: broken link {link}")
            elif frag and target.suffix == ".html":
                ids = pages[target].ids if target in pages else set()
                if frag not in ids:
                    errors.append(f"{f.relative_to(DOCS)}: missing anchor {link}")
    return errors, external


def source(offline):
    errors, external = [], set()
    files = list(SITE.rglob("*.qmd")) + list((SITE / "reference" / "_gen").rglob("*.md")) \
        + list((SITE / "examples" / "_out").rglob("*.md"))
    for f in files:
        text = f.read_text()
        for inc in re.findall(r"\{\{<\s*include\s+(\S+)\s*>\}\}", text):
            if not (f.parent / inc).exists():
                errors.append(f"{f.relative_to(SITE)}: missing include {inc}")
        body = re.sub(r"```.*?```", "", text, flags=re.S)  # not inside code blocks
        links = re.findall(r"\]\(([^)\s]+)\)", body) + re.findall(r'(?:href|src)="([^"]+)"', body) \
            + re.findall(r"<(https?://[^>]+)>", body)
        for link in links:
            if link.startswith(("http://", "https://")):
                external.add(link.split("#")[0])
                continue
            path = link.split("#")[0]
            if not path or path.startswith("mailto:"):
                continue
            base = f.parent
            if "_gen" in f.parts:  # partials are included by the pages in reference/
                base = SITE / "reference"
            if "_out" in f.parts:
                base = SITE / "examples"
            target = (base / path)
            if path.endswith(".html"):
                target = target.with_suffix(".qmd")
            if not target.exists():
                errors.append(f"{f.relative_to(SITE)}: broken link {link}")
    for bib in re.findall(r"(?:doi|url)\s*=\s*\{([^}]+)\}",
                          "\n".join(l for l in (SITE / "references.bib").read_text().split("\n")
                                    if not l.lstrip().startswith("%"))):
        external.add(bib if bib.startswith("http") else "https://doi.org/" + bib)
    return errors, external


def main():
    offline = "--offline" in sys.argv
    errors, external = (source if "--source" in sys.argv else rendered)(offline)
    unverifiable = []
    if not offline:
        ext_err, unverifiable = check_external(external)
        errors += [f"external link {u}: {s}" for u, s in ext_err]
    print(f"{len(external)} external links checked" if not offline else "external links skipped")
    for u, s in unverifiable:
        print(f"  unverifiable ({s}): {u}")
    if errors:
        print("ERRORS:")
        for e in errors:
            print("  " + e)
        sys.exit(1)
    print("no broken links")


if __name__ == "__main__":
    main()
