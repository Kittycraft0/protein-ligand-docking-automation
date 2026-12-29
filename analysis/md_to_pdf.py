#!/usr/bin/env python3
"""Render a Markdown report to a typeset, submission-ready PDF.

Uses Python-Markdown for HTML and headless Chrome for the PDF, because neither
pandoc/LaTeX nor WeasyPrint's GTK stack is available on this Windows host.

    python analysis/md_to_pdf.py reports/ABA_analogue_screening_report.md

Writes <report>.html next to the source (kept: it is a useful artefact in its own
right) and <report>.pdf.
"""
from __future__ import annotations

import argparse
import base64
import mimetypes
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import markdown

CHROME_CANDIDATES = [
    r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
    r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    "google-chrome",
    "chromium",
]

CSS = """
@page { size: A4; margin: 20mm 18mm 18mm 18mm; }
@page :first { margin-top: 26mm; }

html { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
body {
  font-family: "Charter", "Georgia", "Times New Roman", serif;
  font-size: 10.2pt;
  line-height: 1.52;
  color: #191919;
  background: #ffffff;
  margin: 0;
  hyphens: auto;
  text-align: justify;
}

.byline {
  font-family: "Inter", "Segoe UI", Arial, sans-serif;
  font-size: 9.4pt;
  line-height: 1.5;
  color: #4a4a4a;
  text-align: left;
  margin: 0 0 1.6em;
}
.byline strong { color: #191919; font-size: 10pt; }
h1, h2, h3, h4 {
  font-family: "Inter", "Segoe UI", "Helvetica Neue", Arial, sans-serif;
  color: #121212;
  line-height: 1.22;
  text-align: left;
  break-after: avoid-page;
  page-break-after: avoid;
}
h1 { font-size: 20pt; font-weight: 700; letter-spacing: -0.015em; margin: 0 0 .35em; }
h2 {
  font-size: 13.2pt; font-weight: 650; margin: 1.9em 0 .55em;
  padding-bottom: .28em; border-bottom: 1.5px solid #d8d8d8;
  break-before: auto;
}
h3 { font-size: 11pt; font-weight: 650; margin: 1.35em 0 .4em; color: #2b2b2b; }
h4 { font-size: 10.2pt; font-weight: 650; margin: 1.1em 0 .35em; color: #3a3a3a; }

/* The subtitle line directly under the title. */
h1 + h3 {
  font-size: 11.6pt; font-weight: 450; color: #4a4a4a;
  margin: 0 0 1.1em; line-height: 1.38; max-width: 46em;
}

p { margin: 0 0 .62em; orphans: 2; widows: 2; }
ul, ol { margin: 0 0 .7em; padding-left: 1.35em; }
li { margin-bottom: .22em; }

strong { font-weight: 650; }
em { font-style: italic; }

code, kbd, samp {
  font-family: "JetBrains Mono", "Cascadia Mono", Consolas, monospace;
  font-size: .86em;
  background: #f3f3f3;
  padding: .08em .3em;
  border-radius: 3px;
}
pre {
  background: #f7f7f7;
  border: 1px solid #e4e4e4;
  border-left: 3px solid #257de0;
  border-radius: 4px;
  padding: .7em .9em;
  overflow-x: auto;
  font-size: 8.8pt;
  line-height: 1.42;
  break-inside: avoid-page;
  page-break-inside: avoid;
  text-align: left;
}
pre code { background: none; padding: 0; font-size: 1em; }

table {
  border-collapse: collapse;
  width: 100%;
  margin: .85em 0 1.1em;
  font-size: 8.6pt;
  font-family: "Inter", "Segoe UI", Arial, sans-serif;
  break-inside: avoid-page;
  page-break-inside: avoid;
  text-align: left;
}
thead { background: #f2f4f7; }
th {
  text-align: left;
  font-weight: 650;
  padding: .42em .55em;
  border-bottom: 1.4px solid #c2c8d0;
  color: #1c1c1c;
  line-height: 1.3;
}
td {
  padding: .36em .55em;
  border-bottom: .6px solid #e6e6e6;
  vertical-align: top;
  line-height: 1.35;
}
tbody tr:nth-child(even) { background: #fafafa; }

blockquote {
  margin: .9em 0;
  padding: .1em 0 .1em 1em;
  border-left: 3px solid #d0d0d0;
  color: #444;
}

hr {
  border: none;
  border-top: .8px solid #dcdcdc;
  margin: 1.8em 0;
}

a { color: #1a5fb4; text-decoration: none; }

img { max-width: 100%; height: auto; break-inside: avoid-page; }

/* Keep each top-level section from starting with a widowed heading. */
h2 { string-set: section content(); }

/* On screen the same document reads as a web page: a measured column on a
   neutral ground, slightly larger type, and dark mode. Print is unaffected. */
@media screen {
  html { background: #f4f4f3; }
  body {
    max-width: 46em;
    margin: 0 auto;
    padding: 3.5rem 1.6rem 6rem;
    background: #ffffff;
    font-size: 11.6pt;
    box-shadow: 0 0 0 1px #e8e8e6;
  }
  table { font-size: 9.9pt; }
  pre { font-size: 10pt; }
  img { display: block; margin: 1.2em auto; }
}

@media screen and (prefers-color-scheme: dark) {
  html { background: #0f0f0f; }
  body { background: #191919; color: #efefef; box-shadow: 0 0 0 1px #2a2a2a; }
  h1, h2, h3, h4 { color: #f5f5f5; }
  h1 + h3, .byline { color: #b4b4b4; }
  .byline strong { color: #efefef; }
  h2 { border-bottom-color: #343434; }
  code, kbd, samp { background: #262626; }
  pre { background: #1f1f1f; border-color: #2f2f2f; }
  thead { background: #232323; }
  th { color: #efefef; border-bottom-color: #3a3a3a; }
  td { border-bottom-color: #2a2a2a; }
  tbody tr:nth-child(even) { background: #1e1e1e; }
  hr { border-top-color: #303030; }
  blockquote { border-left-color: #3a3a3a; color: #bdbdbd; }
  a { color: #6ea8f0; }
  img { background: #fff; border-radius: 6px; padding: 6px; }
}
"""

SEARCH_META = (
    "A technical report on a structure-based virtual screen for abscisic-acid "
    "receptor agonists: roughly 179,000 AutoDock Vina runs across thirteen PYR/PYL "
    "crystal structures, a five-axis consensus triage, an off-target counter-screen, and "
    "GPU molecular dynamics of the survivors. Readers scroll a long typeset "
    "scientific paper with tables of candidate compounds, chemical-structure "
    "figures and a stated list of limitations. Also known as a drought-tolerance "
    "agrochemical screening report or an ABA analogue discovery write-up."
)


def embed_images(html: str, base: Path) -> str:
    """Inline local images as data URIs so Chrome needs no file access."""

    def repl(m: re.Match) -> str:
        src = m.group(2)
        if src.startswith(("http://", "https://", "data:")):
            return m.group(0)
        p = (base / src).resolve()
        if not p.is_file():
            return m.group(0)
        mime = mimetypes.guess_type(p.name)[0] or "image/png"
        b64 = base64.b64encode(p.read_bytes()).decode("ascii")
        return f'{m.group(1)}data:{mime};base64,{b64}{m.group(3)}'

    return re.sub(r'(<img[^>]*\ssrc=")([^"]+)(")', repl, html)


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if os.path.isabs(c):
            if Path(c).is_file():
                return c
        else:
            w = shutil.which(c)
            if w:
                return w
    raise SystemExit("no Chrome/Edge/Chromium found for PDF rendering")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", help="Markdown file")
    ap.add_argument("--out", default=None, help="output PDF (default: alongside source)")
    ap.add_argument("--html-only", action="store_true")
    args = ap.parse_args()

    src = Path(args.source).resolve()
    text = src.read_text(encoding="utf-8")

    body = markdown.markdown(
        text,
        extensions=["tables", "fenced_code", "attr_list", "sane_lists", "toc", "md_in_html"],
        output_format="html5",
    )
    body = embed_images(body, src.parent)

    title = next((l.lstrip("# ").strip() for l in text.splitlines() if l.startswith("# ")), src.stem)

    html = (
        '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
        '<meta name="viewport" content="width=device-width, initial-scale=1">\n'
        f"<title>{title}</title>\n"
        f'<meta name="claude:search" content="{SEARCH_META}">\n'
        f"<style>{CSS}</style>\n</head>\n<body>\n"
        f"{body}\n</body>\n</html>\n"
    )

    html_path = src.with_suffix(".html")
    html_path.write_text(html, encoding="utf-8")
    print(f"wrote {html_path}  ({len(html) / 1024:.0f} kB)")
    if args.html_only:
        return 0

    pdf_path = Path(args.out).resolve() if args.out else src.with_suffix(".pdf")
    chrome = find_chrome()
    with tempfile.TemporaryDirectory() as tmp:
        cmd = [
            chrome,
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            f"--user-data-dir={tmp}",
            "--no-pdf-header-footer",
            "--run-all-compositor-stages-before-draw",
            "--virtual-time-budget=10000",
            f"--print-to-pdf={pdf_path}",
            html_path.as_uri(),
        ]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    if not pdf_path.is_file():
        sys.stderr.write(r.stdout + "\n" + r.stderr + "\n")
        raise SystemExit("Chrome did not produce a PDF")
    print(f"wrote {pdf_path}  ({pdf_path.stat().st_size / 1024:.0f} kB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
