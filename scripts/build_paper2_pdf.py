#!/usr/bin/env python3
"""
build_paper2_pdf.py
===================
Compiles MANUSCRIPT_META_ANALYSIS.md + figures/fig{1,2,3}_*.png into a crisp,
print-ready A4 scientific preprint PDF (DESeq2_AllTime_MetaAnalysis.pdf) via
headless Chromium. Portable, zero hardcoded machine paths.
"""
from __future__ import annotations

import base64
import html
import re
import subprocess
import tempfile
from pathlib import Path

REL = Path(__file__).resolve().parent.parent
MD_PATH = REL / "MANUSCRIPT_META_ANALYSIS.md"
OUT_PDF = REL / "DESeq2_AllTime_MetaAnalysis.pdf"


def inline_md(text: str) -> str:
    # Unescape markdown-escaped pipes first, then escape HTML
    s = html.escape(text.replace(r"\|", "|"))
    # Links [label](url)
    s = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', s)
    # Inline code `...` (insert <wbr> after underscores so long pathway IDs wrap cleanly, never mid-word)
    code_slots: list[str] = []
    def _stash_code(m: re.Match) -> str:
        inner = m.group(1).replace("_", "_<wbr>")
        code_slots.append(f"<code>{inner}</code>")
        return f"\x00CODE{len(code_slots)-1}\x00"
    s = re.sub(r"`([^`]+)`", _stash_code, s)
    # Bold **...** (allow nested *italic* inside bold)
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    # Italic *...*
    s = re.sub(r"(?<!\*)\*([^*\n]+?)\*(?!\*)", r"<em>\1</em>", s)
    for idx, c_html in enumerate(code_slots):
        s = s.replace(f"\x00CODE{idx}\x00", c_html)
    return s


def embed_img(rel_path: str) -> str:
    p = (REL / rel_path).resolve()
    b64 = base64.b64encode(p.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def md_to_html(md_text: str) -> str:
    lines = md_text.splitlines()
    out: list[str] = []
    i = 0
    n = len(lines)
    in_ul = False
    in_ol = False

    def close_lists():
        nonlocal in_ul, in_ol
        if in_ul:
            out.append("</ul>")
            in_ul = False
        if in_ol:
            out.append("</ol>")
            in_ol = False

    while i < n:
        ln = lines[i]
        s = ln.strip()

        if not s:
            close_lists()
            i += 1
            continue

        if s == "---":
            close_lists()
            out.append("<hr>")
            i += 1
            continue

        # Image ![alt](path)
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", s)
        if m_img:
            close_lists()
            alt, src = m_img.group(1), m_img.group(2)
            uri = embed_img(src)
            fig_cls = ' class="case-fig"' if "figures/cases/" in src else ""
            # Check if next non-empty line is bold caption **Figure ...** or **Case Figure ...**
            cap_html = ""
            j = i + 1
            while j < n and not lines[j].strip():
                j += 1
            if j < n and (
                lines[j].strip().startswith("**Figure ")
                or lines[j].strip().startswith("**Case Figure ")
            ):
                if lines[j].strip().startswith("**Case Figure "):
                    fig_cls = ' class="case-fig"'
                cap_html = f"<figcaption>{inline_md(lines[j].strip())}</figcaption>"
                i = j
            out.append(f'<figure{fig_cls}><img src="{uri}" alt="{html.escape(alt)}">{cap_html}</figure>')
            i += 1
            continue

        # Headings
        if s.startswith("# "):
            close_lists()
            h1_html = inline_md(s[2:]).replace("Re-Executed", '<span style="white-space:nowrap">Re-Executed</span>')
            out.append(f"<h1>{h1_html}</h1>")
            i += 1
            continue
        if s.startswith("## "):
            close_lists()
            out.append(f"<h2>{inline_md(s[3:])}</h2>")
            i += 1
            continue
        if s.startswith("### "):
            close_lists()
            out.append(f"<h3>{inline_md(s[4:])}</h3>")
            i += 1
            continue
        if s.startswith("#### "):
            close_lists()
            out.append(f"<h4>{inline_md(s[5:])}</h4>")
            i += 1
            continue

        # Markdown table (bind preceding caption + table; allow clean multi-page flow for long tables)
        if s.startswith("|") and i + 1 < n and lines[i + 1].strip().startswith("|---"):
            close_lists()
            cap_elem = ""
            if out and out[-1].startswith('<p class="tbl-cap">'):
                cap_elem = out.pop()
            split_row = lambda line: [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]
            hdr = split_row(s)
            aligns = split_row(lines[i + 1])
            cls_map = []
            for a in aligns:
                cls_map.append("num" if a.endswith(":") and not a.startswith(":") else "")
            body_rows = []
            i += 2
            while i < n and lines[i].strip().startswith("|"):
                row = split_row(lines[i])
                body_rows.append("<tr>" + "".join(
                    f'<td class="{cls_map[k] if k < len(cls_map) else ""}">{inline_md(c)}</td>'
                    for k, c in enumerate(row)
                ) + "</tr>")
                i += 1
            note_html = ""
            j = i
            while j < n and not lines[j].strip():
                j += 1
            if j < n and re.match(r"^\*Table\s+\d+\s+footnote:", lines[j].strip()):
                note_html = f'<p class="tbl-note">{inline_md(lines[j].strip())}</p>'
                i = j + 1
            wrap_cls = "tbl-block tbl-block-long" if len(body_rows) > 14 else "tbl-block"
            tbl_html = [
                f'<div class="{wrap_cls}">',
                cap_elem,
                "<table><thead><tr>"
                + "".join(
                    f'<th class="{cls_map[k] if k < len(cls_map) else ""}">{inline_md(c)}</th>'
                    for k, c in enumerate(hdr)
                )
                + "</tr></thead><tbody>",
                *body_rows,
                "</tbody></table>",
                note_html,
                "</div>",
            ]
            out.append("".join(tbl_html))
            continue

        # Unordered list
        if s.startswith("- "):
            if in_ol:
                out.append("</ol>")
                in_ol = False
            if not in_ul:
                out.append("<ul>")
                in_ul = True
            out.append(f"<li>{inline_md(s[2:])}</li>")
            i += 1
            continue

        # Ordered list
        m_ol = re.match(r"^(\d+)\.\s+(.*)$", s)
        if m_ol:
            if in_ul:
                out.append("</ul>")
                in_ul = False
            if not in_ol:
                start_num = int(m_ol.group(1))
                in_refs = any(h.startswith("<h2>References") or h.startswith("<h3>Complete Bibliography") for h in out[-6:])
                cls_attr = ' class="refs-list"' if in_refs else ""
                start_attr = f' start="{start_num}"' if start_num != 1 else ""
                out.append(f"<ol{cls_attr}{start_attr}>")
                in_ol = True
            out.append(f"<li>{inline_md(m_ol.group(2))}</li>")
            i += 1
            continue

        # Fenced code block ``` (bind preceding Box blockquote + code block so Box 1 never orphans!)
        if s.startswith("```"):
            close_lists()
            code_lines = []
            i += 1
            while i < n and not lines[i].strip().startswith("```"):
                code_lines.append(lines[i])
                i += 1
            if i < n:
                i += 1
            pre_html = f"<pre><code>{html.escape(chr(10).join(code_lines))}</code></pre>"
            if out and out[-1].startswith("<blockquote>"):
                bq_elem = out.pop()
                out.append(f'<div class="tbl-block">{bq_elem}{pre_html}</div>')
            else:
                out.append(pre_html)
            continue

        # Blockquote >
        if s.startswith("> "):
            close_lists()
            bq_lines = []
            while i < n and lines[i].strip().startswith(">"):
                bq_lines.append(lines[i].strip().lstrip(">").strip())
                i += 1
            out.append(f"<blockquote><p>{inline_md(' '.join(bq_lines))}</p></blockquote>")
            continue

        # Paragraph (merge consecutive plain lines, handling trailing two-space line breaks)
        close_lists()
        para = [ln]
        i += 1
        while i < n and lines[i].strip() and not lines[i].strip().startswith(("#", "- ", "|", "![", "---", "```", ">")) and not re.match(r"^\d+\.\s+", lines[i].strip()):
            para.append(lines[i])
            i += 1
        if len(para) > 1 and any(p.endswith("  ") for p in para[:-1]):
            joined = "<br>".join(inline_md(p.strip()) for p in para)
            out.append(f'<p class="meta-block">{joined}</p>')
        else:
            joined = " ".join(p.strip() for p in para)
            cls = ' class="tbl-cap"' if joined.startswith("**Table ") else ""
            out.append(f"<p{cls}>{inline_md(joined)}</p>")

    close_lists()
    return "\n".join(out)


CSS = """
@page {
  size: A4;
  margin: 20mm 19mm 21mm 19mm;
  @bottom-center {
    content: "Kamholtz (2026) · All-Time DESeq2 lfcShrink() Shift-Bug Meta-Analysis · Page " counter(page) " of " counter(pages);
    font-family: "DejaVu Sans", system-ui, sans-serif;
    font-size: 8.5pt;
    color: #64748B;
  }
}
* { box-sizing: border-box; }
body {
  font-family: "Georgia", "Liberation Serif", serif;
  font-size: 10.8pt;
  line-height: 1.52;
  color: #111827;
  margin: 0;
}
h1 {
  font-family: "DejaVu Sans", system-ui, sans-serif;
  font-size: 19pt;
  line-height: 1.22;
  color: #0F172A;
  margin: 0 0 12px;
  letter-spacing: -0.02em;
}
h2 {
  font-family: "DejaVu Sans", system-ui, sans-serif;
  font-size: 13.5pt;
  color: #0F172A;
  margin: 22px 0 9px;
  padding-bottom: 4px;
  border-bottom: 1.3px solid #0F172A;
  break-after: avoid;
}
h3 {
  font-family: "DejaVu Sans", system-ui, sans-serif;
  font-size: 11.5pt;
  color: #1E293B;
  margin: 15px 0 6px;
  break-after: avoid;
  page-break-after: avoid;
}
h4 {
  font-family: "DejaVu Sans", system-ui, sans-serif;
  font-size: 10.6pt;
  color: #0F172A;
  margin: 18px 0 7px;
  padding-top: 8px;
  border-top: 0.8px solid #CBD5E1;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 10px; text-align: left; }
p.meta-block {
  font-family: "DejaVu Sans", system-ui, sans-serif;
  font-size: 9.8pt;
  line-height: 1.55;
  color: #334155;
  background: #F8FAFC;
  border-left: 3.5px solid #1D4ED8;
  padding: 10px 14px;
  margin: 0 0 14px;
  text-align: left;
}
.tbl-block {
  break-inside: avoid;
  page-break-inside: avoid;
  margin: 12px 0 14px;
}
.tbl-block.tbl-block-long {
  break-inside: auto;
  page-break-inside: auto;
}
.tbl-block-long thead { display: table-header-group; }
.tbl-block-long tr { break-inside: avoid; page-break-inside: avoid; }
p.tbl-note {
  font-family: "DejaVu Sans", system-ui, sans-serif;
  font-size: 8.2pt;
  line-height: 1.42;
  color: #475569;
  margin: 6px 0 0;
}
p.tbl-cap {
  font-family: "DejaVu Sans", system-ui, sans-serif;
  font-size: 9.2pt;
  line-height: 1.4;
  color: #0F172A;
  margin: 0 0 5px;
  text-align: left;
  break-after: avoid;
  break-inside: avoid;
}
ul, ol { margin: 5px 0 11px; padding-left: 22px; }
li { margin-bottom: 5px; text-align: left; }
ol.refs-list {
  font-family: "DejaVu Sans", system-ui, sans-serif;
  font-size: 7.8pt;
  line-height: 1.38;
  color: #1E293B;
  padding-left: 26px;
}
ol.refs-list li { margin-bottom: 2.8px; }
code {
  font-family: "DejaVu Sans Mono", ui-monospace, monospace;
  font-size: 9.4pt;
  background: #F1F5F9;
  padding: 1px 3.5px;
  border-radius: 2px;
  color: #0F172A;
}
pre {
  background: #F8FAFC;
  border: 1px solid #CBD5E1;
  border-left: 3.5px solid #1D4ED8;
  border-radius: 3px;
  padding: 10px 13px;
  margin: 10px 0 13px;
  break-inside: avoid;
}
pre code {
  background: transparent;
  padding: 0;
  font-size: 8.8pt;
  line-height: 1.46;
  display: block;
  white-space: pre-wrap;
}
blockquote {
  margin: 11px 0 13px;
  padding: 10px 14px;
  background: #EFF6FF;
  border-left: 3.5px solid #1D4ED8;
  border-radius: 0 3px 3px 0;
  break-inside: avoid;
}
blockquote p {
  margin: 0;
  font-size: 10.6pt;
  line-height: 1.5;
  color: #0F172A;
  text-align: left;
}
h1 code { font-size: 0.92em; background: none; padding: 0; }
h2 code, h3 code, h4 code { font-size: 0.92em; }
a { color: #1D4ED8; text-decoration: none; }
hr { border: none; border-top: 1px solid #CBD5E1; margin: 14px 0; }
table {
  width: 100%;
  border-collapse: collapse;
  font-family: "DejaVu Sans", system-ui, sans-serif;
  font-size: 8.0pt;
  margin: 0;
}
th, td {
  border-bottom: 0.7px solid #CBD5E1;
  padding: 5px 5.5px;
  text-align: left;
  vertical-align: top;
  overflow-wrap: break-word;
  word-break: normal;
}
td:first-child code { white-space: nowrap; }
td code { font-size: 7.4pt; background: #F1F5F9; padding: 0.5px 2.5px; }
th {
  background: #F1F5F9;
  border-top: 1.3px solid #0F172A;
  border-bottom: 1.3px solid #0F172A;
  font-weight: 700;
  color: #0F172A;
  white-space: normal;
}
th.num { text-align: right; white-space: normal; }
td.num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
figure {
  margin: 14px 0 16px;
  padding: 8px;
  border: 0.7px solid #E2E8F0;
  background: #FFFFFF;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.case-fig {
  margin: 10px 0 16px;
  padding: 7px;
  background: #FAFBFD;
  border: 0.7px solid #CBD5E1;
}
figure img { width: 100%; height: auto; display: block; }
figcaption {
  font-family: "DejaVu Sans", system-ui, sans-serif;
  font-size: 9.1pt;
  line-height: 1.46;
  color: #334155;
  margin-top: 8px;
  text-align: left;
}
"""


def main() -> int:
    body = md_to_html(MD_PATH.read_text(encoding="utf-8"))
    doc = f"""<!DOCTYPE html>
<html lang="en-AU">
<head>
<meta charset="utf-8">
<title>Not Just Sign Flips: Hidden DEGs, Fold-Change Shifts, and 21,685 Perturbed Pathway Calls Across 190 Re-Executed DESeq2 Studies</title>
<style>{CSS}</style>
</head>
<body>
{body}
</body>
</html>
"""
    with tempfile.NamedTemporaryFile("w", suffix=".html", delete=False, encoding="utf-8") as tf:
        tf.write(doc)
        tmp_html = Path(tf.name)
    try:
        cmd = [
            "chromium",
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            "--no-pdf-header-footer",
            f"--print-to-pdf={OUT_PDF}",
            f"file://{tmp_html}",
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    finally:
        tmp_html.unlink(missing_ok=True)
    print(f"Built {OUT_PDF} ({OUT_PDF.stat().st_size / 1024:.1f} KB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
