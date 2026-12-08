#!/usr/bin/env python3
"""
build_paper2_html.py
====================
Converts MANUSCRIPT_META_ANALYSIS.md into a PMC-style full-article HTML companion
(/home/ben/Projects/whetstone-site/public/deseq2/meta-analysis.html) styled in Whetstone's
design system, and copies the 5 publication PNG figures (figures/fig{1..5}_*.png)
into /home/ben/Projects/whetstone-site/public/deseq2/figures/.
"""
from __future__ import annotations

import argparse
import html
import re
import shutil
from pathlib import Path

REL = Path(__file__).resolve().parent.parent
DEFAULT_MD = REL / "MANUSCRIPT_META_ANALYSIS.md"
DEFAULT_OUT_DIR = Path("/home/ben/Projects/whetstone-site/public/deseq2")

SITE_DESEQ2_URL = "https://whetstone.com.au/deseq2/compendium"
SITE_META_URL = "https://whetstone.com.au/deseq2/meta-analysis"
PART1_SITE_URL = "https://whetstone.com.au/deseq2/"
PART1_DOI_URL = "https://doi.org/10.5281/zenodo.24589134"
PAPER2_DOI = "10.5281/zenodo.24976063"
PAPER2_DOI_URL = "https://doi.org/10.5281/zenodo.24976063"
GITHUB_REPO_URL = "https://github.com/bennybuoy/deseq2-alltime-meta-analysis"
PDF_FILENAME = "DESeq2_AllTime_MetaAnalysis.pdf"


def slugify(text: str, used: set[str]) -> str:
    plain = re.sub(r"`([^`]*)`", r"\1", text)
    plain = re.sub(r"\*\*([^*]+)\*\*", r"\1", plain)
    plain = re.sub(r"\*([^*]+)\*", r"\1", plain)
    plain = re.sub(r"\[[^\]]+\]", "", plain)
    slug = re.sub(r"[^a-z0-9]+", "-", plain.lower()).strip("-")
    if not slug:
        slug = "section"
    base = slug
    k = 2
    while slug in used:
        slug = f"{base}-{k}"
        k += 1
    used.add(slug)
    return slug


def collect_live_dossiers(papers_dir: Path) -> set[str]:
    if not papers_dir.is_dir():
        return set()
    return {p.stem for p in papers_dir.glob("*.html")}


def collect_reference_numbers(md_text: str) -> set[int]:
    parts = re.split(r"^##\s+References\s*$", md_text, maxsplit=1, flags=re.M)
    if len(parts) < 2:
        return set()
    return {int(m.group(1)) for m in re.finditer(r"^(\d+)\.\s+", parts[1], flags=re.M)}


def copy_publication_figures(src_fig_dir: Path, dst_fig_dir: Path) -> list[Path]:
    dst_fig_dir.mkdir(parents=True, exist_ok=True)
    copied: list[Path] = []
    for src in sorted(src_fig_dir.glob("fig[1-5]_*.png")):
        dst = dst_fig_dir / src.name
        shutil.copy2(src, dst)
        copied.append(dst)
    src_cases = src_fig_dir / "cases"
    if src_cases.is_dir():
        dst_cases = dst_fig_dir / "cases"
        dst_cases.mkdir(parents=True, exist_ok=True)
        for src in sorted(src_cases.glob("fig_case_*.png")):
            dst = dst_cases / src.name
            shutil.copy2(src, dst)
            copied.append(dst)
    return copied


def make_inline_renderer(
    live_dossiers: set[str],
    valid_refs: set[int],
    valid_figs: set[str],
    valid_tbls: set[str],
    valid_boxes: set[str],
):
    """Return an inline markdown renderer with dossier, citation, DOI, and xref linking."""

    def _link_dossier_token(token: str, wrapped_in_code: bool) -> str:
        if token in live_dossiers:
            inner = f"<code>{token}</code>" if wrapped_in_code else token
            cls = "pmc-link pmc-code-link" if wrapped_in_code else "pmc-link"
            return (
                f'<a class="{cls}" href="papers/{token}.html" '
                f'title="Open interactive study dossier for {token}">{inner}</a>'
            )
        return f"<code>{token}</code>" if wrapped_in_code else token

    def _replace_citation_group(m: re.Match) -> str:
        inner = m.group(1)
        nums = [int(x) for x in re.findall(r"\d+", inner)]
        if not nums or not all(n in valid_refs for n in nums):
            return m.group(0)

        def _link_num(nm: re.Match) -> str:
            val = nm.group(0)
            return f'<a class="cite-link" href="#ref-{val}" data-ref="{val}">{val}</a>'

        linked = re.sub(r"\d+", _link_num, inner)
        return f'<span class="cite-grp">[{linked}]</span>'

    def _replace_xref(m: re.Match) -> str:
        kind = m.group(1)
        num = m.group(2)
        panel = m.group(3) or ""
        target = None
        if kind == "Figure" and num in valid_figs:
            target = f"fig-{num}"
        elif kind == "Table" and num in valid_tbls:
            target = f"tbl-{num}"
        elif kind == "Box" and num in valid_boxes:
            target = f"box-{num}"
        if not target:
            return m.group(0)
        return f'<a class="xref" href="#{target}"><strong>{kind} {num}{panel}</strong></a>'

    def render_inline(
        text: str,
        *,
        link_citations: bool = True,
        link_xrefs: bool = True,
        link_bare_dois: bool = False,
    ) -> str:
        s = html.escape(text.replace(r"\|", "|"))

        # Stash inline links [label](url) first so inner tokens are not re-linked.
        link_slots: list[str] = []

        def _stash_md_link(m: re.Match) -> str:
            label_raw, url_raw = m.group(1), m.group(2)
            # Rewrite self-link to compendium root into clean relative link if exact match
            href = url_raw
            ext = href.startswith("http://") or href.startswith("https://")
            attrs = ' target="_blank" rel="noopener"' if ext else ""
            link_slots.append(f'<a href="{href}"{attrs}>{label_raw}</a>')
            return f"\x00LNK{len(link_slots) - 1}\x00"

        s = re.sub(r"\[([^\]]+)\]\((https?://[^)\s]+|[^)\s]+)\)", _stash_md_link, s)

        # Stash inline code `...` (converting exact live PMCID/PMID tokens into clickable dossier chips).
        code_slots: list[str] = []

        def _stash_code(m: re.Match) -> str:
            raw = m.group(1)
            if re.fullmatch(r"(?:PMC|PMID)\d+", raw) and raw in live_dossiers:
                code_slots.append(_link_dossier_token(raw, wrapped_in_code=True))
            else:
                inner = raw.replace("_", "_<wbr>")
                code_slots.append(f"<code>{inner}</code>")
            return f"\x00CODE{len(code_slots) - 1}\x00"

        s = re.sub(r"`([^`]+)`", _stash_code, s)

        # Bold **...** and italic *...*
        s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
        s = re.sub(r"(?<!\*)\*([^*\n]+?)\*(?!\*)", r"<em>\1</em>", s)

        # Cross-references to Figures, Tables, and Boxes in body prose
        if link_xrefs:
            s = re.sub(
                r"<strong>(Figure|Table|Box)\s+(\d+)([A-Z]?)</strong>",
                _replace_xref,
                s,
            )

        # Numeric citation groups like [75], [4,5], [6-8], [12-201]
        if link_citations:
            s = re.sub(r"\[(\d+(?:\s*[-,]\s*\d+)*)\]", _replace_citation_group, s)

        # Bare PMCID / PMID tokens outside inline code (e.g. References or plain prose)
        def _replace_bare_id(m: re.Match) -> str:
            tok = m.group(0)
            if tok in live_dossiers:
                return _link_dossier_token(tok, wrapped_in_code=False)
            return tok

        s = re.sub(r"\b(?:PMC|PMID)\d+\b", _replace_bare_id, s)

        # Bare DOI links in References (e.g. DOI: 10.1038/s41586-026-10679-1.)
        if link_bare_dois:
            def _replace_doi(m: re.Match) -> str:
                doi_raw = m.group(1)
                trailing = ""
                while doi_raw and doi_raw[-1] in ".,;)":
                    trailing = doi_raw[-1] + trailing
                    doi_raw = doi_raw[:-1]
                return (
                    f'DOI: <a class="doi-link" href="https://doi.org/{doi_raw}" '
                    f'target="_blank" rel="noopener">{doi_raw}</a>{trailing}'
                )

            s = re.sub(r"DOI:\s+(10\.\d{4,9}/[^\s<]+)", _replace_doi, s)

            # Style trailing reference control/benchmark tags nicely
            s = re.sub(
                r"\[(Unaffected workflow control|Diagnostic benchmark|Author-patched control)\]",
                r'<span class="ref-badge">\1</span>',
                s,
            )

        # Restore stashed code and markdown links
        for idx, c_html in enumerate(code_slots):
            s = s.replace(f"\x00CODE{idx}\x00", c_html)
        for idx, l_html in enumerate(link_slots):
            s = s.replace(f"\x00LNK{idx}\x00", l_html)

        return s

    return render_inline


def parse_front_matter(lines: list[str]) -> tuple[str, list[tuple[str, str]], int]:
    """Extract leading H1 title and Key: Value metadata lines before the first '---'."""
    i = 0
    n = len(lines)
    title = ""
    meta: list[tuple[str, str]] = []

    while i < n and not lines[i].strip():
        i += 1
    if i < n and lines[i].strip().startswith("# "):
        title = lines[i].strip()[2:].strip()
        i += 1

    while i < n:
        s = lines[i].strip()
        if not s:
            i += 1
            continue
        if s == "---":
            i += 1
            break
        if s.startswith("## "):
            break
        m_meta = re.match(r"^\*\*([^*]+?):\*\*\s*(.+)$", s)
        if m_meta:
            meta.append((m_meta.group(1).strip(), m_meta.group(2).strip()))
            i += 1
        else:
            break

    return title, meta, i


def prescan_anchors(md_text: str) -> tuple[set[str], set[str], set[str]]:
    figs = set(re.findall(r"^\*\*Figure\s+(\d+)\.", md_text, flags=re.M))
    tbls = set(re.findall(r"^\*\*Table\s+(\d+)\.", md_text, flags=re.M))
    boxes = set(re.findall(r"^>\s*\*\*Box\s+(\d+)\.", md_text, flags=re.M))
    return figs, tbls, boxes


def md_to_article(
    md_text: str,
    live_dossiers: set[str],
) -> tuple[str, list[tuple[str, str]], str, list[dict[str, str]]]:
    """Parse MANUSCRIPT_META_ANALYSIS.md into title, metadata, article HTML, and TOC items."""
    valid_refs = collect_reference_numbers(md_text)
    valid_figs, valid_tbls, valid_boxes = prescan_anchors(md_text)
    render_inline = make_inline_renderer(
        live_dossiers=live_dossiers,
        valid_refs=valid_refs,
        valid_figs=valid_figs,
        valid_tbls=valid_tbls,
        valid_boxes=valid_boxes,
    )

    lines = md_text.splitlines()
    title, meta_pairs, start_idx = parse_front_matter(lines)

    out: list[str] = []
    toc: list[dict[str, str]] = []
    used_slugs: set[str] = set()

    i = start_idx
    n = len(lines)
    in_ul = False
    in_ol = False
    in_nested_ol = False
    in_abstract = False
    in_references = False

    def close_nested_ol():
        nonlocal in_nested_ol
        if in_nested_ol:
            out.append("</ol></li>")
            in_nested_ol = False

    def close_lists():
        nonlocal in_ul, in_ol
        close_nested_ol()
        if in_ul:
            out.append("</ul>")
            in_ul = False
        if in_ol:
            out.append("</ol>")
            in_ol = False

    def close_abstract():
        nonlocal in_abstract
        if in_abstract:
            close_lists()
            out.append("</section>")
            in_abstract = False

    def peek_next_nonempty(pos: int) -> str:
        j = pos
        while j < n and not lines[j].strip():
            j += 1
        return lines[j].strip() if j < n else ""

    while i < n:
        ln = lines[i]
        s = ln.strip()

        if not s:
            close_lists()
            i += 1
            continue

        # Horizontal rules directly preceding an h2 are redundant in PMC layout
        if s == "---":
            close_lists()
            close_abstract()
            nxt = peek_next_nonempty(i + 1)
            if not nxt.startswith("## "):
                out.append("<hr>")
            i += 1
            continue

        # H2 headings
        if s.startswith("## "):
            close_lists()
            close_abstract()
            heading_raw = s[3:].strip()
            hid = slugify(heading_raw, used_slugs)
            toc.append({"level": "2", "id": hid, "text": heading_raw})

            if heading_raw.lower() == "abstract":
                in_abstract = True
                out.append(f'<section class="abstract-box" aria-labelledby="{hid}">')
                out.append(f'<h2 id="{hid}">{render_inline(heading_raw, link_citations=False, link_xrefs=False)}</h2>')
            else:
                if heading_raw.lower() == "references":
                    in_references = True
                out.append(f'<h2 id="{hid}">{render_inline(heading_raw, link_citations=False, link_xrefs=False)}</h2>')
            i += 1
            continue

        # H3 headings
        if s.startswith("### "):
            close_lists()
            heading_raw = s[4:].strip()
            hid = slugify(heading_raw, used_slugs)
            toc.append({"level": "3", "id": hid, "text": heading_raw})
            out.append(f'<h3 id="{hid}">{render_inline(heading_raw, link_citations=False, link_xrefs=False)}</h3>')
            i += 1
            continue

        # H4 headings (with deterministic id="case-<PMCID>" for Section 5.2 forensic cases)
        if s.startswith("#### "):
            close_lists()
            heading_raw = s[5:].strip()
            m_case_pmc = re.search(r"\b(PMC\d+)\b", heading_raw)
            if m_case_pmc:
                hid = f"case-{m_case_pmc.group(1)}"
                used_slugs.add(hid)
                h4_cls = ' class="case-heading"'
            else:
                hid = slugify(heading_raw, used_slugs)
                h4_cls = ""
            toc_txt = re.sub(r"`([^`]*)`", r"\1", heading_raw)
            toc_txt = re.sub(r",\s*PMID:\s*\d+", "", toc_txt)
            toc.append({"level": "4", "id": hid, "text": toc_txt})
            out.append(
                f'<h4 id="{hid}"{h4_cls}>{render_inline(heading_raw, link_citations=False, link_xrefs=False)}</h4>'
            )
            i += 1
            continue

        # Image ![alt](path) + optional following **Figure N. ...** or **Case Figure N. ...** caption
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", s)
        if m_img:
            close_lists()
            alt, src = m_img.group(1), m_img.group(2)
            fig_id = ""
            fig_label = "Figure"
            fig_cls = "art-fig case-fig" if "figures/cases/" in src else "art-fig"
            cap_html = ""
            j = i + 1
            while j < n and not lines[j].strip():
                j += 1
            if j < n and (
                lines[j].strip().startswith("**Figure ")
                or lines[j].strip().startswith("**Case Figure ")
            ):
                cap_raw = lines[j].strip()
                m_cnum = re.match(r"^\*\*Case Figure\s+(\d+)\.", cap_raw)
                m_fnum = re.match(r"^\*\*Figure\s+(\d+)\.", cap_raw)
                if m_cnum:
                    fig_id = f"case-fig-{m_cnum.group(1)}"
                    fig_label = f"Case Figure {m_cnum.group(1)}"
                    fig_cls = "art-fig case-fig"
                elif m_fnum:
                    fig_id = f"fig-{m_fnum.group(1)}"
                    fig_label = f"Figure {m_fnum.group(1)}"
                cap_html = (
                    f"<figcaption>"
                    f"{render_inline(cap_raw, link_citations=True, link_xrefs=False)}"
                    f"</figcaption>"
                )
                i = j
            id_attr = f' id="{fig_id}"' if fig_id else ""
            out.append(
                f'<figure class="{fig_cls}"{id_attr}>'
                f'<button type="button" class="fig-img-btn" data-lightbox-src="{html.escape(src)}" '
                f'data-lightbox-alt="{html.escape(alt)}" aria-label="Enlarge {html.escape(fig_label)}">'
                f'<img src="{html.escape(src)}" alt="{html.escape(alt)}" loading="lazy">'
                f'<span class="fig-zoom-hint" aria-hidden="true">Click to enlarge</span>'
                f"</button>"
                f"{cap_html}"
                f"</figure>"
            )
            i += 1
            continue

        # Markdown table (bind preceding caption + table + optional trailing *Table N footnote: ...*)
        if s.startswith("|") and i + 1 < n and lines[i + 1].strip().startswith("|---"):
            close_lists()
            cap_elem = ""
            tbl_id = ""
            if out and out[-1].startswith('<p class="tbl-cap"'):
                cap_elem = out.pop()
                m_tid = re.search(r'data-tbl-id="([^"]+)"', cap_elem)
                if m_tid:
                    tbl_id = m_tid.group(1)

            def _split_row(line: str) -> list[str]:
                return [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]

            hdr = _split_row(s)
            aligns = _split_row(lines[i + 1])
            cls_map = [
                "num" if a.endswith(":") and not a.startswith(":") else ""
                for a in aligns
            ]
            is_dense = len(hdr) >= 8
            tbl_cls = ' class="tbl-dense"' if is_dense else ""
            tbl_parts = [
                f'<div class="tbl-block" id="{tbl_id}">' if tbl_id else '<div class="tbl-block">',
                cap_elem,
                f'<div class="tbl-wrap"><table{tbl_cls}><thead><tr>',
                "".join(
                    f'<th class="{cls_map[k] if k < len(cls_map) else ""}">'
                    f"{render_inline(c, link_citations=False, link_xrefs=False)}</th>"
                    for k, c in enumerate(hdr)
                ),
                "</tr></thead><tbody>",
            ]
            i += 2
            while i < n and lines[i].strip().startswith("|"):
                row = _split_row(lines[i])
                tbl_parts.append(
                    "<tr>"
                    + "".join(
                        f'<td class="{cls_map[k] if k < len(cls_map) else ""}">'
                        f"{render_inline(c, link_citations=True, link_xrefs=False)}</td>"
                        for k, c in enumerate(row)
                    )
                    + "</tr>"
                )
                i += 1
            tbl_parts.append("</tbody></table></div>")

            # Attach immediately following italic table footnote if present
            j = i
            while j < n and not lines[j].strip():
                j += 1
            if j < n and re.match(r"^\*Table\s+\d+\s+footnote:", lines[j].strip()):
                fn_raw = lines[j].strip()
                tbl_parts.append(
                    f'<p class="tbl-note">{render_inline(fn_raw, link_citations=True, link_xrefs=False)}</p>'
                )
                i = j + 1

            tbl_parts.append("</div>")
            out.append("".join(tbl_parts))
            continue

        # Indented numbered sub-list inside an active <ul> item (e.g. "  1. ...")
        m_sub_ol = re.match(r"^(\s{2,})(\d+)\.\s+(.*)$", ln)
        if m_sub_ol and in_ul:
            if not in_nested_ol:
                # Reopen previous <li> so the nested <ol> lives validly inside it
                if out and out[-1].endswith("</li>"):
                    out[-1] = out[-1][:-5]
                    out.append('<ol class="sub-ol">')
                    in_nested_ol = True
            if in_nested_ol:
                out.append(f"<li>{render_inline(m_sub_ol.group(3))}</li>")
                i += 1
                continue

        # Unordered list
        if s.startswith("- "):
            close_nested_ol()
            if in_ol:
                out.append("</ol>")
                in_ol = False
            if not in_ul:
                out.append("<ul>")
                in_ul = True
            out.append(f"<li>{render_inline(s[2:])}</li>")
            i += 1
            continue

        # Top-level ordered list (including References 1..203)
        m_ol = re.match(r"^(\d+)\.\s+(.*)$", s)
        if m_ol:
            close_nested_ol()
            if in_ul:
                out.append("</ul>")
                in_ul = False
            num_val = int(m_ol.group(1))
            if not in_ol:
                cls_attr = ' class="refs-list"' if in_references else ""
                start_attr = f' start="{num_val}"' if num_val != 1 else ""
                out.append(f"<ol{cls_attr}{start_attr}>")
                in_ol = True
            if in_references:
                ref_html = render_inline(
                    m_ol.group(2),
                    link_citations=False,
                    link_xrefs=False,
                    link_bare_dois=True,
                )
                out.append(f'<li id="ref-{num_val}" value="{num_val}">{ref_html}</li>')
            else:
                out.append(f"<li>{render_inline(m_ol.group(2))}</li>")
            i += 1
            continue

        # Fenced code block ``` (binds preceding Box blockquote into a unified copyable .box-card)
        if s.startswith("```"):
            close_lists()
            lang = s[3:].strip().upper() or "CODE"
            code_lines: list[str] = []
            i += 1
            while i < n and not lines[i].strip().startswith("```"):
                code_lines.append(lines[i])
                i += 1
            if i < n:
                i += 1
            code_text = "\n".join(code_lines)
            code_escaped = html.escape(code_text)
            btn_label = "Copy R code" if lang == "R" else f"Copy {lang}"
            code_card_html = (
                f'<div class="code-card">'
                f'<div class="code-bar">'
                f'<span class="code-lang">{html.escape(lang)}</span>'
                f'<button type="button" class="btn-copy" data-copy-code>{html.escape(btn_label)}</button>'
                f"</div>"
                f"<pre><code>{code_escaped}</code></pre>"
                f"</div>"
            )
            if out and out[-1].startswith('<blockquote data-box-id="'):
                bq_elem = out.pop()
                m_bid = re.search(r'data-box-id="([^"]+)"', bq_elem)
                box_id = m_bid.group(1) if m_bid else "box-1"
                # Strip blockquote wrapper to reuse as crisp .box-head
                inner_head = re.sub(r'^<blockquote[^>]*><p>|</p></blockquote>$', "", bq_elem)
                out.append(
                    f'<div class="box-card" id="{box_id}">'
                    f'<div class="box-head">{inner_head}</div>'
                    f"{code_card_html}"
                    f"</div>"
                )
            else:
                out.append(code_card_html)
            continue

        # Blockquote >
        if s.startswith("> "):
            close_lists()
            bq_lines: list[str] = []
            while i < n and lines[i].strip().startswith(">"):
                bq_lines.append(lines[i].strip().lstrip(">").strip())
                i += 1
            joined_bq = " ".join(bq_lines)
            m_box = re.match(r"^\*\*Box\s+(\d+)\.", joined_bq)
            if m_box:
                box_id = f"box-{m_box.group(1)}"
                out.append(
                    f'<blockquote data-box-id="{box_id}"><p>'
                    f"{render_inline(joined_bq, link_citations=True, link_xrefs=False)}"
                    f"</p></blockquote>"
                )
            else:
                out.append(f"<blockquote><p>{render_inline(joined_bq)}</p></blockquote>")
            continue

        # Paragraph
        close_lists()
        para = [ln]
        i += 1
        while (
            i < n
            and lines[i].strip()
            and not lines[i].strip().startswith(("#", "- ", "|", "![", "---", "```", ">"))
            and not re.match(r"^\d+\.\s+", lines[i].strip())
        ):
            para.append(lines[i])
            i += 1
        joined = " ".join(p.strip() for p in para)
        m_tbl = re.match(r"^\*\*Table\s+(\d+)\.", joined)
        if m_tbl:
            tid = f"tbl-{m_tbl.group(1)}"
            out.append(
                f'<p class="tbl-cap" data-tbl-id="{tid}">'
                f"{render_inline(joined, link_citations=True, link_xrefs=False)}</p>"
            )
        else:
            out.append(f"<p>{render_inline(joined)}</p>")

    close_lists()
    close_abstract()
    return title, meta_pairs, "\n".join(out), toc


def render_article_header(title: str, meta_pairs: list[tuple[str, str]]) -> str:
    meta_map = {k.lower(): v for k, v in meta_pairs}
    author = meta_map.get("author", "Ben Kamholtz")
    credentials = meta_map.get(
        "credentials",
        "B Biomedical Science (Advanced Medical Research); Master of Teaching (Secondary)",
    )
    affiliation = meta_map.get(
        "affiliation",
        "Independent researcher & chief AI wrangler (Whetstone, Newcastle, NSW, Australia)",
    )
    date_str = meta_map.get("date", "December 2026")

    return f"""<header class="art-header">
  <div class="art-kicker"><span class="kicker-sq"></span>SYSTEMATIC META-ANALYSIS &middot; PART 2 FULL ARTICLE</div>
  <h1>{html.escape(title)}</h1>
  <div class="art-byline">
    <div class="art-author">{html.escape(author)}</div>
    <div class="art-creds">{html.escape(credentials)}</div>
    <div class="art-affil">{html.escape(affiliation)} &middot; <span class="art-date">{html.escape(date_str)}</span></div>
  </div>
  <div class="art-meta-strip">
    <div class="meta-item">
      <span class="meta-lbl">Interactive Compendium</span>
      <a href="compendium.html">whetstone.com.au/deseq2/compendium</a>
    </div>
    <div class="meta-item">
      <span class="meta-lbl">Code &amp; Replay Repo</span>
      <a href="{GITHUB_REPO_URL}" target="_blank" rel="noopener">GitHub Repository &nearr;</a>
    </div>
    <div class="meta-item">
      <span class="meta-lbl">Companion Report (Part 1)</span>
      <span><a href="./">Part 1 Report</a> &middot; <a href="{PART1_DOI_URL}" target="_blank" rel="noopener">10.5281/zenodo.24589134 &nearr;</a></span>
    </div>
    <div class="meta-item">
      <span class="meta-lbl">Preprint PDF &amp; Zenodo DOI</span>
      <span><a href="{PDF_FILENAME}">Download PDF &darr;</a> &middot; <a href="{PAPER2_DOI_URL}" target="_blank" rel="noopener">{PAPER2_DOI} &nearr;</a></span>
    </div>
  </div>
</header>"""


def render_toc_items(toc: list[dict[str, str]]) -> str:
    items: list[str] = []
    for entry in toc:
        lvl = entry["level"]
        hid = entry["id"]
        # Trim very long subtitle clauses in the sidebar only for clean scannability?
        # Keep faithful titles; CSS handles clean 2-line wrapping.
        txt = html.escape(entry["text"])
        items.append(f'<li class="toc-h{lvl}"><a href="#{hid}" data-toc-id="{hid}">{txt}</a></li>')
    return "\n".join(items)


CSS = """
@font-face { font-family: "Inter"; src: url("/fonts/InterVariable.woff2") format("woff2"); font-weight: 100 900; font-style: normal; font-display: swap; }
@font-face { font-family: "Inter"; src: url("/fonts/InterVariable-Italic.woff2") format("woff2"); font-weight: 100 900; font-style: italic; font-display: swap; }
@font-face { font-family: "IBM Plex Mono"; src: url("/fonts/IBMPlexMono-Regular.woff2") format("woff2"); font-weight: 400; font-style: normal; font-display: swap; }
@font-face { font-family: "IBM Plex Mono"; src: url("/fonts/IBMPlexMono-Medium.woff2") format("woff2"); font-weight: 500; font-style: normal; font-display: swap; }

:root {
  --bg: #FFFFFF;
  --tint: #F8F9FA;
  --ink: #0D0E10;
  --body-ink: #1B2028;
  --soft: #4B525E;
  --muted: #6E7684;
  --hair: #E2E4E8;
  --rule: #0D0E10;
  --accent: #1D4ED8;
  --accent-dark: #1E40AF;
  --accent-bg: #EFF6FF;
  --teal: #0F766E;
  --teal-bg: #F0FDFA;
  --sans: "Inter", -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
  --mono: "IBM Plex Mono", ui-monospace, SFMono-Regular, Menlo, monospace;
}

*, *::before, *::after { box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
  margin: 0;
  background: var(--bg);
  color: var(--body-ink);
  font-family: var(--sans);
  font-size: 16px;
  line-height: 1.68;
  -webkit-font-smoothing: antialiased;
  overflow-x: clip;
}

#progress-bar {
  position: fixed;
  top: 0;
  left: 0;
  height: 3px;
  width: 0;
  background: var(--accent);
  z-index: 250;
  transition: width 60ms linear;
}

/* Masthead */
.mast-shell {
  position: sticky;
  top: 0;
  z-index: 120;
  background: rgba(255, 255, 255, 0.96);
  backdrop-filter: blur(8px);
  border-bottom: 2px solid var(--rule);
}
.mast {
  max-width: 1120px;
  margin: 0 auto;
  padding: 12px 24px;
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 16px;
}
.brand {
  display: inline-flex;
  align-items: baseline;
  font-weight: 800;
  font-size: 1.08rem;
  letter-spacing: -0.025em;
  color: var(--ink);
  text-decoration: none;
  white-space: nowrap;
}
.brand-dot { color: var(--accent); }
.brand-sub {
  margin-left: 11px;
  padding-left: 11px;
  border-left: 1px solid var(--hair);
  font-family: var(--mono);
  font-size: 0.72rem;
  font-weight: 500;
  letter-spacing: 0.08em;
  text-transform: uppercase;
  color: var(--muted);
}
.nav-links {
  display: flex;
  align-items: center;
  gap: 16px;
  flex-wrap: wrap;
}
.nav-links a {
  font-size: 0.84rem;
  font-weight: 500;
  color: var(--soft);
  text-decoration: none;
  white-space: nowrap;
  padding: 4px 2px;
  border-bottom: 2px solid transparent;
  transition: color 120ms, border-color 120ms;
}
.nav-links a:hover { color: var(--accent); }
.nav-links a.active {
  color: var(--accent);
  font-weight: 600;
  border-bottom-color: var(--accent);
}

/* Two-column PMC layout */
.page-grid {
  max-width: 1120px;
  margin: 0 auto;
  padding: 36px 24px 72px;
  display: grid;
  grid-template-columns: 240px minmax(0, 780px);
  gap: 48px;
  align-items: start;
  justify-content: center;
}

/* Sticky Left Sidebar TOC */
.toc-aside {
  position: sticky;
  top: 76px;
  max-height: calc(100vh - 96px);
  display: flex;
  flex-direction: column;
  padding-right: 4px;
}
.toc-label {
  font-family: var(--mono);
  font-size: 0.7rem;
  font-weight: 500;
  letter-spacing: 0.09em;
  text-transform: uppercase;
  color: var(--muted);
  padding-bottom: 8px;
  margin-bottom: 8px;
  border-bottom: 1.5px solid var(--ink);
}
.toc-nav {
  overflow-y: auto;
  padding-right: 6px;
  scrollbar-width: thin;
  scrollbar-color: var(--hair) transparent;
}
.toc-list {
  list-style: none;
  margin: 0;
  padding: 0;
}
.toc-list li { margin: 0; }
.toc-list a {
  display: block;
  text-decoration: none;
  color: var(--soft);
  border-left: 2px solid transparent;
  transition: color 120ms, border-color 120ms, background 120ms;
}
.toc-list li.toc-h2 a {
  font-size: 0.8rem;
  font-weight: 500;
  line-height: 1.38;
  padding: 5px 6px 5px 10px;
}
.toc-list li.toc-h3 a {
  font-size: 0.74rem;
  font-weight: 400;
  line-height: 1.36;
  color: var(--muted);
  padding: 4px 6px 4px 20px;
}
.toc-list li.toc-h4 a {
  font-size: 0.69rem;
  font-weight: 400;
  line-height: 1.3;
  color: var(--muted);
  padding: 3px 6px 3px 28px;
}
.toc-list a:hover {
  color: var(--accent);
  border-left-color: #BFDBFE;
}
.toc-list a.is-active {
  color: var(--accent);
  font-weight: 600;
  border-left-color: var(--accent);
  background: var(--accent-bg);
  border-radius: 0 3px 3px 0;
}
.toc-actions {
  margin-top: 16px;
  padding-top: 14px;
  border-top: 1px solid var(--hair);
  display: flex;
  flex-direction: column;
  gap: 8px;
  flex-shrink: 0;
}
.btn-side-primary,
.btn-side-ghost {
  display: inline-flex;
  align-items: center;
  justify-content: center;
  gap: 6px;
  padding: 9px 12px;
  border-radius: 3px;
  font-size: 0.81rem;
  font-weight: 600;
  text-decoration: none;
  transition: background 120ms, border-color 120ms, color 120ms;
}
.btn-side-primary {
  background: var(--accent);
  color: #FFFFFF;
  border: 1.5px solid var(--accent);
}
.btn-side-primary:hover {
  background: var(--accent-dark);
  border-color: var(--accent-dark);
}
.btn-side-ghost {
  background: #FFFFFF;
  color: var(--ink);
  border: 1.5px solid var(--hair);
}
.btn-side-ghost:hover {
  border-color: var(--ink);
  color: var(--ink);
}
.toc-top-link {
  font-family: var(--mono);
  font-size: 0.72rem;
  color: var(--muted);
  text-decoration: none;
  text-align: center;
  margin-top: 2px;
}
.toc-top-link:hover { color: var(--accent); }

/* Mobile collapsible TOC (< 1024px) */
.mobile-toc {
  display: none;
  margin: 0 0 24px;
  border: 1px solid var(--hair);
  border-radius: 4px;
  background: var(--tint);
}
.mobile-toc summary {
  padding: 12px 16px;
  font-size: 0.88rem;
  font-weight: 600;
  color: var(--ink);
  cursor: pointer;
  list-style: none;
  display: flex;
  align-items: center;
  justify-content: space-between;
}
.mobile-toc summary::-webkit-details-marker { display: none; }
.mobile-toc summary::after {
  content: "+";
  font-family: var(--mono);
  font-size: 1rem;
  color: var(--accent);
}
.mobile-toc[open] summary {
  border-bottom: 1px solid var(--hair);
}
.mobile-toc[open] summary::after { content: "-"; }
.mobile-toc-body {
  padding: 10px 14px 14px;
  background: #FFFFFF;
  border-radius: 0 0 4px 4px;
}
.mobile-toc-actions {
  display: flex;
  gap: 8px;
  flex-wrap: wrap;
  margin-top: 12px;
  padding-top: 12px;
  border-top: 1px solid var(--hair);
}

/* Main Article Column */
.art-main {
  min-width: 0;
  max-width: 780px;
}

.art-header {
  padding-bottom: 22px;
  margin-bottom: 24px;
  border-bottom: 2px solid var(--rule);
}
.art-kicker {
  display: inline-flex;
  align-items: center;
  gap: 8px;
  font-family: var(--mono);
  font-size: 0.72rem;
  font-weight: 500;
  letter-spacing: 0.07em;
  text-transform: uppercase;
  color: var(--accent);
  margin-bottom: 12px;
}
.kicker-sq {
  width: 8px;
  height: 8px;
  background: var(--accent);
  display: inline-block;
}
.art-header h1 {
  font-size: clamp(1.65rem, 2.7vw, 2.25rem);
  font-weight: 800;
  letter-spacing: -0.028em;
  line-height: 1.18;
  color: var(--ink);
  margin: 0 0 18px;
}
.art-byline {
  margin-bottom: 16px;
}
.art-author {
  font-size: 1.02rem;
  font-weight: 700;
  color: var(--ink);
  line-height: 1.35;
}
.art-creds {
  font-size: 0.87rem;
  color: var(--soft);
  margin-top: 2px;
}
.art-affil {
  font-size: 0.85rem;
  color: var(--muted);
  margin-top: 2px;
}
.art-date {
  color: var(--soft);
  font-weight: 500;
}
.art-meta-strip {
  display: grid;
  grid-template-columns: repeat(4, minmax(0, 1fr));
  gap: 10px;
  padding: 12px 14px;
  background: var(--tint);
  border: 1px solid var(--hair);
  border-radius: 4px;
}
.meta-item {
  display: flex;
  flex-direction: column;
  gap: 2px;
  min-width: 0;
}
.meta-lbl {
  font-family: var(--mono);
  font-size: 0.67rem;
  font-weight: 500;
  letter-spacing: 0.05em;
  text-transform: uppercase;
  color: var(--muted);
}
.meta-item a {
  font-size: 0.83rem;
  font-weight: 600;
  color: var(--accent);
  text-decoration: none;
  overflow-wrap: anywhere;
}
.meta-item a:hover { text-decoration: underline; }

/* Abstract Box */
.abstract-box {
  background: var(--tint);
  border: 1px solid var(--hair);
  border-left: 3.5px solid var(--accent);
  border-radius: 0 4px 4px 0;
  padding: 20px 24px 22px;
  margin: 0 0 28px;
}
.art-main .abstract-box h2 {
  margin: 0 0 12px;
  padding: 0;
  border: 0;
  font-size: 0.92rem;
  font-family: var(--mono);
  font-weight: 600;
  letter-spacing: 0.07em;
  text-transform: uppercase;
  color: var(--accent);
}
.abstract-box p:last-child { margin-bottom: 0; }

/* Headings & Prose */
.art-main h2,
.art-main h3,
.art-main h4,
.art-fig,
.tbl-block,
.box-card,
ol.refs-list li {
  scroll-margin-top: 76px;
}
.art-main h2 {
  font-size: 1.42rem;
  font-weight: 760;
  letter-spacing: -0.022em;
  line-height: 1.26;
  color: var(--ink);
  margin: 40px 0 14px;
  padding-top: 26px;
  border-top: 1px solid var(--hair);
}
.art-main h3 {
  font-size: 1.12rem;
  font-weight: 700;
  letter-spacing: -0.014em;
  line-height: 1.32;
  color: var(--ink);
  margin: 26px 0 10px;
}
.art-main h4 {
  font-size: 1.02rem;
  font-weight: 700;
  letter-spacing: -0.01em;
  line-height: 1.35;
  color: var(--ink);
  margin: 30px 0 10px;
  padding-top: 18px;
  border-top: 1px solid #EAECF0;
}
.art-main h4.case-heading:target {
  background: var(--accent-bg);
  border-left: 3.5px solid var(--accent);
  padding: 10px 12px;
  border-radius: 0 4px 4px 0;
}
.art-main p {
  margin: 0 0 15px;
}
.art-main a {
  color: var(--accent);
  text-decoration: none;
}
.art-main a:hover { text-decoration: underline; }
.art-main ul,
.art-main ol {
  margin: 6px 0 16px;
  padding-left: 24px;
}
.art-main li {
  margin-bottom: 9px;
}
.art-main ol.sub-ol {
  margin: 8px 0 4px;
  padding-left: 22px;
}
.art-main ol.sub-ol li { margin-bottom: 6px; }
.art-main hr {
  border: 0;
  border-top: 1px solid var(--hair);
  margin: 28px 0;
}
.art-main code {
  font-family: var(--mono);
  font-size: 0.84em;
  background: var(--tint);
  border: 1px solid #EAECF0;
  padding: 1px 4.5px;
  border-radius: 3px;
  color: var(--ink);
  overflow-wrap: break-word;
}
.art-main blockquote {
  margin: 18px 0;
  padding: 13px 16px;
  background: var(--accent-bg);
  border-left: 3.5px solid var(--accent);
  border-radius: 0 4px 4px 0;
}
.art-main blockquote p { margin: 0; }

/* Subtle PMCID Dossier Links, Citations, and Cross-References */
a.pmc-code-link { text-decoration: none; }
a.pmc-code-link code {
  color: var(--accent);
  background: var(--accent-bg);
  border-color: #BFDBFE;
  transition: background 120ms, border-color 120ms, color 120ms;
}
a.pmc-code-link:hover code {
  background: #DBEAFE;
  border-color: var(--accent);
  color: var(--accent-dark);
}
a.pmc-link:not(.pmc-code-link) {
  font-family: var(--mono);
  font-size: 0.9em;
  color: var(--accent);
  border-bottom: 1px dotted rgba(29, 78, 216, 0.45);
  text-decoration: none;
}
a.pmc-link:not(.pmc-code-link):hover {
  border-bottom: 1px solid var(--accent);
  text-decoration: none;
}
.cite-grp {
  font-size: 0.92em;
  color: var(--muted);
  white-space: nowrap;
}
a.cite-link {
  color: var(--accent);
  font-weight: 500;
  font-variant-numeric: tabular-nums;
  text-decoration: none;
  padding: 0 1px;
}
a.cite-link:hover { text-decoration: underline; }
a.xref {
  color: var(--ink);
  border-bottom: 1px dotted rgba(29, 78, 216, 0.55);
  text-decoration: none;
}
a.xref:hover {
  color: var(--accent);
  border-bottom-color: var(--accent);
  text-decoration: none;
}

/* Inline Figures */
.art-fig {
  margin: 26px 0;
  padding: 14px;
  background: #FFFFFF;
  border: 1px solid var(--hair);
  border-radius: 4px;
}
.art-fig.case-fig {
  margin: 18px 0 28px;
  padding: 12px;
  background: #FAFBFD;
  border: 1px solid #DCE2EC;
}
.fig-img-btn {
  display: block;
  width: 100%;
  padding: 0;
  margin: 0;
  border: 0;
  background: transparent;
  cursor: zoom-in;
  position: relative;
  text-align: left;
}
.fig-img-btn img {
  display: block;
  width: 100%;
  height: auto;
  border-radius: 2px;
}
.fig-zoom-hint {
  position: absolute;
  right: 8px;
  bottom: 8px;
  font-family: var(--mono);
  font-size: 0.69rem;
  font-weight: 500;
  color: var(--ink);
  background: rgba(255, 255, 255, 0.92);
  border: 1px solid var(--hair);
  padding: 3px 8px;
  border-radius: 3px;
  opacity: 0.85;
  transition: opacity 120ms, border-color 120ms, color 120ms;
}
.fig-img-btn:hover .fig-zoom-hint,
.fig-img-btn:focus-visible .fig-zoom-hint {
  opacity: 1;
  border-color: var(--accent);
  color: var(--accent);
}
.art-fig figcaption {
  margin-top: 12px;
  padding-top: 10px;
  border-top: 1px solid #EEF0F3;
  font-size: 0.88rem;
  line-height: 1.56;
  font-style: italic;
  color: var(--soft);
}
.art-fig figcaption strong {
  color: var(--ink);
  font-style: normal;
}
.art-fig figcaption code {
  font-style: normal;
}

/* Responsive Tables */
.tbl-block {
  margin: 26px 0;
}
p.tbl-cap {
  font-size: 0.88rem;
  line-height: 1.52;
  color: var(--ink);
  margin: 0 0 9px;
}
.tbl-wrap {
  border: 1px solid var(--hair);
  border-radius: 3px;
  overflow-x: auto;
  -webkit-overflow-scrolling: touch;
  background: #FFFFFF;
}
.tbl-wrap table {
  width: 100%;
  border-collapse: collapse;
  font-size: 0.8rem;
  line-height: 1.44;
}
.tbl-wrap th {
  background: var(--tint);
  border-top: 1.5px solid var(--ink);
  border-bottom: 1.5px solid var(--ink);
  padding: 8px 8px;
  text-align: left;
  vertical-align: bottom;
  font-family: var(--mono);
  font-size: 0.68rem;
  font-weight: 600;
  text-transform: uppercase;
  letter-spacing: 0.03em;
  color: var(--soft);
  white-space: normal;
}
.tbl-wrap th.num { text-align: right; }
.tbl-wrap td {
  padding: 7px 8px;
  border-bottom: 1px solid #EEF0F3;
  vertical-align: top;
  color: var(--body-ink);
  overflow-wrap: break-word;
}
.tbl-wrap tbody tr:last-child td { border-bottom: 0; }
.tbl-wrap tbody tr:hover td { background: #FAFBFD; }
.tbl-wrap td.num {
  text-align: right;
  font-variant-numeric: tabular-nums;
  white-space: nowrap;
}
.tbl-wrap td:first-child code { white-space: nowrap; }
.tbl-wrap td code {
  font-size: 0.78em;
  padding: 1px 3.5px;
}
.tbl-wrap table.tbl-dense {
  font-size: 0.75rem;
}
.tbl-wrap table.tbl-dense th {
  font-size: 0.65rem;
  padding: 7px 6px;
}
.tbl-wrap table.tbl-dense td {
  padding: 6px 6px;
}
.tbl-wrap table.tbl-dense td.num {
  white-space: normal;
}
p.tbl-note {
  margin: 8px 0 0;
  font-size: 0.8rem;
  line-height: 1.52;
  color: var(--soft);
}

/* Box 1 Copyable Code Block */
.box-card {
  margin: 24px 0;
  border-radius: 4px;
  overflow: hidden;
  border: 1px solid var(--hair);
}
.box-head {
  background: var(--tint);
  border-left: 3.5px solid var(--accent);
  padding: 11px 16px;
  font-size: 0.9rem;
  line-height: 1.48;
  color: var(--ink);
}
.code-card {
  background: #0D0E10;
  color: #F1F5F9;
  border-radius: 4px;
  overflow: hidden;
  margin: 18px 0;
}
.box-card .code-card {
  margin: 0;
  border-radius: 0;
}
.code-bar {
  display: flex;
  align-items: center;
  justify-content: space-between;
  padding: 8px 14px;
  background: #161920;
  border-bottom: 1px solid #262B36;
}
.code-lang {
  font-family: var(--mono);
  font-size: 0.72rem;
  font-weight: 500;
  letter-spacing: 0.08em;
  text-transform: uppercase;
  color: #94A3B8;
}
.btn-copy {
  padding: 5px 11px;
  font-family: var(--mono);
  font-size: 0.73rem;
  font-weight: 500;
  background: #1E293B;
  color: #E2E8F0;
  border: 1px solid #334155;
  border-radius: 3px;
  cursor: pointer;
  transition: background 120ms, border-color 120ms, color 120ms;
}
.btn-copy:hover {
  background: var(--accent);
  border-color: var(--accent);
  color: #FFFFFF;
}
.btn-copy.copied {
  background: var(--teal);
  border-color: var(--teal);
  color: #FFFFFF;
}
.code-card pre {
  margin: 0;
  padding: 16px 18px;
  overflow-x: auto;
  font-family: var(--mono);
  font-size: 0.79rem;
  line-height: 1.56;
  color: #F1F5F9;
}
.code-card pre code {
  background: transparent;
  border: 0;
  padding: 0;
  color: inherit;
  font-size: inherit;
}

/* References List */
ol.refs-list {
  padding-left: 32px;
  margin: 12px 0 24px;
  font-size: 0.84rem;
  line-height: 1.56;
  color: var(--soft);
}
ol.refs-list li {
  padding: 5px 8px;
  margin-bottom: 4px;
  border-left: 2.5px solid transparent;
  border-radius: 0 3px 3px 0;
  transition: background 240ms ease, border-color 240ms ease;
  overflow-wrap: break-word;
}
ol.refs-list li::marker {
  font-family: var(--mono);
  font-size: 0.78rem;
  color: var(--muted);
}
ol.refs-list li:target,
ol.refs-list li.ref-highlight {
  background: var(--accent-bg);
  border-left-color: var(--accent);
  color: var(--ink);
}
.ref-badge {
  display: inline-block;
  margin-left: 4px;
  padding: 1px 6px;
  font-family: var(--mono);
  font-size: 0.71rem;
  color: var(--teal);
  background: var(--teal-bg);
  border: 1px solid #99F6E4;
  border-radius: 2px;
  vertical-align: baseline;
}
.ref-back-btn {
  display: inline-block;
  margin-left: 8px;
  padding: 1px 7px;
  font-family: var(--mono);
  font-size: 0.71rem;
  font-weight: 500;
  color: var(--accent);
  background: #FFFFFF;
  border: 1px solid #BFDBFE;
  border-radius: 3px;
  cursor: pointer;
}
.ref-back-btn:hover {
  background: var(--accent);
  color: #FFFFFF;
  border-color: var(--accent);
}

/* Footer */
footer.art-footer {
  margin-top: 48px;
  padding-top: 18px;
  border-top: 2px solid var(--rule);
  font-size: 0.8rem;
  color: var(--muted);
  display: flex;
  justify-content: space-between;
  flex-wrap: wrap;
  gap: 10px;
}
footer.art-footer a {
  color: var(--soft);
  text-decoration: none;
}
footer.art-footer a:hover { color: var(--accent); }

/* Lightbox Modal */
.lightbox[hidden] { display: none; }
.lightbox {
  position: fixed;
  inset: 0;
  z-index: 300;
  background: rgba(13, 14, 16, 0.88);
  display: flex;
  align-items: center;
  justify-content: center;
  padding: 20px;
}
.lightbox-panel {
  position: relative;
  max-width: min(94vw, 1280px);
  max-height: 92vh;
  background: #FFFFFF;
  border-radius: 4px;
  padding: 16px 18px 18px;
  overflow: auto;
  box-shadow: 0 24px 64px rgba(0, 0, 0, 0.45);
}
.lightbox-bar {
  display: flex;
  align-items: center;
  justify-content: space-between;
  gap: 12px;
  margin-bottom: 10px;
  padding-bottom: 8px;
  border-bottom: 1px solid var(--hair);
}
.lightbox-title {
  font-family: var(--mono);
  font-size: 0.76rem;
  font-weight: 500;
  text-transform: uppercase;
  letter-spacing: 0.06em;
  color: var(--muted);
}
.lightbox-close {
  padding: 5px 11px;
  font-family: var(--mono);
  font-size: 0.76rem;
  font-weight: 600;
  color: var(--ink);
  background: var(--tint);
  border: 1px solid var(--hair);
  border-radius: 3px;
  cursor: pointer;
}
.lightbox-close:hover {
  border-color: var(--ink);
  background: #FFFFFF;
}
.lightbox-img {
  display: block;
  max-width: 100%;
  max-height: 74vh;
  width: auto;
  height: auto;
  margin: 0 auto;
}
.lightbox-cap {
  margin-top: 12px;
  padding-top: 10px;
  border-top: 1px solid #EEF0F3;
  font-size: 0.86rem;
  line-height: 1.54;
  font-style: italic;
  color: var(--soft);
}
.lightbox-cap strong {
  color: var(--ink);
  font-style: normal;
}

/* Responsive Breakpoints */
@media (max-width: 1023px) {
  .page-grid {
    display: block;
    max-width: 780px;
    padding: 24px 18px 60px;
  }
  .toc-aside { display: none; }
  .mobile-toc { display: block; }
}
@media (max-width: 780px) {
  .mast { padding: 11px 16px; }
  .brand-sub { display: none; }
  .nav-links { gap: 11px; }
  .art-meta-strip { grid-template-columns: 1fr; }
  .abstract-box { padding: 16px 18px; }
}
@media (max-width: 520px) {
  .nav-links a { font-size: 0.79rem; }
  .art-fig { padding: 10px; }
  ol.refs-list { padding-left: 26px; }
}
@media print {
  #progress-bar, .mast-shell, .toc-aside, .mobile-toc, .fig-zoom-hint, .btn-copy, .lightbox { display: none !important; }
  .page-grid { display: block; max-width: none; padding: 0; }
  .art-main { max-width: none; }
}
"""

JS = """
(function () {
  'use strict';

  // 1. Reading progress bar
  var progressBar = document.getElementById('progress-bar');
  function updateProgress() {
    if (!progressBar) return;
    var scrollTop = window.scrollY || document.documentElement.scrollTop || 0;
    var docH = document.documentElement.scrollHeight - window.innerHeight;
    var pct = docH > 0 ? Math.min(100, Math.max(0, (scrollTop / docH) * 100)) : 0;
    progressBar.style.width = pct.toFixed(2) + '%';
  }
  window.addEventListener('scroll', updateProgress, { passive: true });
  window.addEventListener('resize', updateProgress, { passive: true });
  updateProgress();

  // 2. Active-section TOC highlight
  var tocLinks = Array.prototype.slice.call(document.querySelectorAll('.toc-aside a[data-toc-id]'));
  var headings = tocLinks
    .map(function (a) { return document.getElementById(a.getAttribute('data-toc-id')); })
    .filter(function (el) { return !!el; });

  var activeId = '';
  function setActiveToc(id) {
    if (!id || id === activeId) return;
    activeId = id;
    tocLinks.forEach(function (a) {
      var match = a.getAttribute('data-toc-id') === id;
      a.classList.toggle('is-active', match);
      if (match && a.scrollIntoView) {
        var nav = a.closest('.toc-nav');
        if (nav) {
          var aTop = a.offsetTop;
          var aBot = aTop + a.offsetHeight;
          if (aTop < nav.scrollTop || aBot > nav.scrollTop + nav.clientHeight) {
            nav.scrollTop = Math.max(0, aTop - nav.clientHeight / 3);
          }
        }
      }
    });
  }

  function updateActiveHeading() {
    if (!headings.length) return;
    var offset = 110;
    var current = headings[0].id;
    for (var i = 0; i < headings.length; i++) {
      var rect = headings[i].getBoundingClientRect();
      if (rect.top <= offset) {
        current = headings[i].id;
      } else {
        break;
      }
    }
    setActiveToc(current);
  }
  window.addEventListener('scroll', updateActiveHeading, { passive: true });
  window.addEventListener('resize', updateActiveHeading, { passive: true });
  updateActiveHeading();

  // Close mobile TOC after choosing a section
  var mobileToc = document.querySelector('.mobile-toc');
  if (mobileToc) {
    mobileToc.querySelectorAll('a[data-toc-id]').forEach(function (a) {
      a.addEventListener('click', function () {
        mobileToc.removeAttribute('open');
      });
    });
  }

  // 3. Clickable in-text citation jump + highlight + return-to-text button
  var lastHighlightedRef = null;
  var lastCiteOrigin = null;

  function clearRefHighlight() {
    if (!lastHighlightedRef) return;
    lastHighlightedRef.classList.remove('ref-highlight');
    var oldBtn = lastHighlightedRef.querySelector('.ref-back-btn');
    if (oldBtn) oldBtn.remove();
    lastHighlightedRef = null;
  }

  function focusReference(refId, originEl) {
    var target = document.getElementById(refId);
    if (!target) return;
    clearRefHighlight();
    target.classList.add('ref-highlight');
    lastHighlightedRef = target;
    lastCiteOrigin = originEl || null;

    if (originEl) {
      var backBtn = document.createElement('button');
      backBtn.type = 'button';
      backBtn.className = 'ref-back-btn';
      backBtn.textContent = '\u2191 Back to text';
      backBtn.addEventListener('click', function () {
        if (lastCiteOrigin) {
          lastCiteOrigin.scrollIntoView({ behavior: 'smooth', block: 'center' });
          if (lastCiteOrigin.focus) {
            lastCiteOrigin.focus({ preventScroll: true });
          }
        }
      });
      target.appendChild(backBtn);
    }

    target.scrollIntoView({ behavior: 'smooth', block: 'center' });
  }

  document.querySelectorAll('a.cite-link').forEach(function (a) {
    a.addEventListener('click', function (e) {
      var href = a.getAttribute('href') || '';
      if (href.indexOf('#ref-') === 0) {
        e.preventDefault();
        var refId = href.slice(1);
        if (history && history.replaceState) {
          history.replaceState(null, '', href);
        }
        focusReference(refId, a);
      }
    });
  });

  if (window.location.hash && window.location.hash.indexOf('#ref-') === 0) {
    focusReference(window.location.hash.slice(1), null);
  }

  // 4. Copyable R code block(s)
  document.querySelectorAll('[data-copy-code]').forEach(function (btn) {
    var defaultLabel = btn.textContent;
    btn.addEventListener('click', function () {
      var card = btn.closest('.code-card');
      var codeEl = card ? card.querySelector('pre code') : null;
      if (!codeEl) return;
      var text = codeEl.textContent || '';

      function markCopied() {
        btn.textContent = 'Copied!';
        btn.classList.add('copied');
        window.setTimeout(function () {
          btn.textContent = defaultLabel;
          btn.classList.remove('copied');
        }, 1800);
      }

      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text).then(markCopied).catch(function () {
          fallbackCopy(text, markCopied);
        });
      } else {
        fallbackCopy(text, markCopied);
      }
    });
  });

  function fallbackCopy(text, onDone) {
    var ta = document.createElement('textarea');
    ta.value = text;
    ta.setAttribute('readonly', '');
    ta.style.position = 'fixed';
    ta.style.opacity = '0';
    document.body.appendChild(ta);
    ta.select();
    try {
      document.execCommand('copy');
      onDone();
    } catch (_err) {
      // Ignore copy failure in restricted contexts
    }
    document.body.removeChild(ta);
  }

  // 5. Figure Lightbox Modal (click figure to zoom; ESC or backdrop click closes)
  var lightbox = document.getElementById('fig-lightbox');
  var lbImg = document.getElementById('lb-img');
  var lbCap = document.getElementById('lb-caption');
  var lbTitle = document.getElementById('lb-title');
  var lbClose = document.getElementById('lb-close');
  var lbLastTrigger = null;

  function openLightbox(triggerBtn) {
    if (!lightbox || !lbImg || !lbCap) return;
    var src = triggerBtn.getAttribute('data-lightbox-src') || '';
    var alt = triggerBtn.getAttribute('data-lightbox-alt') || '';
    var fig = triggerBtn.closest('figure');
    var capEl = fig ? fig.querySelector('figcaption') : null;

    lbImg.src = src;
    lbImg.alt = alt;
    lbCap.innerHTML = capEl ? capEl.innerHTML : alt;
    if (lbTitle) {
      lbTitle.textContent = triggerBtn.getAttribute('aria-label') || 'Figure preview';
    }
    lbLastTrigger = triggerBtn;
    lightbox.removeAttribute('hidden');
    document.body.style.overflow = 'hidden';
    if (lbClose) lbClose.focus();
  }

  function closeLightbox() {
    if (!lightbox || lightbox.hasAttribute('hidden')) return;
    lightbox.setAttribute('hidden', '');
    document.body.style.overflow = '';
    if (lbLastTrigger && lbLastTrigger.focus) {
      lbLastTrigger.focus();
    }
    lbLastTrigger = null;
  }

  document.querySelectorAll('.fig-img-btn').forEach(function (btn) {
    btn.addEventListener('click', function () {
      openLightbox(btn);
    });
  });

  if (lbClose) {
    lbClose.addEventListener('click', closeLightbox);
  }
  if (lightbox) {
    lightbox.addEventListener('click', function (e) {
      if (e.target === lightbox) {
        closeLightbox();
      }
    });
  }
  document.addEventListener('keydown', function (e) {
    if (e.key === 'Escape') {
      closeLightbox();
    }
  });
})();
"""


def build_html_document(
    md_path: Path,
    out_dir: Path,
) -> tuple[str, dict[str, int]]:
    md_text = md_path.read_text(encoding="utf-8")
    live_dossiers = collect_live_dossiers(out_dir / "papers")
    title, meta_pairs, article_body, toc = md_to_article(md_text, live_dossiers)

    header_html = render_article_header(title, meta_pairs)
    toc_items_html = render_toc_items(toc)
    page_title = f"{title} | Whetstone"
    meta_desc = (
        "Full HTML companion to Part 2 of the all-time DESeq2 lfcShrink() systematic "
        "meta-analysis: 2,248 PubMed Central papers screened, 190 live-replayed biological "
        "studies, 7,729 hidden DEGs, and 21,685 perturbed pathway calls."
    )

    doc = f"""<!DOCTYPE html>
<html lang="en-AU">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(page_title)}</title>
<meta name="description" content="{html.escape(meta_desc)}">
<link rel="canonical" href="{SITE_META_URL}">
<meta property="og:url" content="{SITE_META_URL}">
<meta property="og:type" content="article">
<meta property="og:title" content="{html.escape(page_title)}">
<link rel="icon" href="/favicon.svg" type="image/svg+xml">
<style>{CSS}</style>
</head>
<body id="top">
<div id="progress-bar"></div>
<div class="mast-shell">
  <header class="mast">
    <a class="brand" href="/">Whetstone<span class="brand-dot">.</span><span class="brand-sub">DESeq2 Meta-Analysis</span></a>
    <nav class="nav-links" aria-label="Primary navigation">
      <a href="compendium.html">Compendium</a>
      <a href="meta-analysis.html" class="active" aria-current="page">Meta-Analysis</a>
      <a href="{PDF_FILENAME}">Download PDF</a>
      <a href="{PAPER2_DOI_URL}" target="_blank" rel="noopener">Zenodo DOI &nearr;</a>
      <a href="{GITHUB_REPO_URL}" target="_blank" rel="noopener">GitHub &nearr;</a>
      <a href="./">Part 1</a>
    </nav>
  </header>
</div>

<div class="page-grid">
  <aside class="toc-aside" aria-label="Article table of contents">
    <div class="toc-label">In This Article</div>
    <nav class="toc-nav">
      <ul class="toc-list">
{toc_items_html}
      </ul>
    </nav>
    <div class="toc-actions">
      <a class="btn-side-primary" href="{PDF_FILENAME}">Download PDF &darr;</a>
      <a class="btn-side-ghost" href="compendium.html#lookup">Browse 190 Studies</a>
      <a class="toc-top-link" href="#top">&uarr; Back to top</a>
    </div>
  </aside>

  <main class="art-main">
{header_html}

    <details class="mobile-toc">
      <summary>Table of Contents ({len(toc)} sections)</summary>
      <div class="mobile-toc-body">
        <ul class="toc-list">
{toc_items_html}
        </ul>
        <div class="mobile-toc-actions">
          <a class="btn-side-primary" href="{PDF_FILENAME}">Download PDF &darr;</a>
          <a class="btn-side-ghost" href="compendium.html#lookup">Browse 190 Studies</a>
        </div>
      </div>
    </details>

    <article class="art-body">
{article_body}
    </article>

    <footer class="art-footer">
      <span>Ben Kamholtz &middot; Independent researcher &amp; chief AI wrangler (Whetstone, Newcastle, NSW, Australia) &middot; B Biomedical Science (Advanced Medical Research); Master of Teaching (Secondary)</span>
      <span><a href="compendium.html">Interactive Compendium</a> &middot; <a href="{PDF_FILENAME}">Paper 2 PDF</a> &middot; <a href="{PAPER2_DOI_URL}" target="_blank" rel="noopener">Zenodo DOI &nearr;</a> &middot; <a href="{GITHUB_REPO_URL}" target="_blank" rel="noopener">GitHub &nearr;</a> &middot; <a href="./">Part 1</a> &middot; <a href="{PART1_DOI_URL}" target="_blank" rel="noopener">Part 1 DOI &nearr;</a></span>
    </footer>
  </main>
</div>

<div id="fig-lightbox" class="lightbox" role="dialog" aria-modal="true" aria-labelledby="lb-title" hidden>
  <div class="lightbox-panel">
    <div class="lightbox-bar">
      <span class="lightbox-title" id="lb-title">Figure preview</span>
      <button type="button" class="lightbox-close" id="lb-close" aria-label="Close figure preview">&times; Close (ESC)</button>
    </div>
    <img id="lb-img" class="lightbox-img" src="" alt="">
    <div id="lb-caption" class="lightbox-cap"></div>
  </div>
</div>

<script>{JS}</script>
</body>
</html>
"""

    stats = {
        "toc_items": len(toc),
        "live_dossiers_available": len(live_dossiers),
        "dossier_links": len(re.findall(r'href="papers/(?:PMC|PMID)\d+\.html"', doc)),
        "citation_links": len(re.findall(r'class="cite-link"', doc)),
        "figures": len(re.findall(r'<figure class="art-fig(?:\s+[^"]+)?"', doc)),
        "case_anchors": len(re.findall(r'id="case-PMC\d+"', doc)),
        "tables": len(re.findall(r'<div class="tbl-block"', doc)),
        "references": len(re.findall(r'<li id="ref-\d+"', doc)),
    }
    return doc, stats


def main() -> int:
    parser = argparse.ArgumentParser(description="Build PMC-style HTML companion for Paper 2.")
    parser.add_argument("--md", type=Path, default=DEFAULT_MD, help="Path to MANUSCRIPT_META_ANALYSIS.md")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output /deseq2 directory")
    args = parser.parse_args()

    out_dir = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    copied_figs = copy_publication_figures(args.md.resolve().parent / "figures", out_dir / "figures")
    doc, stats = build_html_document(args.md.resolve(), out_dir)
    out_html = out_dir / "meta-analysis.html"
    out_html.write_text(doc, encoding="utf-8")

    print(f"Copied {len(copied_figs)} publication figures into {out_dir / 'figures'}:")
    for p in copied_figs:
        print(f"  - {p.name} ({p.stat().st_size:,} bytes)")
    print(f"Built {out_html} ({out_html.stat().st_size:,} bytes)")
    print(
        "Stats: "
        + ", ".join(f"{k}={v}" for k, v in stats.items())
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
