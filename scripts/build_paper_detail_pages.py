#!/usr/bin/env python3
"""
build_paper_detail_pages.py
===========================
Deterministic generator for:
  1. Per-paper machine-readable detail payloads: data/paper_details/<PMCID>.json
  2. Rich, self-contained interactive per-paper HTML results pages:
       wiki/papers/<PMCID>.html  (and optional mirror dir, e.g. whetstone-site/public/deseq2/papers/)
  3. Updated per-paper Markdown dossiers: wiki/papers/<PMCID>.md

Each paper's detailed results page includes:
  - Interactive Buggy-vs-Fixed LFC scatter plot (pure inline Canvas, zero CDN deps)
  - Searchable, filterable, sortable, CSV-exportable "What Genes Changed" table
    (sign flips, >=2-fold / >=4-fold same-sign shifts, DEG-cutoff changes, limma-voom, Wilcoxon AUC)
  - Interactive 6-database "What That Did to Enrichment Analysis" explorer
    (GO:BP, Reactome, WikiPathways, KEGG Legacy, KEGG Medicus, Hallmark;
     both fgseaMultilevel ranked GSEA and Exact Fisher ORA)
    with clickable contributing-gene pills that cross-filter the gene table.
  - Independent comparator concordance & exact one-command reviewer reproduction box.

Works 100% offline via file:// (data embedded cleanly inside each HTML) AND live on static hosts.
Zero external requests; zero internal/quarantined paths or labels.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import html
import json
import math
import statistics
from datetime import datetime, timezone
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from typing import Any

REL = Path(__file__).resolve().parent.parent
DATA_DIR = REL / "data"
WIKI_PAPERS = REL / "wiki" / "papers"
DETAIL_JSON_DIR = DATA_DIR / "paper_details"

EXCLUDED_METHODS = {"PMC12089695"}
BUNDLE_ID_ALIASES = {"PMID33833465": "PMID33859429"}
REV_ALIASES = {v: k for k, v in BUNDLE_ID_ALIASES.items()}

STATUS_META = {
    "REPLAYED_SIG_FLIP": ("Shifts + Sign Flips", "b-flip"),
    "REPLAYED_SHIFT_ONLY": ("Same-Sign Shifts Only", "b-shift"),
    "REPLAYED_ZERO_REPLACED": ("Clean Null (0 Replaced)", "b-ok"),
    "REPLAYED_NEARMISS": ("Unaffected Workflow Control (Published Paper Safe)", "b-ok"),
    "METHODS_DIAGNOSTIC_BENCHMARK": ("Methods / QC Benchmark (Excluded from Totals)", "b-note"),
    "IMMUNE_CONFIRMED": ("Patched In-the-Wild (Immune)", "b-ok"),
}

NON_HUMAN_MOUSE_VERTEBRATES = {
    "PMC12829788": "bovine (Bos taurus)",
    "PMC12879437": "ovine/caprine (Ovis aries / Capra hircus)",
    "PMC13327539": "avian (Taeniopygia guttata, zebra finch)",
    "PMC13674598": "non-human primate (Callithrix jacchus, marmoset)",
    "PMC12852738": "rat (Rattus norvegicus)",
}

CONTRAST_SAMPLE_NOTES = {
    "PMC9980163": "11 EAE vs. 10 healthy 100-cell astrocyte pools (21-sample fitted model)",
    "PMC12541897": "8 KO_LPS vs. 8 KO_NS samples (29-sample 4-group fitted model)",
    "PMC13356667": "7 KO_24h vs. 6 KO_0h liver samples (34-sample 6-group fitted model)",
    "PMC9374303": "8 relapse vs. 15 first-surgery patients (23 inflamed genus-level 16S samples)",
    "PMC9719521": "44 ER-positive vs. 15 ER-negative breast tumour ATAC-seq samples (59-sample fitted model)",
    "PMC9305039": "34 MG-positive vs. 83 MG-negative thymoma samples (117-sample fitted model)",
}

DOSSIER_CENSUS_NOTES: dict[str, tuple[str, str]] = {
    "PMC10676314": (
        "Standardized census note:",
        'this dossier archives NCBI&rsquo;s automated 12-sample raw integer count subset '
        '(5 vs. 7, <code>PDGFB</code> <code>-5.19 &rarr; -3.12</code>). '
        'Lossless integer recovery of the authors&rsquo; full 15-sample GEO normalized matrix '
        '(7 vs. 8, max error <code>8.85e-9</code>; '
        '<a href="{paper_href}#case-PMC10676314" style="color:#1D4ED8;font-weight:600">Paper 2 Section 5.2.11</a>) '
        'reproduces all <strong>60/60</strong> published DEGs identically and shifts '
        '<code>PDGFB</code> <code>-5.51 &rarr; -3.48</code> (rank <code>#5 &rarr; #12</code>).',
    ),
}

DB_ORDER = [
    ("gobp", "GO:BP"),
    ("r", "Reactome"),
    ("wp", "WikiPathways"),
    ("kleg", "KEGG Legacy"),
    ("kmed", "KEGG Medicus"),
    ("h", "Hallmark"),
]

FEATURE_NOUN_META = {
    "genes": {
        "plural": "genes",
        "plural_title": "Genes",
        "singular": "Gene",
        "cutoff_plural": "DEGs",
        "cutoff_singular": "DEG",
        "badge_prefix": "DEG",
        "search_placeholder": "Filter by gene symbol or Ensembl ID...",
        "csv_col": "gene_id",
        "csv_suffix": "changed_genes.csv",
    },
    "microbial taxa": {
        "plural": "microbial taxa",
        "plural_title": "Microbial Taxa",
        "singular": "Taxon",
        "cutoff_plural": "significant taxa",
        "cutoff_singular": "taxon",
        "badge_prefix": "Taxon",
        "search_placeholder": "Filter by taxon, ASV, or OTU ID...",
        "csv_col": "taxon_id",
        "csv_suffix": "changed_taxa.csv",
    },
    "miRNAs / small RNAs": {
        "plural": "miRNAs / small RNAs",
        "plural_title": "miRNAs / Small RNAs",
        "singular": "miRNA / Small RNA",
        "cutoff_plural": "significant miRNAs",
        "cutoff_singular": "miRNA",
        "badge_prefix": "miRNA",
        "search_placeholder": "Filter by miRNA or small RNA ID...",
        "csv_col": "feature_id",
        "csv_suffix": "changed_mirnas.csv",
    },
    "genomic peaks": {
        "plural": "genomic peaks",
        "plural_title": "Genomic Peaks",
        "singular": "Genomic Peak",
        "cutoff_plural": "significant peaks",
        "cutoff_singular": "peak",
        "badge_prefix": "Peak",
        "search_placeholder": "Filter by genomic peak ID...",
        "csv_col": "peak_id",
        "csv_suffix": "changed_peaks.csv",
    },
    "protein variants": {
        "plural": "protein variants",
        "plural_title": "Protein Variants",
        "singular": "Protein Variant",
        "cutoff_plural": "significant variants",
        "cutoff_singular": "variant",
        "badge_prefix": "Variant",
        "search_placeholder": "Filter by protein variant ID...",
        "csv_col": "variant_id",
        "csv_suffix": "changed_variants.csv",
    },
    "proteins": {
        "plural": "proteins",
        "plural_title": "Proteins",
        "singular": "Protein",
        "cutoff_plural": "significant proteins",
        "cutoff_singular": "protein",
        "badge_prefix": "Protein",
        "search_placeholder": "Filter by protein / gene ID...",
        "csv_col": "protein_id",
        "csv_suffix": "changed_proteins.csv",
    },
    "transcripts": {
        "plural": "transcripts",
        "plural_title": "Transcripts",
        "singular": "Transcript",
        "cutoff_plural": "significant transcripts",
        "cutoff_singular": "transcript",
        "badge_prefix": "Transcript",
        "search_placeholder": "Filter by transcript / isoform ID...",
        "csv_col": "transcript_id",
        "csv_suffix": "changed_transcripts.csv",
    },
    "sgRNAs": {
        "plural": "sgRNAs",
        "plural_title": "sgRNAs",
        "singular": "sgRNA",
        "cutoff_plural": "significant sgRNAs",
        "cutoff_singular": "sgRNA",
        "badge_prefix": "sgRNA",
        "search_placeholder": "Filter by sgRNA ID...",
        "csv_col": "sgrna_id",
        "csv_suffix": "changed_sgrnas.csv",
    },
    "resistome features": {
        "plural": "resistome features",
        "plural_title": "Resistome Features",
        "singular": "Resistome Feature",
        "cutoff_plural": "significant features",
        "cutoff_singular": "feature",
        "badge_prefix": "Feature",
        "search_placeholder": "Filter by resistome feature ID...",
        "csv_col": "feature_id",
        "csv_suffix": "changed_features.csv",
    },
}


def get_feature_noun_meta(feature_noun: str | None) -> dict[str, str]:
    fn = (feature_noun or "genes").strip()
    if fn in FEATURE_NOUN_META:
        return FEATURE_NOUN_META[fn]
    return {
        "plural": fn,
        "plural_title": fn.title(),
        "singular": "Feature",
        "cutoff_plural": f"significant {fn}",
        "cutoff_singular": "feature",
        "badge_prefix": "Feature",
        "search_placeholder": "Filter by feature ID...",
        "csv_col": "feature_id",
        "csv_suffix": "changed_features.csv",
    }


def extract_study_pw_docs(enr: dict[str, Any] | None, pw_docs_all: dict[str, Any] | None) -> dict[str, Any]:
    if not enr or not enr.get("mapped") or not pw_docs_all:
        return {}
    needed: set[str] = set()
    for db in (enr.get("dbs") or {}).values():
        for m in ("fg", "ora"):
            for r in ((db.get(m) or {}).get("rows") or []):
                p = r.get("p")
                if p:
                    needed.add(p)
    out: dict[str, Any] = {}
    for p in sorted(needed):
        doc = pw_docs_all.get(p)
        if isinstance(doc, dict):
            entry: dict[str, Any] = {}
            for k in ("brief", "full", "source_id", "collection", "url", "provenance"):
                if doc.get(k):
                    entry[k] = doc[k]
            out[p] = entry
    return out

# No truncation: embed 100% of shifted genes and 100% of changed pathways per study
# (paginated client-side so even 3,000+ shifted-gene studies render instantaneously)
MAX_GENES_EMBED = None
MAX_PATHWAYS_PER_DB = None


def esc(x: Any) -> str:
    return html.escape("" if x is None else str(x))


def safe_float(v: Any) -> float | None:
    if v is None or v == "" or v == "NA" or v == "NaN" or v == "Inf" or v == "-Inf":
        return None
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except Exception:
        return None


def safe_int(v: Any) -> int | None:
    x = safe_float(v)
    return int(round(x)) if x is not None else None


def pack_lfc(x: float | None) -> float | None:
    if x is None:
        return None
    if x != 0.0 and abs(x) < 0.001:
        return float(f"{x:.3e}")
    return round(x, 4)


def clean_journal(j: str) -> str:
    j = (j or "Unknown").strip()
    if "/" in j:
        j = j.split("/")[0].strip()
    return j


def resolve_gene_symbol(gene: str, species: str | None, gene_map: dict[str, Any] | None) -> str:
    if not gene_map or not gene:
        return ""
    g = gene.strip()
    base = g.split(".")[0]
    if base.startswith("ENSG"):
        return str((gene_map.get("human") or {}).get("ensembl", {}).get(base, ""))
    if base.startswith("ENSMUSG"):
        return str((gene_map.get("mouse") or {}).get("ensembl", {}).get(base, ""))
    if g.isdigit():
        sp = "mouse" if (species and "mouse" in species.lower()) else "human"
        return str((gene_map.get(sp) or {}).get("entrez", {}).get(g, ""))
    return ""


def _sample_stratified(pts: list[tuple[float, float]], max_n: int) -> list[list[float]]:
    if not pts:
        return []
    if len(pts) <= max_n:
        return [[round(x, 2), round(y, 2)] for x, y in pts]
    pts_sorted = sorted(pts, key=lambda t: t[0])
    chosen: dict[tuple[float, float], None] = {}
    # Keep extremes so the volcano silhouette outline stays faithful
    by_y = sorted(pts, key=lambda t: -t[1])
    for p in by_y[:min(24, max_n // 10)]:
        chosen[(round(p[0], 2), round(p[1], 2))] = None
    by_x = sorted(pts, key=lambda t: -abs(t[0]))
    for p in by_x[:min(24, max_n // 10)]:
        chosen[(round(p[0], 2), round(p[1], 2))] = None
    rem = max_n - len(chosen)
    if rem > 0:
        step = max(1, len(pts_sorted) // rem)
        for p in pts_sorted[::step]:
            chosen[(round(p[0], 2), round(p[1], 2))] = None
            if len(chosen) >= max_n:
                break
    return [[x, y] for x, y in chosen.keys()]


def load_gene_table_summary(
    gt_path: Path,
    contrast_meta: dict[str, Any] | None = None,
    species: str | None = None,
    gene_map: dict[str, Any] | None = None,
) -> dict[str, Any] | None:
    if gt_path.is_dir():
        bdir = gt_path
        gt_path = bdir / "deseq2_gene_table.tsv.gz"
        if contrast_meta is None:
            cj = bdir / "contrast.json"
            if cj.exists():
                try:
                    contrast_meta = json.loads(cj.read_text(encoding="utf-8"))
                except Exception:
                    contrast_meta = {}
    if not gt_path.exists():
        return None
    contrast_meta = contrast_meta or {}

    n_genes = 0
    n_tested = 0
    n_replaced = 0
    n_sig = 0
    n_sig_flips = 0
    n_sig_d05 = 0
    n_sig_d1 = 0
    n_sig_d1_same = 0
    n_sig_d2 = 0
    n_sig_d2_same = 0
    n_sig_d4 = 0
    n_sig_d4_same = 0
    max_abs_delta_sig = 0.0
    max_abs_delta_all = 0.0
    n_any_shift_all = 0
    n_any_shift_sig = 0
    n_any_shift_nonsig = 0
    n_nonsig_d1 = 0
    n_nonsig_d1_finite = 0
    n_nonsig_d1_na = 0
    deg_bug = 0
    deg_fix = 0
    deg_bug_only = 0
    deg_fix_only = 0
    deg_dir_flip = 0

    shifted_rows = []
    nonsig_d1_rows = []
    null_sample_rows = []
    bg_sig_pts: list[tuple[float, float]] = []
    bg_ns_pts: list[tuple[float, float]] = []
    sig_y_vals: list[float] = []

    with gzip.open(gt_path, "rt", encoding="utf-8", errors="replace") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            n_genes += 1
            gene = (row.get("gene") or "").strip()
            bm = safe_float(row.get("baseMean"))
            padj = safe_float(row.get("padj"))
            rep = str(row.get("replaced", "")).strip().upper() in ("TRUE", "T", "1")
            bl = safe_float(row.get("buggy_lfc"))
            fl = safe_float(row.get("fixed_lfc"))
            ml = safe_float(row.get("mle_lfc"))
            vl = safe_float(row.get("voom_lfc"))
            auc = safe_float(row.get("auc"))

            if rep:
                n_replaced += 1
            if bl is None or fl is None:
                continue
            dlfc = fl - bl
            adlfc = abs(dlfc)
            if adlfc > 0:
                n_any_shift_all += 1
                if adlfc > max_abs_delta_all:
                    max_abs_delta_all = adlfc
            if padj is None:
                if adlfc > 0:
                    n_any_shift_nonsig += 1
                # Track non-sig padj=NA large Cook-shifted features (excluded from GSEA ranking)
                if adlfc >= 1.0:
                    n_nonsig_d1 += 1
                    n_nonsig_d1_na += 1
                    sym = resolve_gene_symbol(gene, species, gene_map)
                    nonsig_d1_rows.append((
                        adlfc,
                        [
                            gene,
                            round(bm, 1) if bm is not None else None,
                            None,
                            pack_lfc(bl),
                            pack_lfc(fl),
                            pack_lfc(dlfc),
                            pack_lfc(ml),
                            pack_lfc(vl),
                            round(auc, 4) if auc is not None else None,
                            128 | (64 if rep else 0) | (2 if adlfc >= 1.0 else 0) | (4 if adlfc >= 2.0 else 0) | (1 if (bl * fl < 0) else 0),
                            sym if (sym and sym != gene) else "",
                        ],
                    ))
                continue
            n_tested += 1

            is_sig = padj < 0.05
            is_flip = (bl * fl < 0)

            b_up = is_sig and bl >= 1.0
            b_dn = is_sig and bl <= -1.0
            f_up = is_sig and fl >= 1.0
            f_dn = is_sig and fl <= -1.0
            b_deg = b_up or b_dn
            f_deg = f_up or f_dn
            if b_deg:
                deg_bug += 1
            if f_deg:
                deg_fix += 1
            is_deg_flip = (b_up and f_dn) or (b_dn and f_up)
            is_deg_chg = (b_deg != f_deg) or is_deg_flip
            if b_deg and not f_deg:
                deg_bug_only += 1
            elif f_deg and not b_deg:
                deg_fix_only += 1
            if is_deg_flip:
                deg_dir_flip += 1

            neg_log10_p = min(300.0, -math.log10(max(padj, 1e-300)))
            if is_sig:
                if adlfc > 0:
                    n_any_shift_sig += 1
                sig_y_vals.append(neg_log10_p)
                n_sig += 1
                if adlfc > max_abs_delta_sig:
                    max_abs_delta_sig = adlfc
                if is_flip:
                    n_sig_flips += 1
                if adlfc >= 0.5:
                    n_sig_d05 += 1
                if adlfc >= 1.0:
                    n_sig_d1 += 1
                    if not is_flip:
                        n_sig_d1_same += 1
                if adlfc >= 2.0:
                    n_sig_d2 += 1
                    if not is_flip:
                        n_sig_d2_same += 1
                if adlfc >= 4.0:
                    n_sig_d4 += 1
                    if not is_flip:
                        n_sig_d4_same += 1

                # Keep 100% of significant Cook's-shifted genes (any non-zero replaced shift, >=0.25 any shift, flip, or DEG change)
                if is_flip or is_deg_chg or (rep and adlfc > 0) or adlfc >= 0.25:
                    # Impact flags bitmask: 1=flip, 2=d>=1, 4=d>=2, 8=deg_lost(fix_only), 16=deg_spurious(bug_only), 32=deg_dir_flip, 64=replaced
                    flags = 0
                    if is_flip:
                        flags |= 1
                    if adlfc >= 1.0:
                        flags |= 2
                    if adlfc >= 2.0:
                        flags |= 4
                    if f_deg and not b_deg:
                        flags |= 8
                    if b_deg and not f_deg:
                        flags |= 16
                    if is_deg_flip:
                        flags |= 32
                    if rep:
                        flags |= 64
                    sym = resolve_gene_symbol(gene, species, gene_map)
                    shifted_rows.append((
                        adlfc,
                        is_flip,
                        [
                            gene,
                            round(bm, 1) if bm is not None else None,
                            float(f"{padj:.6g}"),
                            pack_lfc(bl),
                            pack_lfc(fl),
                            pack_lfc(dlfc),
                            pack_lfc(ml),
                            pack_lfc(vl),
                            round(auc, 4) if auc is not None else None,
                            flags,
                            sym if (sym and sym != gene) else "",
                        ],
                    ))
                else:
                    bg_sig_pts.append((fl, neg_log10_p))
                    if len(null_sample_rows) < 40:
                        sym = resolve_gene_symbol(gene, species, gene_map)
                        null_sample_rows.append((
                            abs(fl),
                            [
                                gene,
                                round(bm, 1) if bm is not None else None,
                                float(f"{padj:.6g}"),
                                pack_lfc(bl),
                                pack_lfc(fl),
                                pack_lfc(dlfc),
                                pack_lfc(ml),
                                pack_lfc(vl),
                                round(auc, 4) if auc is not None else None,
                                64 if rep else 0,
                                sym if (sym and sym != gene) else "",
                            ],
                        ))
            else:
                if adlfc > 0:
                    n_any_shift_nonsig += 1
                if adlfc >= 1.0:
                    n_nonsig_d1 += 1
                    n_nonsig_d1_finite += 1
                    sym = resolve_gene_symbol(gene, species, gene_map)
                    nonsig_d1_rows.append((
                        adlfc,
                        [
                            gene,
                            round(bm, 1) if bm is not None else None,
                            float(f"{padj:.6g}"),
                            pack_lfc(bl),
                            pack_lfc(fl),
                            pack_lfc(dlfc),
                            pack_lfc(ml),
                            pack_lfc(vl),
                            round(auc, 4) if auc is not None else None,
                            128 | (64 if rep else 0) | (2 if adlfc >= 1.0 else 0) | (4 if adlfc >= 2.0 else 0) | (1 if is_flip else 0),
                            sym if (sym and sym != gene) else "",
                        ],
                    ))
                if adlfc < 0.25:
                    bg_ns_pts.append((fl, neg_log10_p))

    # Sort shifted rows: flips & largest |dLFC| first
    shifted_rows.sort(key=lambda x: (-x[0], not x[1]))
    nonsig_d1_rows.sort(key=lambda x: -x[0])
    total_shifted = len(shifted_rows)
    nonsig_embed = [x[1] for x in nonsig_d1_rows[:350]]
    if total_shifted > 0:
        genes_out = [x[2] for x in (shifted_rows[:MAX_GENES_EMBED] if MAX_GENES_EMBED else shifted_rows)] + nonsig_embed
        is_null_sample = False
    elif nonsig_embed:
        genes_out = nonsig_embed
        is_null_sample = False
    else:
        null_sample_rows.sort(key=lambda x: -x[0])
        genes_out = [x[1] for x in null_sample_rows[:25]]
        is_null_sample = True

    volcano_bg = _sample_stratified(bg_sig_pts, 350) + _sample_stratified(bg_ns_pts, 300)
    if sig_y_vals:
        sig_y_vals.sort()
        raw_max_y = sig_y_vals[-1]
        p98_y = sig_y_vals[min(len(sig_y_vals) - 1, int(0.98 * len(sig_y_vals)))]
        if raw_max_y <= 35.0:
            volcano_y_cap = float(max(6, math.ceil(raw_max_y * 1.08)))
        else:
            volcano_y_cap = float(min(60, max(15, math.ceil(p98_y * 1.25))))
    else:
        volcano_y_cap = 10.0

    return {
        "has_gene_table": True,
        "coef_name": contrast_meta.get("coef_name"),
        "n_samples": contrast_meta.get("n_samples"),
        "n_genes_input": n_genes,
        "n_genes_tested": n_tested,
        "n_replaced": n_replaced,
        "n_sig05": n_sig,
        "n_sig_flips": n_sig_flips,
        "n_sig_d05": n_sig_d05,
        "n_sig_d1": n_sig_d1,
        "n_sig_d1_same": n_sig_d1_same,
        "n_sig_d2": n_sig_d2,
        "n_sig_d2_same": n_sig_d2_same,
        "n_sig_d4": n_sig_d4,
        "n_sig_d4_same": n_sig_d4_same,
        "max_abs_delta_sig": pack_lfc(max_abs_delta_sig) or 0.0,
        "max_abs_delta_all": pack_lfc(max_abs_delta_all) or 0.0,
        "n_any_shift_all": n_any_shift_all,
        "n_any_shift_sig": n_any_shift_sig,
        "n_any_shift_nonsig": n_any_shift_nonsig,
        "n_nonsig_d1": n_nonsig_d1,
        "n_nonsig_d1_finite": n_nonsig_d1_finite,
        "n_nonsig_d1_na": n_nonsig_d1_na,
        "deg_bug": deg_bug,
        "deg_fix": deg_fix,
        "deg_bug_only": deg_bug_only,
        "deg_fix_only": deg_fix_only,
        "deg_dir_flip": deg_dir_flip,
        "deg_changed": deg_bug_only + deg_fix_only + deg_dir_flip,
        "total_shifted_genes": total_shifted,
        "genes_capped": bool(MAX_GENES_EMBED and total_shifted > MAX_GENES_EMBED),
        "is_null_sample": is_null_sample,
        "volcano_y_cap": volcano_y_cap,
        "volcano_bg": volcano_bg,
        "genes": genes_out,
    }


def compact_enrichment(pw_raw: dict[str, Any] | None) -> dict[str, Any] | None:
    if not pw_raw:
        return None
    if not pw_raw.get("mapped"):
        return {
            "mapped": False,
            "species": pw_raw.get("species", "other"),
            "id_type": pw_raw.get("id_type", "unmapped"),
        }
    out: dict[str, Any] = {
        "mapped": True,
        "species": pw_raw.get("species"),
        "id_type": pw_raw.get("id_type"),
        "n_mapped_genes": pw_raw.get("n_mapped_genes"),
        "deg": pw_raw.get("deg") or {},
        "dbs": {},
    }
    total_fg_chg = 0
    total_ora_chg = 0
    for key, label in DB_ORDER:
        fg = pw_raw.get(f"fg_{key}") or {}
        ora = pw_raw.get(f"ora_{key}") or {}
        fg_all = fg.get("changed") or []
        ora_all = ora.get("changed") or []
        fg_chg_list = fg_all[:MAX_PATHWAYS_PER_DB] if MAX_PATHWAYS_PER_DB else fg_all
        ora_chg_list = ora_all[:MAX_PATHWAYS_PER_DB] if MAX_PATHWAYS_PER_DB else ora_all
        fg_bo = int(fg.get("n_sig_bug_only") or 0)
        fg_fo = int(fg.get("n_sig_fix_only") or 0)
        fg_fb = int(fg.get("n_sig_both_sign_flip") or 0)
        fg_tot_chg = fg_bo + fg_fo + fg_fb
        total_fg_chg += fg_tot_chg
        total_ora_chg += int(ora.get("total_sig_changed") or 0)
        out["dbs"][key] = {
            "label": label,
            "fg": {
                "nt": int(fg.get("n_tested") or 0),
                "sb": int(fg.get("n_sig_bug") or 0),
                "sf": int(fg.get("n_sig_fix") or 0),
                "bo": fg_bo,
                "fo": fg_fo,
                "chg": fg_tot_chg,
                "fb": fg_fb,
                "fa": int(fg.get("n_sig_any_sign_flip") or 0),
                "dnes": safe_float(fg.get("max_abs_delta_nes")) or 0.0,
                "rho": safe_float(fg.get("spearman_nes")),
                "rows": fg_chg_list,
                "capped": bool(MAX_PATHWAYS_PER_DB and len(fg_all) > MAX_PATHWAYS_PER_DB),
            },
            "ora": {
                "ub": int(ora.get("up_sig_bug") or 0),
                "uf": int(ora.get("up_sig_fix") or 0),
                "ubo": int(ora.get("up_bug_only") or 0),
                "ufo": int(ora.get("up_fix_only") or 0),
                "db": int(ora.get("dn_sig_bug") or 0),
                "df": int(ora.get("dn_sig_fix") or 0),
                "dbo": int(ora.get("dn_bug_only") or 0),
                "dfo": int(ora.get("dn_fix_only") or 0),
                "chg": int(ora.get("total_sig_changed") or 0),
                "flips": int(ora.get("n_dir_flips") or 0),
                "rows": ora_chg_list,
                "capped": bool(MAX_PATHWAYS_PER_DB and len(ora_all) > MAX_PATHWAYS_PER_DB),
            },
        }
    out["total_fg_changed"] = total_fg_chg
    out["total_ora_changed"] = total_ora_chg
    return out


def extract_shift_comparators(sc_raw: dict[str, Any] | None) -> dict[str, Any] | None:
    if not sc_raw:
        return None
    specs = [
        ("limma_voomqw", "limma-voom (quality weights)", "robust", False),
        ("limma_voom", "limma-voom (standard)", "robust", False),
        ("cpm_median", "Group Median Expression", "robust", False),
        ("wilcoxon_auc", "Wilcoxon Rank AUC", "robust", True),
        ("raw_mean", "Raw Arithmetic Mean (unreplaced)", "baseline", False),
    ]
    rows = []
    has_signal = False
    for key, label, grp, is_rank in specs:
        obj = sc_raw.get(key)
        if not isinstance(obj, dict) or not obj.get("ok"):
            continue
        d1_tot = safe_int(obj.get("d1_total")) or 0
        d1_agr = safe_int(obj.get("d1_dir_agree_fixed" if is_rank else "d1_closer_fixed"))
        fl_tot = safe_int(obj.get("flip_total")) or 0
        fl_agr = safe_int(obj.get("flip_agree_fixed"))
        sp_fix = safe_float(obj.get("replaced_spearman_fixed"))
        sp_bug = safe_float(obj.get("replaced_spearman_buggy"))
        if d1_tot > 0 or fl_tot > 0 or sp_fix is not None:
            has_signal = True
            rows.append({
                "key": key,
                "method": label,
                "group": grp,
                "is_rank": is_rank,
                "d1_agree": d1_agr,
                "d1_total": d1_tot,
                "d1_pct": round(100.0 * d1_agr / d1_tot, 1) if (d1_tot > 0 and d1_agr is not None) else None,
                "flip_agree": fl_agr,
                "flip_total": fl_tot,
                "flip_pct": round(100.0 * fl_agr / fl_tot, 1) if (fl_tot > 0 and fl_agr is not None) else None,
                "spearman_fix": sp_fix,
                "spearman_bug": sp_bug,
            })
    if not has_signal or not rows:
        return None
    return {
        "n_sig_d1": safe_int(sc_raw.get("n_sig_d1")) or 0,
        "n_sig_flips": safe_int(sc_raw.get("n_sig_flips")) or 0,
        "n_replaced": safe_int(sc_raw.get("n_replaced")) or 0,
        "voom_med_err_buggy": safe_float(sc_raw.get("voom_med_err_buggy")),
        "voom_med_err_fixed": safe_float(sc_raw.get("voom_med_err_fixed")),
        "rows": rows,
    }


PAGE_CSS = """
:root {
  --paper: #FFFFFF; --tint: #F7F8FA; --ink: #0D0E10; --soft: #555B64;
  --muted: #767D8A; --rule: #0D0E10; --hair: #DCDEE2;
  --accent: #1D4ED8; --accent-soft: #EFF6FF;
  --alarm: #B91C1C; --alarm-soft: #FEF2F2; --alarm-bdr: #FECACA;
  --amber: #B45309; --amber-soft: #FFFBEB; --amber-bdr: #FDE68A;
  --ok: #15803D; --ok-soft: #F0FDF4; --ok-bdr: #BBF7D0;
  --sans: "Inter", system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
  --mono: "IBM Plex Mono", ui-monospace, SFMono-Regular, Menlo, monospace;
}
*, *::before, *::after { box-sizing: border-box; }
body {
  margin: 0; background: var(--paper); color: var(--ink);
  font: 15px/1.58 var(--sans); font-variant-numeric: tabular-nums;
  -webkit-font-smoothing: antialiased;
}
a { color: var(--accent); text-decoration: none; }
a:hover { text-decoration: underline; }
code, .mono { font-family: var(--mono); font-size: .85em; }
.wrap { max-width: 1220px; margin: 0 auto; padding: 0 clamp(16px, 3vw, 40px) 72px; }

/* Reading Progress Bar + Sticky Whetstone Masthead */
#progress-bar {
  position: fixed; top: 0; left: 0; height: 3px; width: 0%;
  background: linear-gradient(90deg, var(--accent), #0F766E); z-index: 1000;
}
.mast-shell {
  position: sticky; top: 0; z-index: 30;
  background: rgba(255, 255, 255, 0.95); backdrop-filter: blur(10px);
  border-bottom: 2px solid var(--rule); margin-bottom: 22px;
}
.mast {
  max-width: 1220px; margin: 0 auto; padding: 14px clamp(16px, 3vw, 40px);
  display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center;
  gap: 10px 20px;
}
.brand {
  display: inline-flex; align-items: center; font-weight: 760; font-size: 1.16rem;
  letter-spacing: -.042em; color: var(--ink); text-decoration: none;
}
.brand:hover { color: var(--ink); text-decoration: none; }
.brand-dot { color: var(--accent); }
.brand-sub {
  font-family: var(--mono); font-weight: 500; font-size: .74rem;
  letter-spacing: .05em; text-transform: uppercase; color: var(--soft);
  margin-left: 12px; padding-left: 12px; border-left: 1px solid var(--hair);
}
.nav-links { display: flex; flex-wrap: wrap; gap: 4px 8px; font-size: .85rem; font-weight: 500; align-items: center; }
.nav-links a { color: var(--soft); padding: 5px 8px; text-decoration: none; }
.nav-links a:hover { color: var(--ink); background: var(--tint); text-decoration: none; }
.return-row {
  display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between;
  gap: 10px; margin: 0 0 14px;
}
.btn-return {
  display: inline-flex; align-items: center; gap: 7px;
  padding: 7px 14px; border: 1px solid var(--ink); background: var(--paper); color: var(--ink);
  font: 600 .84rem/1 var(--sans); text-decoration: none; cursor: pointer;
}
.btn-return:hover { border-color: var(--accent); color: var(--accent); background: var(--accent-soft); text-decoration: none; }

/* Header block */
.badge {
  display: inline-block; padding: 3px 9px; font-family: var(--mono); font-size: .72rem;
  font-weight: 500; letter-spacing: .03em; text-transform: uppercase;
  border: 1px solid var(--hair); background: var(--tint);
}
.b-flip  { color: var(--alarm); background: #FEE2E2; border-color: var(--alarm-bdr); }
.b-shift { color: var(--amber); background: var(--amber-soft); border-color: var(--amber-bdr); }
.b-ok    { color: var(--ok);    background: var(--ok-soft);    border-color: var(--ok-bdr); }
.b-note  { color: var(--accent); background: var(--accent-soft); border-color: #BFDBFE; }
.b-feat-gene { color: #334155; background: #F1F5F9; border-color: #CBD5E1; }
.b-feat-non  { color: #3730A3; background: #EEF2FF; border-color: #C7D2FE; font-weight: 600; }

h1 { font-size: clamp(1.5rem, 2.7vw, 2.15rem); font-weight: 760; line-height: 1.15; letter-spacing: -.032em; margin: 10px 0 8px; }
h2 { font-size: 1.24rem; font-weight: 740; letter-spacing: -.022em; margin: 34px 0 10px; padding-top: 16px; border-top: 2px solid var(--rule); display: flex; justify-content: space-between; align-items: baseline; flex-wrap: wrap; gap: 8px; }
h2 small { font-size: .8rem; font-weight: 500; color: var(--soft); }
.meta-line { color: var(--soft); font-size: .92rem; display: flex; flex-wrap: wrap; gap: 6px 16px; margin-bottom: 14px; }
.design-box {
  background: var(--tint); border: 1px solid var(--hair); border-left: 4px solid var(--accent);
  padding: 11px 15px; font-size: .86rem; color: var(--soft); margin: 14px 0 18px;
}
.design-box strong { color: var(--ink); }
.nearmiss-banner {
  background: #F0FDF4; border: 1.5px solid #86EFAC; border-left: 5px solid #15803D;
  padding: 14px 16px; margin: 14px 0 18px; font-size: .91rem; line-height: 1.52; color: #14532D;
}
.nearmiss-banner strong { color: #14532D; }
.sim-kicker {
  display: block; text-transform: none; letter-spacing: 0; font-size: .68rem;
  color: #15803D; font-weight: 600; margin-bottom: 2px; line-height: 1.25;
}

/* KPI Strip */
.kpi-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(168px, 1fr)); gap: 10px; margin: 18px 0 24px; }
.kpi { padding: 13px 14px; background: var(--paper); border: 1px solid var(--hair); border-top: 3px solid var(--rule); }
.kpi.k-alarm { border-top-color: var(--alarm); }
.kpi.k-teal { border-top-color: #0F766E; }
.kpi.k-amber { border-top-color: var(--amber); }
.kpi.k-ok { border-top-color: var(--ok); }
.kpi .lbl { font-size: .71rem; text-transform: uppercase; letter-spacing: .06em; color: var(--muted); font-weight: 700; }
.kpi .val { font-size: 1.42rem; font-weight: 760; letter-spacing: -.02em; margin-top: 2px; }
.kpi .sub { font-size: .78rem; color: var(--soft); margin-top: 2px; }
.kpi.k-alarm .val { color: var(--alarm); }
.kpi.k-teal .val { color: #0F766E; }
.kpi.k-amber .val { color: var(--amber); }
.kpi.k-ok .val { color: var(--ok); }

/* Scatter + Volcano + Summary split */
.vis-grid { display: grid; grid-template-columns: minmax(320px, 520px) minmax(0, 1fr); gap: 20px; align-items: start; margin: 14px 0 22px; }
@media (max-width: 900px) { .vis-grid { grid-template-columns: 1fr; } }
.plot-card { border: 1px solid var(--hair); background: var(--paper); padding: 12px; position: relative; }
.plot-title { font-size: .78rem; font-weight: 700; text-transform: uppercase; letter-spacing: .04em; color: var(--soft); margin-bottom: 8px; display: flex; justify-content: space-between; align-items: center; gap: 8px; flex-wrap: wrap; }
.plot-tabs { display: inline-flex; gap: 4px; flex-wrap: wrap; }
.plot-tabs .pill { font-size: .73rem; padding: 3px 8px; text-transform: none; letter-spacing: 0; }
canvas#lfc-canvas { width: 100%; height: 340px; display: block; cursor: crosshair; }
.volc-bar {
  display: flex; flex-wrap: wrap; align-items: center; gap: 8px;
  margin-top: 8px; padding: 7px 9px; background: var(--tint); border: 1px solid var(--hair);
  font-size: .76rem; color: var(--soft);
}
.volc-bar .pill { padding: 3px 9px; font-size: .74rem; }
.volc-bar input[type="range"] { flex: 1 1 120px; min-width: 90px; accent-color: var(--accent); cursor: pointer; }
.volc-lbl { font-weight: 700; font-size: .73rem; color: var(--ink); }
.volc-badge {
  margin-left: auto; font-family: var(--mono); font-size: .73rem; font-weight: 600;
  color: var(--ink); background: var(--paper); border: 1px solid var(--hair);
  padding: 2px 7px; border-radius: 3px; white-space: nowrap;
}
.plot-legend { display: flex; flex-wrap: wrap; gap: 8px 14px; font-size: .75rem; color: var(--soft); margin-top: 8px; }
.comp-baseline td { background: #FAF7F5; border-top: 2px solid var(--hair); }
.comp-note { font-size: .8rem; color: var(--soft); margin: 8px 0 0; line-height: 1.5; }
.dot { display: inline-block; width: 9px; height: 9px; border-radius: 50%; margin-right: 4px; vertical-align: middle; }
.tooltip {
  position: absolute; pointer-events: none; background: rgba(13,14,16,.95); color: #fff;
  padding: 7px 10px; font-size: .78rem; border-radius: 4px; display: none; z-index: 30;
  max-width: 260px; line-height: 1.4; box-shadow: 0 4px 14px rgba(0,0,0,.22);
}

/* Controls & Pills */
.controls { display: flex; flex-wrap: wrap; gap: 8px; align-items: center; margin: 12px 0; }
input[type="search"] {
  padding: 7px 11px; border: 1px solid var(--hair); font: inherit; font-size: .88rem;
  min-width: 220px; flex: 1 1 220px; max-width: 340px; background: var(--paper);
}
input[type="search"]:focus { outline: 2px solid var(--accent); border-color: var(--accent); }
.pill-bar { display: flex; flex-wrap: wrap; gap: 6px; }
.pill {
  padding: 5px 10px; border: 1px solid var(--hair); background: var(--paper); color: var(--ink);
  font: 600 .78rem var(--sans); cursor: pointer; border-radius: 3px;
}
.pill:hover { border-color: var(--ink); }
.pill.active { background: var(--ink); color: var(--paper); border-color: var(--ink); }
.btn-dl {
  padding: 6px 11px; border: 1px solid var(--ink); background: var(--paper); color: var(--ink);
  font: 600 .78rem var(--sans); cursor: pointer; margin-left: auto;
}
.btn-dl:hover { background: var(--ink); color: var(--paper); }

/* Tables */
.tbl-wrap { overflow-x: auto; border: 1px solid var(--hair); }
table { width: 100%; border-collapse: collapse; font-size: .84rem; }
th, td { text-align: left; padding: 7px 9px; border-bottom: 1px solid var(--hair); vertical-align: top; }
th {
  background: var(--tint); font-size: .72rem; text-transform: uppercase; letter-spacing: .05em;
  color: var(--soft); border-bottom: 1.5px solid var(--rule); white-space: nowrap;
}
th.sortable { cursor: pointer; user-select: none; }
th.sortable:hover { color: var(--ink); }
td.num, th.num { text-align: right; font-family: var(--mono); font-size: .8rem; white-space: nowrap; }
tr:hover td { background: #FAFBFD; }
.tag { display: inline-block; padding: 1px 6px; border-radius: 3px; font-size: .71rem; font-weight: 700; white-space: nowrap; margin: 1px 3px 1px 0; }
.t-flip { background: #FEE2E2; color: #B91C1C; border: 1px solid #FECACA; }
.t-shift { background: var(--amber-soft); color: var(--amber); border: 1px solid var(--amber-bdr); }
.t-miss { background: #CCFBF1; color: #0F766E; border: 1px solid #5EEAD4; }
.t-spur { background: #FEF3C7; color: #B45309; border: 1px solid #FCD34D; }
.t-ok { background: var(--ok-soft); color: var(--ok); border: 1px solid var(--ok-bdr); }

/* Shifted Genes/Features, Comparator, and Magnitude Summary table layout + wrapping headers */
#genes-table, .comp-tbl, .mag-tbl { width: 100%; table-layout: auto; }
#genes-table th, #genes-table th.num, .comp-tbl th, .comp-tbl th.num, .mag-tbl th, .mag-tbl th.num {
  white-space: normal; line-height: 1.25; vertical-align: bottom;
  padding: 7px 8px; font-size: .7rem;
}
#genes-table td { padding: 7px 6px; }
#genes-table th.col-gene, #genes-table td.col-gene { min-width: 118px; max-width: 185px; overflow-wrap: anywhere; }
#genes-table th.col-bm, #genes-table td.col-bm { width: 74px; max-width: 82px; padding-left: 5px; padding-right: 5px; }
#genes-table th.col-p, #genes-table td.col-p { width: 76px; max-width: 84px; padding-left: 5px; padding-right: 5px; }
#genes-table th.col-num, #genes-table td.col-num { width: 66px; max-width: 76px; padding-left: 5px; padding-right: 5px; }
#genes-table th.col-impact, #genes-table td.col-impact { min-width: 210px; white-space: normal; }
#genes-table td.col-impact .tag { white-space: normal; line-height: 1.3; }

/* Enrichment Explorer table layout + compact 2-line numeric headers */
#pw-tbl { width: 100%; table-layout: auto; }
#pw-tbl th {
  white-space: normal; line-height: 1.22; vertical-align: bottom;
  padding: 7px 6px; font-size: .69rem;
}
#pw-tbl td { padding: 7px 6px; }
#pw-tbl th.col-db, #pw-tbl td.col-db { width: 88px; white-space: nowrap; }
#pw-tbl th.col-pw, #pw-tbl td.col-pw { min-width: 300px; width: 34%; white-space: normal; overflow-wrap: break-word; }
#pw-tbl th.col-out, #pw-tbl td.col-out { width: 148px; white-space: nowrap; }
#pw-tbl th.col-dir, #pw-tbl td.col-dir { width: 46px; white-space: nowrap; text-align: center; }
#pw-tbl th.col-num, #pw-tbl td.col-num { width: 58px; max-width: 66px; padding-left: 5px; padding-right: 5px; }
#pw-tbl th.col-ov, #pw-tbl td.col-ov { width: 64px; max-width: 72px; padding-left: 5px; padding-right: 5px; }
#pw-tbl th.col-p, #pw-tbl td.col-p { min-width: 74px; padding-left: 5px; padding-right: 5px; }
#pw-tbl th.col-genes, #pw-tbl td.col-genes { min-width: 150px; }

/* Official MSigDB pathway hover/focus documentation tooltip */
.pw-term {
  appearance: none; -webkit-appearance: none; border: 0; background: none; padding: 0; margin: 0;
  font: inherit; color: var(--ink); text-align: left; cursor: pointer;
  display: inline; line-height: 1.42;
}
.pw-term code {
  font-size: .79rem; color: var(--ink);
  border-bottom: 1px dotted #94A3B8;
  transition: color .12s ease, border-color .12s ease;
}
.pw-term:hover code, .pw-term:focus-visible code, .pw-term.is-open code {
  color: var(--accent); border-bottom-color: var(--accent);
}
.pw-term:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; border-radius: 2px; }
.pw-info-dot {
  display: inline-flex; align-items: center; justify-content: center;
  width: 14px; height: 14px; margin-left: 5px; border-radius: 50%;
  background: #EFF6FF; color: #1D4ED8; border: 1px solid #BFDBFE;
  font: 700 9px/1 var(--sans); vertical-align: middle; flex-shrink: 0;
}
.pw-term:hover .pw-info-dot, .pw-term.is-open .pw-info-dot {
  background: #1D4ED8; color: #FFFFFF; border-color: #1D4ED8;
}
.pw-popover {
  position: fixed; z-index: 950; display: none;
  width: min(440px, calc(100vw - 24px));
  background: #FFFFFF; color: var(--ink);
  border: 1px solid #CBD5E1; border-top: 3px solid var(--accent);
  border-radius: 6px; padding: 12px 14px;
  box-shadow: 0 12px 32px rgba(13, 14, 16, 0.18), 0 2px 6px rgba(13, 14, 16, 0.08);
  font-size: .82rem; line-height: 1.5;
}
.pw-popover.open { display: block; }
.pw-pop-head {
  display: flex; align-items: flex-start; justify-content: space-between; gap: 8px;
  margin-bottom: 6px;
}
.pw-pop-title {
  font-family: var(--mono); font-size: .78rem; font-weight: 700; color: var(--ink);
  word-break: break-word; line-height: 1.35;
}
.pw-pop-close {
  appearance: none; border: 0; background: transparent; color: var(--muted);
  font-size: 1rem; line-height: 1; padding: 0 2px; cursor: pointer; flex-shrink: 0;
}
.pw-pop-close:hover { color: var(--ink); }
.pw-pop-meta { display: flex; flex-wrap: wrap; gap: 5px; margin-bottom: 8px; }
.pw-pop-chip {
  display: inline-block; padding: 1px 6px; border-radius: 3px;
  font-family: var(--mono); font-size: .7rem; font-weight: 600;
  background: var(--tint); color: #334155; border: 1px solid var(--hair);
}
.pw-pop-chip.src { background: #EFF6FF; color: #1D4ED8; border-color: #BFDBFE; }
.pw-pop-brief { margin: 0 0 6px; color: #1F2937; font-size: .82rem; line-height: 1.52; }
.pw-pop-full {
  margin: 6px 0 6px; padding-top: 6px; border-top: 1px solid var(--hair);
  color: #4B5563; font-size: .78rem; line-height: 1.48;
  max-height: 150px; overflow-y: auto;
}
.pw-pop-foot {
  margin-top: 8px; padding-top: 7px; border-top: 1px solid var(--hair);
  display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 6px;
  font-size: .73rem; color: var(--muted);
}
.pw-pop-foot a { font-weight: 600; color: var(--accent); text-decoration: none; white-space: nowrap; }
.pw-pop-foot a:hover { text-decoration: underline; }
.gene-chip {
  display: inline-block; padding: 1px 6px; margin: 1px 3px 1px 0; border-radius: 3px;
  background: var(--tint); border: 1px solid var(--hair); color: var(--ink);
  font: 500 .74rem var(--mono); cursor: pointer;
}
.gene-chip:hover { border-color: var(--accent); color: var(--accent); background: var(--accent-soft); }
.status-bar { display: flex; justify-content: space-between; align-items: center; gap: 10px; font-size: .82rem; color: var(--soft); margin: 8px 0; flex-wrap: wrap; }
.empty-note { padding: 18px; background: var(--tint); border: 1px solid var(--hair); color: var(--soft); font-size: .88rem; }
.repro-box {
  background: #0D0E10; color: #F1F5F9; padding: 14px 16px; font-family: var(--mono);
  font-size: .8rem; line-height: 1.55; white-space: pre; overflow-x: auto; border-radius: 3px; margin-top: 10px;
}
footer { margin-top: 44px; padding-top: 16px; border-top: 1px solid var(--hair); font-size: .8rem; color: var(--muted); display: flex; justify-content: space-between; flex-wrap: wrap; gap: 8px; }
"""

PAGE_JS = r"""
(function(){
  const D = JSON.parse(document.getElementById('paper-data').textContent);

  function fmtNum(x, dec=2){
    if (x === null || x === undefined || Number.isNaN(x)) return '-';
    return Number(x).toLocaleString(undefined, {minimumFractionDigits: dec, maximumFractionDigits: dec});
  }
  function fmtLfc(x){
    if (x === null || x === undefined || Number.isNaN(x)) return '-';
    const v = Number(x);
    if (v !== 0 && Math.abs(v) < 0.001) return v.toExponential(2);
    return v.toLocaleString(undefined, {minimumFractionDigits: 3, maximumFractionDigits: 3});
  }
  function fmtP(p){
    if (p === null || p === undefined || Number.isNaN(p)) return '-';
    const v = Number(p);
    if (v === 0) return '0 at stored precision';
    if (v < 0.001) return v.toExponential(2);
    return v.toFixed(4);
  }
  function escHtml(s){
    return String(s ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  }
  function dlCSV(filename, headers, rows){
    const lines = [headers.join(',')];
    for (const r of rows){
      lines.push(r.map(v => {
        const s = v === null || v === undefined ? '' : String(v);
        return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
      }).join(','));
    }
    const blob = new Blob([lines.join('\n')], {type: 'text/csv;charset=utf-8;'});
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = filename; a.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  // ---- 1. Animated Volcano Plot + Before-vs-After LFC Scatter Plot ----
  const canvas = document.getElementById('lfc-canvas');
  const tip = document.getElementById('plot-tip');
  const genes = (D.gene_data && D.gene_data.genes) ? D.gene_data.genes : [];
  const volcBg = (D.gene_data && D.gene_data.volcano_bg) ? D.gene_data.volcano_bg : [];
  const yCap = (D.gene_data && D.gene_data.volcano_y_cap) ? Number(D.gene_data.volcano_y_cap) : 10;
  const isNullSample = Boolean(D.gene_data && D.gene_data.is_null_sample);
  const degBugTotal = Number((D.gene_data && D.gene_data.deg_bug) || 0);
  const degFixTotal = Number((D.gene_data && D.gene_data.deg_fix) || 0);
  const hasSigD1 = Boolean(D.gene_data && (D.gene_data.n_sig_d1 || 0) > 0);
  const sigGenesOnly = genes.filter(g => !((g[9] || 0) & 128));
  const plotGenes = (sigGenesOnly.length > 0 && hasSigD1) ? sigGenesOnly : genes;
  const volcPlotGenes = plotGenes.filter(g => g[2] !== null && g[2] !== undefined && !Number.isNaN(g[2]));
  const volcOmittedNa = plotGenes.length - volcPlotGenes.length;
  const shiftedDegBug = sigGenesOnly.reduce((acc, g) => acc + ((g[2] !== null && g[2] < 0.05 && Math.abs(g[3] || 0) >= 1.0) ? 1 : 0), 0);
  const bgDegConst = Math.max(0, degBugTotal - shiftedDegBug);

  const volcControls = document.getElementById('volc-controls');
  const volcSlider = document.getElementById('volc-slider');
  const volcPlayBtn = document.getElementById('volc-play');
  const volcBadge = document.getElementById('volc-deg-badge');
  const volcLegend = document.getElementById('plot-legend');
  const plotModeBtns = document.querySelectorAll('[data-plotmode]');

  let plotMode = (!isNullSample && volcPlotGenes.length > 0) ? 'volcano' : 'scatter';
  let animT = 0; // 0 = Buggy default, 1 = Fixed (useReplaced=TRUE)
  const reduceMotion = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  let playing = (plotMode === 'volcano' && !reduceMotion);
  if (reduceMotion) animT = 1;
  let rafId = null;
  let cycleStart = null;
  let plottedPts = [];

  const drawOrder = [...plotGenes].sort((a,b) => ((a[9]&1) - (b[9]&1)) || (Math.abs(a[5]) - Math.abs(b[5])));
  const volcDrawOrder = [...volcPlotGenes].sort((a,b) => ((a[9]&1) - (b[9]&1)) || (Math.abs(a[5]) - Math.abs(b[5])));
  let maxAbsLfc = 2.0;
  for (const g of plotGenes){
    maxAbsLfc = Math.max(maxAbsLfc, Math.abs(g[3] || 0), Math.abs(g[4] || 0));
  }
  for (const p of volcBg){
    maxAbsLfc = Math.max(maxAbsLfc, Math.abs(p[0] || 0));
  }
  maxAbsLfc = Math.min(Math.ceil(maxAbsLfc * 1.06), 28);

  function negLog10P(p){
    if (p === null || p === undefined || Number.isNaN(p)) return null;
    return Math.min(yCap, -Math.log10(Math.max(Number(p), 1e-300)));
  }

  function easeInOut(u){
    return u < 0.5 ? 4 * u * u * u : 1 - Math.pow(-2 * u + 2, 3) / 2;
  }

  const featMeta = D.feature_meta || {};
  const isGeneStudy = (D.is_gene_rnaseq !== false);
  const isMappedEnr = Boolean(D.is_enr_mapped ?? (D.enrichment && D.enrichment.mapped));
  const featPlural = D.feature_noun || featMeta.plural || 'genes';
  const featBadgePrefix = featMeta.badge_prefix || (isGeneStudy ? 'DEG' : 'Feature');
  const featCsvCol = featMeta.csv_col || (isGeneStudy ? 'gene_id' : 'feature_id');
  const featCsvSuffix = featMeta.csv_suffix || (isGeneStudy ? 'changed_genes.csv' : 'changed_features.csv');

  function updateVolcBadge(t){
    if (!volcBadge) return;
    let curDeg;
    if (t === 0) curDeg = degBugTotal;
    else if (t === 1) curDeg = degFixTotal;
    else {
      let shDeg = 0;
      for (const g of genes){
        if ((g[9] || 0) & 128) continue;
        const lx = g[3] + t * (g[4] - g[3]);
        if (g[2] !== null && g[2] < 0.05 && Math.abs(lx) >= 1.0) shDeg++;
      }
      curDeg = bgDegConst + shDeg;
    }
    const state = t === 0 ? 'Original behaviour' : (t === 1 ? 'Patched behaviour' : 'Transitioning...');
    const diff = curDeg - degBugTotal;
    const diffStr = diff === 0 ? '' : ` (${diff > 0 ? '+' : ''}${diff.toLocaleString()})`;
    const unitLbl = isGeneStudy ? 'DEGs' : 'Sig. features';
    volcBadge.textContent = `${state} · ${unitLbl} (|LFC|>=1): ${curDeg.toLocaleString()}${diffStr}`;
  }

  function drawVolcano(t){
    if (!canvas) return;
    const dpr = window.devicePixelRatio || 1;
    const W = canvas.clientWidth || 440;
    const H = 340;
    if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)){
      canvas.width = Math.round(W * dpr);
      canvas.height = Math.round(H * dpr);
    }
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);

    const pad = {l: 48, r: 16, t: 16, b: 38};
    const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;

    if (!genes.length && !volcBg.length){
      ctx.fillStyle = '#767D8A';
      ctx.font = '13px system-ui, sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText(isGeneStudy ? 'No per-gene table available for volcano plot.' : 'No per-feature table available for volcano plot.', W/2, H/2);
      return;
    }
    if (!volcPlotGenes.length && volcOmittedNa > 0){
      plottedPts = [];
      ctx.fillStyle = '#555B64';
      ctx.font = '13px system-ui, sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText(`All ${volcOmittedNa.toLocaleString()} shifted ${featPlural} have missing (NA) padj and are omitted from the volcano plot.`, W/2, H/2 - 10);
      ctx.fillStyle = '#767D8A';
      ctx.font = '12px system-ui, sans-serif';
      ctx.fillText('Use the Original vs. Patched Scatter tab to inspect their LFC shifts.', W/2, H/2 + 12);
      updateVolcBadge(t);
      return;
    }

    const sx = v => pad.l + ((Math.max(-maxAbsLfc, Math.min(maxAbsLfc, v)) + maxAbsLfc) / (2 * maxAbsLfc)) * pw;
    const sy = v => pad.t + (1 - Math.max(0, Math.min(yCap, v)) / yCap) * ph;

    // DEG cutoff shading (|LFC| >= 1 and padj < 0.05)
    const ySig = sy(Math.min(yCap, -Math.log10(0.05)));
    ctx.fillStyle = 'rgba(29, 78, 216, 0.035)';
    ctx.fillRect(pad.l, pad.t, sx(-1) - pad.l, Math.max(0, ySig - pad.t));
    ctx.fillRect(sx(1), pad.t, (pad.l + pw) - sx(1), Math.max(0, ySig - pad.t));

    // Reference lines: |LFC|=1, LFC=0, padj=0.05
    ctx.strokeStyle = '#CBD5E1'; ctx.lineWidth = 1; ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(sx(-1), pad.t); ctx.lineTo(sx(-1), pad.t + ph);
    ctx.moveTo(sx(1), pad.t);  ctx.lineTo(sx(1), pad.t + ph);
    ctx.moveTo(pad.l, ySig);   ctx.lineTo(pad.l + pw, ySig);
    ctx.stroke();
    ctx.setLineDash([]);

    ctx.strokeStyle = '#9CA3AF'; ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(sx(0), pad.t); ctx.lineTo(sx(0), pad.t + ph);
    ctx.stroke();

    // Unshifted background cloud
    ctx.fillStyle = '#CBD5E1';
    ctx.globalAlpha = 0.45;
    for (const p of volcBg){
      const bx = sx(p[0]), by = sy(p[1]);
      ctx.beginPath(); ctx.arc(bx, by, 1.9, 0, Math.PI * 2); ctx.fill();
    }
    ctx.globalAlpha = 1;

    // Motion trails from buggy position -> current interpolated position (finite padj only)
    if (t > 0.01){
      for (const g of volcDrawOrder){
        const fl = g[9] || 0;
        const isFlip = (fl & 1) !== 0;
        const isD1 = (fl & 2) !== 0;
        if (!isFlip && !isD1 && Math.abs(g[5] || 0) < 0.5) continue;
        const yp = negLog10P(g[2]);
        if (yp === null) continue;
        const x0 = sx(g[3]), x1 = sx(g[3] + t * (g[4] - g[3])), y = sy(yp);
        ctx.strokeStyle = isFlip ? 'rgba(185, 28, 28, 0.32)' : 'rgba(217, 119, 6, 0.28)';
        ctx.lineWidth = isFlip ? 1.5 : 1.1;
        ctx.beginPath(); ctx.moveTo(x0, y); ctx.lineTo(x1, y); ctx.stroke();
      }
    }

    // Moving shifted genes (y stays fixed because padj is unchanged; LFC slides horizontally; NA padj omitted)
    plottedPts = [];
    for (const g of volcDrawOrder){
      const yp = negLog10P(g[2]);
      if (yp === null) continue;
      const curLfc = g[3] + t * (g[4] - g[3]);
      const x = sx(curLfc), y = sy(yp);
      const fl = g[9] || 0;
      const isFlip = (fl & 1) !== 0;
      const isD1 = (fl & 2) !== 0;
      ctx.fillStyle = isFlip ? '#B91C1C' : (isD1 ? '#D97706' : '#2563EB');
      ctx.globalAlpha = isFlip ? 0.94 : (isD1 ? 0.84 : 0.62);
      const r = isFlip ? 4.2 : (isD1 ? 3.4 : 2.5);
      ctx.beginPath(); ctx.arc(x, y, r, 0, Math.PI * 2); ctx.fill();
      plottedPts.push({x, y, g, r: r + 3});
    }
    ctx.globalAlpha = 1;

    // Frame & labels
    ctx.strokeStyle = '#0D0E10'; ctx.lineWidth = 1.2;
    ctx.strokeRect(pad.l, pad.t, pw, ph);
    ctx.fillStyle = '#555B64'; ctx.font = '11px ui-monospace, monospace';
    ctx.textAlign = 'center';
    const xTitle = t < 0.03 ? 'log2 Fold Change (Original behaviour)' :
                   (t > 0.97 ? 'log2 Fold Change (Patched behaviour)' : 'log2 Fold Change (Original -> Patched)');
    ctx.fillText(xTitle, pad.l + pw/2, H - 8);
    ctx.fillText('-' + maxAbsLfc, pad.l, H - 22);
    ctx.fillText('0', sx(0), H - 22);
    ctx.fillText('+' + maxAbsLfc, pad.l + pw, H - 22);

    ctx.save();
    ctx.translate(14, pad.t + ph/2);
    ctx.rotate(-Math.PI/2);
    ctx.fillText('-log10(padj)' + (yCap >= 15 ? ' (capped)' : ''), 0, 0);
    ctx.restore();
    ctx.textAlign = 'right';
    ctx.fillText(String(yCap), pad.l - 6, pad.t + 8);
    ctx.fillText(String(Math.round(yCap/2)), pad.l - 6, pad.t + ph/2 + 4);
    ctx.fillText('0', pad.l - 6, pad.t + ph);

    updateVolcBadge(t);
  }

  function drawScatter(){
    if (!canvas) return;
    const dpr = window.devicePixelRatio || 1;
    const W = canvas.clientWidth || 440;
    const H = 340;
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);

    const pad = {l: 48, r: 16, t: 16, b: 38};
    const pw = W - pad.l - pad.r, ph = H - pad.t - pad.b;

    if (!genes.length){
      ctx.fillStyle = '#767D8A';
      ctx.font = '13px system-ui, sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText(D.gene_data && D.gene_data.has_gene_table ? `Zero significant (padj < 0.05) ${featPlural} in this contrast.` : (isGeneStudy ? 'No per-gene table available for scatter plot.' : 'No per-feature table available for scatter plot.'), W/2, H/2);
      return;
    }

    let maxAbs = 2.0;
    for (const g of genes){
      maxAbs = Math.max(maxAbs, Math.abs(g[3] || 0), Math.abs(g[4] || 0));
    }
    maxAbs = Math.min(Math.ceil(maxAbs * 1.08), 28);
    const sx = v => pad.l + ((Math.max(-maxAbs, Math.min(maxAbs, v)) + maxAbs) / (2 * maxAbs)) * pw;
    const sy = v => pad.t + (1 - (Math.max(-maxAbs, Math.min(maxAbs, v)) + maxAbs) / (2 * maxAbs)) * ph;

    // Quadrant shading for sign flips
    ctx.fillStyle = 'rgba(185, 28, 28, 0.045)';
    ctx.fillRect(pad.l, pad.t, pw/2, ph/2);
    ctx.fillRect(pad.l + pw/2, pad.t + ph/2, pw/2, ph/2);

    // Grid & axes
    ctx.strokeStyle = '#E5E7EB'; ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(sx(-1), pad.t); ctx.lineTo(sx(-1), pad.t + ph);
    ctx.moveTo(sx(1), pad.t);  ctx.lineTo(sx(1), pad.t + ph);
    ctx.moveTo(pad.l, sy(-1)); ctx.lineTo(pad.l + pw, sy(-1));
    ctx.moveTo(pad.l, sy(1));  ctx.lineTo(pad.l + pw, sy(1));
    ctx.stroke();

    // Zero axes
    ctx.strokeStyle = '#9CA3AF'; ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(sx(0), pad.t); ctx.lineTo(sx(0), pad.t + ph);
    ctx.moveTo(pad.l, sy(0)); ctx.lineTo(pad.l + pw, sy(0));
    ctx.stroke();

    // Diagonal y = x
    ctx.strokeStyle = '#111827'; ctx.setLineDash([4, 4]); ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(sx(-maxAbs), sy(-maxAbs));
    ctx.lineTo(sx(maxAbs), sy(maxAbs));
    ctx.stroke();
    ctx.setLineDash([]);

    // Points
    plottedPts = [];
    for (const g of drawOrder){
      const x = sx(g[3]), y = sy(g[4]);
      const fl = g[9] || 0;
      const isFlip = (fl & 1) !== 0;
      const isD1 = (fl & 2) !== 0;
      ctx.fillStyle = isFlip ? '#B91C1C' : (isD1 ? '#D97706' : '#2563EB');
      ctx.globalAlpha = isFlip ? 0.92 : (isD1 ? 0.80 : 0.55);
      const r = isFlip ? 4.2 : (isD1 ? 3.4 : 2.6);
      ctx.beginPath(); ctx.arc(x, y, r, 0, Math.PI * 2); ctx.fill();
      plottedPts.push({x, y, g, r: r + 3});
    }
    ctx.globalAlpha = 1;

    // Frame & labels
    ctx.strokeStyle = '#0D0E10'; ctx.lineWidth = 1.2;
    ctx.strokeRect(pad.l, pad.t, pw, ph);
    ctx.fillStyle = '#555B64'; ctx.font = '11px ui-monospace, monospace';
    ctx.textAlign = 'center';
    ctx.fillText('Original behaviour lfcShrink() LFC', pad.l + pw/2, H - 8);
    ctx.fillText('-' + maxAbs, pad.l, H - 22);
    ctx.fillText('0', sx(0), H - 22);
    ctx.fillText('+' + maxAbs, pad.l + pw, H - 22);

    ctx.save();
    ctx.translate(14, pad.t + ph/2);
    ctx.rotate(-Math.PI/2);
    ctx.fillText('Patched behaviour (Cook-replaced) LFC', 0, 0);
    ctx.restore();
    ctx.textAlign = 'right';
    ctx.fillText('+' + maxAbs, pad.l - 6, pad.t + 8);
    ctx.fillText('0', pad.l - 6, sy(0) + 4);
    ctx.fillText('-' + maxAbs, pad.l - 6, pad.t + ph);
  }

  function stopAnim(){
    playing = false;
    if (rafId){ cancelAnimationFrame(rafId); rafId = null; }
    if (volcPlayBtn){ volcPlayBtn.innerHTML = '&#9654; Replay'; volcPlayBtn.classList.remove('active'); }
  }

  function startAnim(){
    if (plotMode !== 'volcano') return;
    playing = true;
    const CYCLE_MS = 5400; // 1.2s hold Buggy, 1.5s slide -> Fixed, 1.9s hold Fixed, 0.8s glide back
    const startOffset = animT >= 0.99 ? 2700 : (animT <= 0.01 ? 0 : (1200 + animT * 1500));
    cycleStart = null;
    if (volcPlayBtn){ volcPlayBtn.innerHTML = '&#9646;&#9646; Pause'; volcPlayBtn.classList.add('active'); }
    function step(ts){
      if (!playing || plotMode !== 'volcano'){ rafId = null; return; }
      if (cycleStart === null) cycleStart = ts - startOffset;
      const e = (ts - cycleStart) % CYCLE_MS;
      if (e < 1200) animT = 0;
      else if (e < 2700) animT = easeInOut((e - 1200) / 1500);
      else if (e < 4600) animT = 1;
      else animT = 1 - easeInOut((e - 4600) / 800);
      if (volcSlider) volcSlider.value = String(Math.round(animT * 1000));
      drawVolcano(animT);
      rafId = requestAnimationFrame(step);
    }
    if (rafId) cancelAnimationFrame(rafId);
    rafId = requestAnimationFrame(step);
  }

  function syncPlotMode(){
    plotModeBtns.forEach(b => b.classList.toggle('active', b.dataset.plotmode === plotMode));
    if (volcControls) volcControls.style.display = (plotMode === 'volcano') ? 'flex' : 'none';
    if (volcPlayBtn){
      volcPlayBtn.innerHTML = playing ? '&#9646;&#9646; Pause' : '&#9654; Replay';
      volcPlayBtn.classList.toggle('active', playing);
    }
    if (volcLegend){
      const plotHasNonSig = plotGenes.some(g => ((g[9] || 0) & 128) !== 0);
      const plotHasSig = plotGenes.some(g => ((g[9] || 0) & 128) === 0);
      const isNonSigPlot = (plotHasNonSig && !plotHasSig);
      const isMixedPlot = (plotHasNonSig && plotHasSig);
      const naOmitNote = (volcOmittedNa > 0)
        ? `<span style="color:var(--muted)">(${volcOmittedNa.toLocaleString()} missing-padj omitted from volcano; shown in Scatter)</span>`
        : '';
      volcLegend.innerHTML = (plotMode === 'volcano')
        ? (isNonSigPlot
            ? '<span><i class="dot" style="background:#B91C1C"></i>Non-Sig Shift (crosses 0)</span>' +
              '<span><i class="dot" style="background:#D97706"></i>Non-Sig Shift (&ge; 2-Fold, finite padj &ge; 0.05)</span>' +
              '<span><i class="dot" style="background:#CBD5E1"></i>Unshifted background (sampled)</span>' +
              naOmitNote
            : (isMixedPlot
                ? '<span><i class="dot" style="background:#B91C1C"></i>Sign Flip (crosses 0)</span>' +
                  '<span><i class="dot" style="background:#D97706"></i>Non-Sig Shift (&ge; 2-Fold, finite padj &ge; 0.05)</span>' +
                  '<span><i class="dot" style="background:#2563EB"></i>Sub-threshold Sig Shift (&lt; 1 LFC)</span>' +
                  '<span><i class="dot" style="background:#CBD5E1"></i>Unshifted background (sampled)</span>' +
                  naOmitNote
                : '<span><i class="dot" style="background:#B91C1C"></i>Sign Flip (crosses 0)</span>' +
                  '<span><i class="dot" style="background:#D97706"></i>Sig Shift (&ge; 1 LFC / &ge; 2-Fold)</span>' +
                  '<span><i class="dot" style="background:#2563EB"></i>Sub-threshold Shift (&lt; 1 LFC)</span>' +
                  '<span><i class="dot" style="background:#CBD5E1"></i>Unshifted background (sampled)</span>' +
                  naOmitNote))
        : (isNonSigPlot
            ? '<span><i class="dot" style="background:#B91C1C"></i>Non-Sig Shift (sign flip)</span>' +
              '<span><i class="dot" style="background:#D97706"></i>Non-Sig Shift (&ge; 2-Fold)</span>'
            : (isMixedPlot
                ? '<span><i class="dot" style="background:#B91C1C"></i>Sign Flip (red quadrants)</span>' +
                  '<span><i class="dot" style="background:#D97706"></i>Non-Sig Shift (&ge; 2-Fold)</span>' +
                  '<span><i class="dot" style="background:#2563EB"></i>Sub-threshold Sig Shift (&lt; 1 LFC)</span>'
                : '<span><i class="dot" style="background:#B91C1C"></i>Sign Flip (red quadrants)</span>' +
                  '<span><i class="dot" style="background:#D97706"></i>Significant Shift (&ge; 1 LFC / &ge; 2-Fold)</span>' +
                  '<span><i class="dot" style="background:#2563EB"></i>Sub-threshold Shift (&lt; 1 LFC)</span>'));
    }
    if (plotMode === 'volcano'){
      if (volcSlider) volcSlider.value = String(Math.round(animT * 1000));
      drawVolcano(animT);
      if (playing) startAnim();
    } else {
      stopAnim();
      drawScatter();
    }
  }

  plotModeBtns.forEach(btn => {
    btn.addEventListener('click', () => {
      plotMode = btn.dataset.plotmode;
      if (plotMode === 'volcano' && !reduceMotion) playing = true;
      syncPlotMode();
    });
  });

  if (volcPlayBtn){
    volcPlayBtn.addEventListener('click', () => {
      if (playing) stopAnim();
      else startAnim();
    });
  }
  if (volcSlider){
    volcSlider.addEventListener('input', () => {
      stopAnim();
      animT = Number(volcSlider.value) / 1000;
      drawVolcano(animT);
    });
  }

  if (canvas){
    syncPlotMode();
    window.addEventListener('resize', () => {
      if (plotMode === 'volcano') drawVolcano(animT);
      else drawScatter();
    });
    canvas.addEventListener('mousemove', e => {
      const rect = canvas.getBoundingClientRect();
      const mx = e.clientX - rect.left, my = e.clientY - rect.top;
      let best = null, bestD = 12;
      for (const p of plottedPts){
        const d = Math.hypot(p.x - mx, p.y - my);
        if (d < bestD){ bestD = d; best = p; }
      }
      if (!best){ tip.style.display = 'none'; return; }
      const g = best.g;
      const gLabel = g[10] ? `${escHtml(g[10])} <span style="opacity:.75;font-weight:400">(${escHtml(g[0])})</span>` : escHtml(g[0]);
      const gDeltaStr = (g[5] === null || g[5] === undefined || Number.isNaN(g[5])) ? '-' : `${g[5] >= 0 ? '+' : ''}${fmtLfc(g[5])}`;
      tip.innerHTML = `<strong>${gLabel}</strong><br>
        Original LFC: <b>${fmtLfc(g[3])}</b> &rarr; Patched: <b>${fmtLfc(g[4])}</b><br>
        &Delta;LFC: <b>${gDeltaStr}</b> (${fmtNum(Math.pow(2, Math.abs(g[5] || 0)), 1)}&times;)<br>
        padj: ${fmtP(g[2])}${g[7]!==null ? ' | voom: ' + fmtNum(g[7], 2) : ''}`;
      tip.style.display = 'block';
      tip.style.left = Math.min(rect.width - 240, Math.max(8, mx + 12)) + 'px';
      tip.style.top = Math.max(8, my - 56) + 'px';
    });
    canvas.addEventListener('mouseleave', () => { tip.style.display = 'none'; });
  }

  // ---- 2. Interactive Shifted Genes Table ----
  const gBody = document.getElementById('genes-tbody');
  const gSearch = document.getElementById('gene-search');
  const gStatus = document.getElementById('gene-status');
  const gMoreBtn = document.getElementById('gene-more-btn');
  const dlGeneBtn = document.getElementById('dl-genes-csv');
  const hasD1 = (D.gene_data && (D.gene_data.n_sig_d1 || 0) > 0);
  const hasSigAny = (D.gene_data && (D.gene_data.total_shifted_genes || 0) > 0);
  const hasNonSigD1 = (D.gene_data && (D.gene_data.n_nonsig_d1 || 0) > 0);
  const nonsigEmbeddedTotal = genes.reduce((acc, g) => acc + (((g[9] || 0) & 128) ? 1 : 0), 0);
  const nonsigAllTotal = Number((D.gene_data && D.gene_data.n_nonsig_d1) || nonsigEmbeddedTotal);
  let gFilter = hasD1 ? 'd1' : (hasSigAny ? 'all' : (hasNonSigD1 ? 'nonsig' : 'all'));
  let gSortCol = 5; // |delta_lfc|
  let gSortDir = -1;
  let gLimit = 20;
  document.querySelectorAll('[data-gfilter]').forEach(b => b.classList.toggle('active', b.dataset.gfilter === gFilter));

  function impactBadges(fl, padj){
    if (isNullSample) return '<span class="tag t-ok">Unshifted (sample)</span>';
    if (fl & 128){
      if (padj === null || padj === undefined){
        return '<span class="tag t-shift" title="Missing/NA padj (excluded from DESeq2 FDR testing and excluded from GSEA ranking), yet shrunken LFC shifted &ge; 2-fold">Non-Significant Shift (NA padj)</span>';
      }
      return '<span class="tag t-shift" title="Finite padj &ge; 0.05 (not individually significant), yet shrunken LFC shifted &ge; 2-fold">Non-Significant Shift</span>';
    }
    const parts = [];
    if (fl & 1) parts.push('<span class="tag t-flip" title="Shrunken LFC changes sign between Original and Patched behaviour">Sign Flip</span>');
    else if (fl & 4) parts.push('<span class="tag t-shift">&ge;4&times; Same-Sign (&ge;2 LFC)</span>');
    else if (fl & 2) parts.push('<span class="tag t-shift">&ge;2&times; Same-Sign (&ge;1 LFC)</span>');
    if (fl & 32) parts.push(`<span class="tag t-flip" title="Passes |LFC| &ge; 1 in both runs but flips UP &harr; DOWN">${escHtml(featBadgePrefix)} Direction Inverted</span>`);
    else if (fl & 8) parts.push(`<span class="tag t-miss" title="Hidden under Original behaviour: passes |LFC| &ge; 1, padj &lt; 0.05 only after patching">${escHtml(featBadgePrefix)} (Gained after patching)</span>`);
    else if (fl & 16) parts.push(`<span class="tag t-spur" title="Inflated under Original behaviour: passes |LFC| &ge; 1 only before Cook&rsquo;s replacement">${escHtml(featBadgePrefix)} (Lost after patching)</span>`);
    if (!parts.length) parts.push('<span class="tag t-ok">Replaced / Mild</span>');
    return parts.join('');
  }

  function filteredGenes(){
    const q = (gSearch ? gSearch.value : '').trim().toLowerCase();
    return genes.filter(g => {
      const fl = g[9] || 0;
      const isNonSig = (fl & 128) !== 0;
      if (gFilter === 'nonsig') {
        if (!isNonSig) return false;
      } else {
        if (isNonSig) return false;
        if (gFilter === 'flip' && !(fl & 1)) return false;
        if (gFilter === 'd1' && !(fl & 2)) return false;
        if (gFilter === 'd2' && !(fl & 4)) return false;
        if (gFilter === 'deg' && !(fl & (8|16|32))) return false;
      }
      if (q && !(String(g[0]).toLowerCase().includes(q) || String(g[10] || '').toLowerCase().includes(q))) return false;
      return true;
    }).sort((a, b) => {
      if (gSortCol === 0) return gSortDir * String(a[10] || a[0]).localeCompare(String(b[10] || b[0]));
      if (gSortCol === 5) return gSortDir * (Math.abs(a[5]||0) - Math.abs(b[5]||0));
      const av = a[gSortCol] === null ? -Infinity : a[gSortCol];
      const bv = b[gSortCol] === null ? -Infinity : b[gSortCol];
      return gSortDir * (av - bv);
    });
  }

  function renderGenes(){
    if (!gBody) return;
    const rows = filteredGenes();
    const slice = rows.slice(0, gLimit);
    if (!slice.length){
      gBody.innerHTML = `<tr><td colspan="10" style="text-align:center;color:#767D8A;padding:18px">No matching ${escHtml(featPlural)} for current filter.</td></tr>`;
    } else {
      gBody.innerHTML = slice.map(g => {
        const foldErr = Math.pow(2, Math.abs(g[5] || 0));
        const gDeltaStr = (g[5] === null || g[5] === undefined || Number.isNaN(g[5])) ? '-' : `${g[5] >= 0 ? '+' : ''}${fmtLfc(g[5])}`;
        const geneCell = g[10]
          ? `<strong style="font-family:var(--sans)">${escHtml(g[10])}</strong><div style="font-size:.73rem;color:var(--muted);font-family:var(--mono)">${escHtml(g[0])}</div>`
          : `<code style="font-weight:600">${escHtml(g[0])}</code>`;
        return `<tr>
          <td class="col-gene">${geneCell}</td>
          <td class="num col-bm">${fmtNum(g[1], 1)}</td>
          <td class="num col-p">${fmtP(g[2])}</td>
          <td class="num col-num">${fmtLfc(g[3])}</td>
          <td class="num col-num"><strong>${fmtLfc(g[4])}</strong></td>
          <td class="num col-num" style="font-weight:700;color:${(g[9]&1)?'#B91C1C':((g[9]&2)?'#B45309':'#1D4ED8')}">${gDeltaStr}</td>
          <td class="num col-num">${foldErr >= 1000 ? '>1000&times;' : fmtNum(foldErr, 1) + '&times;'}</td>
          <td class="num col-num">${g[7]===null?'-':fmtNum(g[7], 2)}</td>
          <td class="num col-num">${g[8]===null?'-':fmtNum(g[8], 3)}</td>
          <td class="col-impact">${impactBadges(g[9]||0, g[2])}</td>
        </tr>`;
      }).join('');
    }
    const isNonSigCapped = (gFilter === 'nonsig' && nonsigAllTotal > nonsigEmbeddedTotal);
    if (gStatus){
      const extra = (D.gene_data && D.gene_data.is_null_sample)
        ? ` (clean null sample: 0 shifted ${featPlural})`
        : (isNonSigCapped ? ` (searching top ${nonsigEmbeddedTotal.toLocaleString()} embedded by |ΔLFC| of ${nonsigAllTotal.toLocaleString()} total; full table in archive)` : '');
      gStatus.textContent = `Showing ${slice.length.toLocaleString()} of ${rows.length.toLocaleString()} matching ${featPlural}${extra}`;
    }
    if (dlGeneBtn){
      if (isNonSigCapped){
        dlGeneBtn.textContent = `Export CSV (${rows.length.toLocaleString()} of ${nonsigAllTotal.toLocaleString()})`;
        dlGeneBtn.title = `Exports ${rows.length.toLocaleString()} matching rows from the top ${nonsigEmbeddedTotal.toLocaleString()} embedded non-significant shifts (of ${nonsigAllTotal.toLocaleString()} total in archive)`;
      } else {
        dlGeneBtn.textContent = 'Export CSV';
        dlGeneBtn.title = 'Export currently filtered rows as CSV';
      }
    }
    if (gMoreBtn){
      const rem = rows.length - gLimit;
      if (rem > 0){
        gMoreBtn.style.display = 'inline-block';
        gMoreBtn.textContent = `Show more (${Math.min(rem, 20)} more)`;
      } else {
        gMoreBtn.style.display = 'none';
        gMoreBtn.textContent = '';
      }
    }
  }

  document.querySelectorAll('[data-gfilter]').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('[data-gfilter]').forEach(b => b.classList.remove('active'));
      btn.classList.add('active');
      gFilter = btn.dataset.gfilter;
      gLimit = 20;
      renderGenes();
    });
  });
  if (gSearch) gSearch.addEventListener('input', () => { gLimit = 20; renderGenes(); });
  if (gMoreBtn) gMoreBtn.addEventListener('click', () => { gLimit += 20; renderGenes(); });
  document.querySelectorAll('#genes-table th.sortable').forEach(th => {
    th.addEventListener('click', () => {
      const col = Number(th.dataset.col);
      if (gSortCol === col) gSortDir *= -1;
      else { gSortCol = col; gSortDir = (col === 0 || col === 2) ? 1 : -1; }
      renderGenes();
    });
  });
  if (dlGeneBtn){
    dlGeneBtn.addEventListener('click', () => {
      const rows = filteredGenes().map(g => {
        const fl = g[9] || 0;
        const cutOut = (fl & 32) ? 'Direction inverted' : ((fl & 8) ? 'Gained after patching' : ((fl & 16) ? 'Lost after patching' : 'Unchanged'));
        return [
          g[0], g[10] || g[0], g[1], g[2], g[3], g[4], g[5], Math.pow(2, Math.abs(g[5]||0)).toFixed(3), g[6], g[7], g[8],
          isNullSample ? 'UNSHIFTED' : ((fl&1)?'SIGN_FLIP':((fl&2)?'SAME_SIGN_GE2X':'SHIFT')),
          cutOut
        ];
      });
      dlCSV(`${D.pmcid}_${featCsvSuffix}`,
        [featCsvCol,'symbol','baseMean','padj','original_lfc','patched_lfc','delta_lfc','fold_error','mle_lfc','voom_lfc','wilcoxon_auc','category','cutoff_outcome'],
        rows);
    });
  }
  renderGenes();

  // ---- 3. Interactive 6-DB Enrichment Explorer ----
  const pwBody = document.getElementById('pw-tbody');
  const pwThead = document.getElementById('pw-thead');
  const pwSearch = document.getElementById('pw-search');
  const pwStatus = document.getElementById('pw-status');
  const pwMoreBtn = document.getElementById('pw-more-btn');
  const pwDocs = D.pw_docs || {};
  let pwDb = 'all';
  let pwMethod = (D.enrichment && D.enrichment.mapped && (D.enrichment.total_fg_changed || 0) === 0 && (D.enrichment.total_ora_changed || 0) > 0) ? 'ora' : 'fg';
  let pwOutcome = 'all';
  let pwLimit = 20;
  document.querySelectorAll('[data-pwmethod]').forEach(b => b.classList.toggle('active', b.dataset.pwmethod === pwMethod));

  function outcomeLabel(st){
    if (st === 'both_flip' || st === 'dir_flip') return 'Direction Inverted';
    if (st === 'any_flip') return 'Sign Flip (1-Arm Sig)';
    if (st === 'fix_only') return 'Gained after patching';
    return 'Lost after patching';
  }

  function outcomeBadge(st){
    if (st === 'both_flip' || st === 'dir_flip') return '<span class="tag t-flip" title="Significant in both runs with opposite direction">Direction Inverted</span>';
    if (st === 'any_flip') return '<span class="tag t-flip" title="NES changes sign with one arm reaching padj &lt; 0.05">Sign Flip (1-Arm Sig)</span>';
    if (st === 'fix_only') return '<span class="tag t-miss" title="Significant (padj &lt; 0.05) only after patching">Gained after patching</span>';
    return '<span class="tag t-spur" title="Significant (padj &lt; 0.05) only before patching (Original behaviour)">Lost after patching</span>';
  }

  function fmtPathwayName(p){
    return escHtml(p).replace(/_/g, '_<wbr>');
  }

  function renderPathwayCell(p){
    const hasDoc = Boolean(pwDocs && pwDocs[p]);
    if (!hasDoc){
      return `<td class="col-pw"><code style="font-size:.79rem">${fmtPathwayName(p)}</code></td>`;
    }
    return `<td class="col-pw"><button type="button" class="pw-term" data-pw="${escHtml(p)}" aria-describedby="pw-doc-tip"><code>${fmtPathwayName(p)}</code><span class="pw-info-dot" aria-hidden="true">i</span></button></td>`;
  }

  function collectPathways(){
    if (!D.enrichment || !D.enrichment.mapped) return [];
    const q = (pwSearch ? pwSearch.value : '').trim().toLowerCase();
    const out = [];
    for (const [k, obj] of Object.entries(D.enrichment.dbs || {})){
      if (pwDb !== 'all' && pwDb !== k) continue;
      const rows = (obj[pwMethod] && obj[pwMethod].rows) ? obj[pwMethod].rows : [];
      for (const r of rows){
        const st = r.st || '';
        const pb = r.pb ?? 1;
        const pf = r.pf ?? 1;
        const anyFlipGained = (st === 'any_flip') && ((pf < 0.05 && pb >= 0.05) || (pf >= 0.05 && pb >= 0.05 && pf < pb));
        const anyFlipLost = (st === 'any_flip') && ((pb < 0.05 && pf >= 0.05) || (pb >= 0.05 && pf >= 0.05 && pb < pf));
        if (pwOutcome === 'fix_only' && !(st === 'fix_only' || anyFlipGained)) continue;
        if (pwOutcome === 'bug_only' && !(st === 'bug_only' || anyFlipLost)) continue;
        if (pwOutcome === 'flip' && !['both_flip','dir_flip','flip'].includes(st)) continue;
        if (q){
          const doc = pwDocs[r.p];
          const hay = (r.p + ' ' + (r.g || []).join(' ') + ' ' + (doc && doc.brief ? doc.brief : '') + ' ' + (doc && doc.source_id ? doc.source_id : '')).toLowerCase();
          if (!hay.includes(q)) continue;
        }
        out.push({dbKey: k, dbLabel: obj.label, ...r});
      }
    }
    if (pwMethod === 'fg'){
      out.sort((a,b) => Math.abs(b.dn ?? 0) - Math.abs(a.dn ?? 0));
    } else {
      out.sort((a,b) => Math.min(a.pb ?? 1, a.pf ?? 1) - Math.min(b.pb ?? 1, b.pf ?? 1));
    }
    return out;
  }

  function renderPathways(){
    if (!pwBody || !pwThead) return;
    if (pwMethod === 'fg'){
      pwThead.innerHTML = '<tr>' +
        '<th class="col-db">Database</th>' +
        '<th class="col-pw">Pathway <span style="font-weight:400;text-transform:none;letter-spacing:0;color:var(--muted)">(hover for MSigDB docs)</span></th>' +
        '<th class="col-out">Outcome</th>' +
        '<th class="num col-num">Orig<br>NES</th>' +
        '<th class="num col-num">Patched<br>NES</th>' +
        '<th class="num col-num">Delta<br>NES</th>' +
        '<th class="num col-p">Orig<br>padj</th>' +
        '<th class="num col-p">Patched<br>padj</th>' +
        '<th class="col-genes">Shifted<br>Members</th>' +
        '</tr>';
    } else {
      pwThead.innerHTML = '<tr>' +
        '<th class="col-db">Database</th>' +
        '<th class="col-pw">Pathway <span style="font-weight:400;text-transform:none;letter-spacing:0;color:var(--muted)">(hover for MSigDB docs)</span></th>' +
        '<th class="col-out">Outcome</th>' +
        '<th class="col-dir">Dir</th>' +
        '<th class="num col-ov">Orig<br>Overlap</th>' +
        '<th class="num col-ov">Patched<br>Overlap</th>' +
        '<th class="num col-p">Orig<br>padj</th>' +
        '<th class="num col-p">Patched<br>padj</th>' +
        '<th class="col-genes">Shifted<br>Members</th>' +
        '</tr>';
    }
    const rows = collectPathways();
    const slice = rows.slice(0, pwLimit);
    if (!slice.length){
      pwBody.innerHTML = '<tr><td colspan="9" style="text-align:center;color:#767D8A;padding:18px">No changed pathways for this database / method / filter.</td></tr>';
    } else if (pwMethod === 'fg'){
      pwBody.innerHTML = slice.map(r => {
        const chips = (r.g || []).map(gn => `<button type="button" class="gene-chip" data-jump-gene="${escHtml(gn)}">${escHtml(gn)}</button>`).join('');
        const dnStr = (r.dn === null || r.dn === undefined || Number.isNaN(r.dn)) ? '-' : `${r.dn >= 0 ? '+' : ''}${fmtNum(r.dn, 2)}`;
        return `<tr>
          <td class="col-db"><strong>${escHtml(r.dbLabel)}</strong></td>
          ${renderPathwayCell(r.p)}
          <td class="col-out">${outcomeBadge(r.st)}</td>
          <td class="num col-num">${fmtNum(r.nb, 2)}</td>
          <td class="num col-num"><strong>${fmtNum(r.nf, 2)}</strong></td>
          <td class="num col-num" style="font-weight:700">${dnStr}</td>
          <td class="num col-p">${fmtP(r.pb)}</td>
          <td class="num col-p">${fmtP(r.pf)}</td>
          <td class="col-genes">${chips || '<span style="color:#767D8A">-</span>'}</td>
        </tr>`;
      }).join('');
    } else {
      pwBody.innerHTML = slice.map(r => {
        const chips = (r.g || []).map(gn => `<button type="button" class="gene-chip" data-jump-gene="${escHtml(gn)}">${escHtml(gn)}</button>`).join('');
        return `<tr>
          <td class="col-db"><strong>${escHtml(r.dbLabel)}</strong></td>
          ${renderPathwayCell(r.p)}
          <td class="col-out">${outcomeBadge(r.st)}</td>
          <td class="col-dir"><span class="tag">${escHtml(r.dir)}</span></td>
          <td class="num col-ov">${r.ovb}/${r.sz}</td>
          <td class="num col-ov"><strong>${r.ovf}/${r.sz}</strong></td>
          <td class="num col-p">${fmtP(r.pb)}</td>
          <td class="num col-p">${fmtP(r.pf)}</td>
          <td class="col-genes">${chips || '<span style="color:#767D8A">-</span>'}</td>
        </tr>`;
      }).join('');
    }
    if (pwStatus) pwStatus.textContent = `Showing ${slice.length.toLocaleString()} of ${rows.length.toLocaleString()} changed pathways`;
    if (pwMoreBtn){
      const rem = rows.length - pwLimit;
      if (rem > 0){
        pwMoreBtn.style.display = 'inline-block';
        pwMoreBtn.textContent = `Show more (${Math.min(rem, 20)} more)`;
      } else {
        pwMoreBtn.style.display = 'none';
        pwMoreBtn.textContent = '';
      }
    }
  }

  // Official MSigDB pathway hover/focus/click popover (viewport-clamped, never clipped by overflow)
  const pwPop = document.getElementById('pw-doc-tip');
  let activePwBtn = null;
  let pinnedPwBtn = null;
  let hidePwTimer = null;

  function positionPwPop(anchor){
    if (!pwPop || !anchor) return;
    const rect = anchor.getBoundingClientRect();
    const vw = window.innerWidth, vh = window.innerHeight;
    const popW = Math.min(440, vw - 24);
    pwPop.style.width = popW + 'px';
    const popH = pwPop.offsetHeight || 190;
    let left = rect.left;
    if (left + popW > vw - 12) left = vw - popW - 12;
    if (left < 12) left = 12;
    let top = rect.bottom + 8;
    if (top + popH > vh - 12 && rect.top - popH - 8 >= 12){
      top = rect.top - popH - 8;
    } else if (top + popH > vh - 12){
      top = Math.max(12, vh - popH - 12);
    }
    pwPop.style.left = Math.round(left) + 'px';
    pwPop.style.top = Math.round(top) + 'px';
  }

  function closePwPop(force){
    if (!pwPop) return;
    if (!force && pinnedPwBtn) return;
    if (hidePwTimer){ clearTimeout(hidePwTimer); hidePwTimer = null; }
    if (activePwBtn) activePwBtn.classList.remove('is-open');
    if (pinnedPwBtn) pinnedPwBtn.classList.remove('is-open');
    activePwBtn = null;
    pinnedPwBtn = null;
    pwPop.classList.remove('open');
    pwPop.setAttribute('aria-hidden', 'true');
  }

  function openPwPop(btn, pin){
    if (!pwPop || !btn) return;
    const pwId = btn.dataset.pw;
    const doc = pwDocs[pwId];
    if (!doc) return;
    if (hidePwTimer){ clearTimeout(hidePwTimer); hidePwTimer = null; }
    if (activePwBtn && activePwBtn !== btn) activePwBtn.classList.remove('is-open');
    activePwBtn = btn;
    if (pin) pinnedPwBtn = btn;
    btn.classList.add('is-open');

    const brief = (doc.brief || '').trim();
    const full = (doc.full || '').trim();
    const showFull = Boolean(full && full.toLowerCase() !== brief.toLowerCase());
    const collChip = doc.collection ? `<span class="pw-pop-chip">${escHtml(doc.collection)}</span>` : '';
    const srcChip = doc.source_id ? `<span class="pw-pop-chip src">${escHtml(doc.source_id)}</span>` : '';
    const provText = doc.provenance ? `Source: ${escHtml(doc.provenance)}` : 'Source: MSigDB v2026.1.Hs';
    let linkLbl = 'Official docs &nearr;';
    if (doc.url){
      if (doc.url.includes('geneontology.org')) linkLbl = 'Gene Ontology &nearr;';
      else if (doc.url.includes('reactome.org')) linkLbl = 'Reactome &nearr;';
      else if (doc.url.includes('wikipathways.org')) linkLbl = 'WikiPathways &nearr;';
      else if (doc.url.includes('kegg.jp') || doc.url.includes('genome.jp')) linkLbl = 'KEGG &nearr;';
      else if (doc.url.includes('gsea-msigdb.org')) linkLbl = 'MSigDB &nearr;';
    }
    const linkHtml = doc.url ? `<a href="${escHtml(doc.url)}" target="_blank" rel="noopener">${linkLbl}</a>` : '';
    pwPop.innerHTML =
      `<div class="pw-pop-head"><div class="pw-pop-title">${escHtml(pwId)}</div><button type="button" class="pw-pop-close" aria-label="Close pathway documentation">&times;</button></div>` +
      `<div class="pw-pop-meta">${collChip}${srcChip}</div>` +
      (brief ? `<p class="pw-pop-brief">${escHtml(brief)}</p>` : '') +
      (showFull ? `<div class="pw-pop-full">${escHtml(full)}</div>` : '') +
      `<div class="pw-pop-foot"><span>${provText}</span>${linkHtml}</div>`;
    pwPop.classList.add('open');
    pwPop.setAttribute('aria-hidden', 'false');
    positionPwPop(btn);
  }

  function scheduleClosePwPop(){
    if (pinnedPwBtn) return;
    if (hidePwTimer) clearTimeout(hidePwTimer);
    hidePwTimer = setTimeout(() => closePwPop(false), 180);
  }

  if (pwBody && pwPop){
    pwBody.addEventListener('mouseover', e => {
      const btn = e.target.closest('.pw-term');
      if (!btn || pinnedPwBtn) return;
      openPwPop(btn, false);
    });
    pwBody.addEventListener('mouseout', e => {
      const btn = e.target.closest('.pw-term');
      if (!btn || pinnedPwBtn) return;
      if (e.relatedTarget && (btn.contains(e.relatedTarget) || pwPop.contains(e.relatedTarget))) return;
      scheduleClosePwPop();
    });
    pwBody.addEventListener('focusin', e => {
      const btn = e.target.closest('.pw-term');
      if (!btn) return;
      openPwPop(btn, false);
    });
    pwBody.addEventListener('focusout', e => {
      const btn = e.target.closest('.pw-term');
      if (!btn || pinnedPwBtn) return;
      if (e.relatedTarget && pwPop.contains(e.relatedTarget)) return;
      scheduleClosePwPop();
    });
    pwBody.addEventListener('click', e => {
      const btn = e.target.closest('.pw-term');
      if (!btn) return;
      e.preventDefault();
      if (pinnedPwBtn === btn) closePwPop(true);
      else openPwPop(btn, true);
    });
    pwPop.addEventListener('mouseenter', () => {
      if (hidePwTimer){ clearTimeout(hidePwTimer); hidePwTimer = null; }
    });
    pwPop.addEventListener('mouseleave', () => {
      if (!pinnedPwBtn) scheduleClosePwPop();
    });
    pwPop.addEventListener('click', e => {
      if (e.target.closest('.pw-pop-close')) closePwPop(true);
    });
    document.addEventListener('click', e => {
      if (!pinnedPwBtn) return;
      if (e.target.closest('.pw-term') || pwPop.contains(e.target)) return;
      closePwPop(true);
    });
    document.addEventListener('keydown', e => {
      if (e.key === 'Escape') closePwPop(true);
    });
    window.addEventListener('scroll', () => {
      if (activePwBtn && pwPop.classList.contains('open')) positionPwPop(activePwBtn);
    }, { passive: true });
    window.addEventListener('resize', () => {
      if (activePwBtn && pwPop.classList.contains('open')) positionPwPop(activePwBtn);
    });
  }

  document.querySelectorAll('[data-pwdb]').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('[data-pwdb]').forEach(b => b.classList.remove('active'));
      btn.classList.add('active');
      pwDb = btn.dataset.pwdb; pwLimit = 20; renderPathways();
    });
  });
  document.querySelectorAll('[data-pwmethod]').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('[data-pwmethod]').forEach(b => b.classList.remove('active'));
      btn.classList.add('active');
      pwMethod = btn.dataset.pwmethod; pwLimit = 20; renderPathways();
    });
  });
  document.querySelectorAll('[data-pwout]').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('[data-pwout]').forEach(b => b.classList.remove('active'));
      btn.classList.add('active');
      pwOutcome = btn.dataset.pwout; pwLimit = 20; renderPathways();
    });
  });
  if (pwSearch) pwSearch.addEventListener('input', () => { pwLimit = 20; renderPathways(); });
  if (pwMoreBtn) pwMoreBtn.addEventListener('click', () => { pwLimit += 20; renderPathways(); });

  const dlPwBtn = document.getElementById('dl-pw-csv');
  if (dlPwBtn){
    dlPwBtn.addEventListener('click', () => {
      const rows = collectPathways();
      if (pwMethod === 'fg'){
        dlCSV(`${D.pmcid}_changed_pathways_fgsea.csv`,
          ['database','pathway','outcome','nes_original','nes_patched','delta_nes','padj_original','padj_patched','size','shifted_pathway_members'],
          rows.map(r => [r.dbLabel, r.p, outcomeLabel(r.st), r.nb, r.nf, r.dn, r.pb, r.pf, r.sz, (r.g||[]).join(';')]));
      } else {
        dlCSV(`${D.pmcid}_changed_pathways_ora.csv`,
          ['database','pathway','direction','outcome','overlap_original','overlap_patched','size','padj_original','padj_patched','deg_diff_genes'],
          rows.map(r => [r.dbLabel, r.p, r.dir, outcomeLabel(r.st), r.ovb, r.ovf, r.sz, r.pb, r.pf, (r.g||[]).join(';')]));
      }
    });
  }

  // Click gene pill inside pathway table -> jump up to Genes section & filter!
  document.addEventListener('click', e => {
    const btn = e.target.closest('[data-jump-gene]');
    if (!btn || !gSearch) return;
    gFilter = (!hasSigAny && hasNonSigD1) ? 'nonsig' : 'all';
    document.querySelectorAll('[data-gfilter]').forEach(b => b.classList.toggle('active', b.dataset.gfilter === gFilter));
    gSearch.value = btn.dataset.jumpGene;
    gLimit = 20;
    renderGenes();
    const sec = document.getElementById('genes-section');
    if (sec) sec.scrollIntoView({behavior: 'smooth', block: 'start'});
  });

  renderPathways();
  // Smart return to Paper Lookup (preserves search/filter/scroll when coming from /deseq2/compendium)
  document.querySelectorAll('[data-smart-return]').forEach(el => {
    el.addEventListener('click', e => {
      try {
        const ref = document.referrer || '';
        const sameOrigin = ref && new URL(ref).origin === window.location.origin;
        const fromHub = sameOrigin && (ref.indexOf('/deseq2/compendium') !== -1 || ref.indexOf('DESeq2_MetaAnalysis_Compendium') !== -1);
        if (fromHub && window.history.length > 1) {
          e.preventDefault();
          window.history.back();
        }
      } catch (_err) {}
    });
  });

  // Reading progress bar
  const progEl = document.getElementById('progress-bar');
  if (progEl) {
    const onScroll = () => {
      const h = document.documentElement;
      const max = Math.max(1, h.scrollHeight - h.clientHeight);
      progEl.style.width = Math.min(100, (window.scrollY / max) * 100).toFixed(2) + '%';
    };
    window.addEventListener('scroll', onScroll, { passive: true });
    onScroll();
  }
})();
"""


def render_paper_html(payload: dict[str, Any], nav_mode: str = "wiki") -> str:
    pm = payload["pmcid"]
    st = payload["final_status"]
    st_label, st_cls = STATUS_META.get(st, (st, "b-note"))
    gd = payload.get("gene_data") or {}
    enr = payload.get("enrichment")
    comps = payload.get("comparators") or []

    # Navigation paths differ slightly between wiki/papers/ (depth 2) and whetstone /deseq2/papers/ (depth 1)
    has_portable = bool(payload.get("has_portable_script"))
    bid = BUNDLE_ID_ALIASES.get(pm, pm)
    if nav_mode == "whetstone":
        href_explainer = "../compendium.html"
        href_checker = "../compendium.html#lookup"
        href_repro = "https://doi.org/10.5281/zenodo.24589134"
        head_extra = (
            '<link rel="icon" href="/favicon.svg" type="image/svg+xml">\n'
            '<style>\n'
            '  @font-face { font-family: "Inter"; src: url("/fonts/InterVariable.woff2") format("woff2"); font-weight: 100 900; font-style: normal; font-display: swap; }\n'
            '  @font-face { font-family: "Inter"; src: url("/fonts/InterVariable-Italic.woff2") format("woff2"); font-weight: 100 900; font-style: italic; font-display: swap; }\n'
            '  @font-face { font-family: "IBM Plex Mono"; src: url("/fonts/IBMPlexMono-Regular.woff2") format("woff2"); font-weight: 400; font-style: normal; font-display: swap; }\n'
            '  @font-face { font-family: "IBM Plex Mono"; src: url("/fonts/IBMPlexMono-Medium.woff2") format("woff2"); font-weight: 500; font-style: normal; font-display: swap; }\n'
            '</style>'
        )
        brand_html = '<a class="brand" href="../compendium.html">Whetstone<span class="brand-dot">.</span><span class="brand-sub">DESeq2 Shift Audit</span></a>'
        nav_html = (
            f'<a href="{esc(href_checker)}" data-smart-return="1">&larr; Compendium</a>'
            f'<a href="../meta-analysis.html">Full Article</a>'
            f'<a href="../compendium.html#rerun">Rerun Check</a>'
            f'<a href="../">Part 1</a>'
            f'<a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub (Replays) &nearr;</a>'
            f'<a href="https://doi.org/10.5281/zenodo.24589134" target="_blank" rel="noopener">Zenodo &nearr;</a>'
        )
    else:
        href_explainer = "../../DESeq2_MetaAnalysis_Compendium.html"
        href_checker = "../../DESeq2_MetaAnalysis_Compendium.html#lookup"
        href_index = "../../DESeq2_MetaAnalysis_Compendium.html"
        href_repro = f"../../reviewer_replays/replays/{pm}/replay_{pm}.R" if has_portable else f"../../corrected_tables/{bid}_deseq2_corrected.tsv.gz"
        head_extra = ""
        brand_html = '<a class="brand" href="../../DESeq2_MetaAnalysis_Compendium.html">Whetstone<span class="brand-dot">.</span><span class="brand-sub">DESeq2 Shift Audit</span></a>'
        nav_html = (
            f'<a href="{esc(href_checker)}" data-smart-return="1">&larr; Compendium</a>'
            f'<a href="../../DESeq2_MetaAnalysis_Compendium.html#rerun">Rerun Check</a>'
            f'<a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub (Replays) &nearr;</a>'
        )

    is_nearmiss = (st == "REPLAYED_NEARMISS")
    is_methods = (st == "METHODS_DIAGNOSTIC_BENCHMARK")
    is_ran_unshrunk_export = (pm == "PMC9305039")
    sim_cond_text = "if shrunken estimates were used in the reported table" if is_ran_unshrunk_export else "if lfcShrink() had been run"
    sim_cond_html = "if shrunken estimates were used in the reported table" if is_ran_unshrunk_export else "if <code>lfcShrink()</code> had been run"
    sim_pill_prefix = "Simulated: " if is_nearmiss else ""
    sim_full_prefix = f"Simulated ({sim_cond_text}): " if is_nearmiss else ""
    sim_kpi_kicker = f'<span class="sim-kicker">Simulated ({sim_cond_text}):</span>' if is_nearmiss else ""

    n_tested = gd.get("n_genes_tested") or payload.get("n_genes_tested")
    n_rep = gd.get("n_replaced") if gd.get("has_gene_table") else payload.get("n_replaced")
    n_flips = gd.get("n_sig_flips") if gd.get("has_gene_table") else payload.get("n_sig_flips")
    n_d1 = gd.get("n_sig_d1") if gd.get("has_gene_table") else payload.get("n_sig_delta_ge_1")
    n_d1_same = gd.get("n_sig_d1_same")
    n_nonsig_d1 = int(gd.get("n_nonsig_d1") or 0)
    n_nonsig_d1_finite = int(gd.get("n_nonsig_d1_finite") or 0)
    n_nonsig_d1_na = int(gd.get("n_nonsig_d1_na") or 0)
    n_any_shift_sig = int(gd.get("n_any_shift_sig") or 0)
    n_any_shift_nonsig = int(gd.get("n_any_shift_nonsig") if gd.get("n_any_shift_nonsig") is not None else n_nonsig_d1)
    max_d = gd.get("max_abs_delta_sig") if gd.get("has_gene_table") else payload.get("max_abs_delta_sig")
    max_d_all = gd.get("max_abs_delta_all") or 0.0
    is_enr_mapped = bool(enr and enr.get("mapped"))

    def clean_authored_dashes(s: Any) -> str:
        return ("" if s is None else str(s)).replace(" — ", ": ").replace("—", "-")

    # Verified feature/assay type & shifted share of significant findings (d1 / nsig)
    fa = payload.get("feature_audit") or {}
    feat_type = fa.get("feature_type") or ("Methods / QC benchmark" if is_methods else "RNA-seq (genes)")
    feat_noun = fa.get("feature_noun") or "genes"
    is_gene_rnaseq = bool(fa.get("is_gene_rnaseq", True))
    feat_evidence = fa.get("evidence_note") or ""
    fnm = get_feature_noun_meta(feat_noun)
    nsig_val = fa.get("nsig") if fa.get("nsig") is not None else gd.get("n_sig05")
    d1_for_ratio = fa.get("d1") if fa.get("d1") is not None else n_d1

    ratio_str = ""
    if nsig_val is not None and int(nsig_val) > 0 and d1_for_ratio is not None:
        raw_pct = Decimal(int(d1_for_ratio)) * Decimal(100) / Decimal(int(nsig_val))
        if int(d1_for_ratio) > 0 and raw_pct < Decimal("0.01"):
            pct_fmt = "<0.01%"
        elif int(d1_for_ratio) > 0 and raw_pct < Decimal("0.1"):
            pct_fmt = f"{raw_pct.quantize(Decimal('0.01'), rounding=ROUND_HALF_UP)}%"
        else:
            pct_fmt = f"{raw_pct.quantize(Decimal('0.1'), rounding=ROUND_HALF_UP)}%"
        ratio_str = f"{pct_fmt} of {int(nsig_val):,} sig. {feat_noun}"
    elif nsig_val is not None and int(nsig_val) == 0:
        ratio_str = f"0 sig. {feat_noun} (padj < 0.05)"

    feat_badge_cls = "b-feat-gene" if is_gene_rnaseq else "b-feat-non"
    feat_badge_title = f"Classification evidence: {feat_evidence}" if feat_evidence else f"Assay / feature type: {feat_type}"
    feat_badge_html = f'<span class="badge {feat_badge_cls}" title="{esc(feat_badge_title)}">{esc(feat_type)}</span>'

    # Calm objective count-band status pill (zero subjective tier labels, zero "Protected Control")
    has_fg_changes = bool(is_enr_mapped and (enr.get("total_fg_changed") or 0) > 0)
    if is_nearmiss:
        calm_st_cls, calm_st_lbl = "b-ok", "Unaffected Control (Published Safe)"
    elif is_methods:
        calm_st_cls, calm_st_lbl = "b-note", "Methods Benchmark"
    elif (n_d1 or 0) >= 10:
        calm_st_cls, calm_st_lbl = "b-flip", ">=10 Shifted Sig. Features"
    elif (n_d1 or 0) >= 1:
        calm_st_cls, calm_st_lbl = "b-shift", "1-9 Shifted Sig. Features"
    elif n_nonsig_d1 > 0:
        calm_st_cls = "b-shift"
        calm_st_lbl = "0 Large Sig. Shifts (Non-Sig Shifts)"
    else:
        calm_st_cls, calm_st_lbl = "b-ok", "0 Large Shifted Sig. Features"

    def fmti(v: Any) -> str:
        return "-" if v is None else f"{int(v):,}"

    def fmtf(v: Any, d: int = 2) -> str:
        return "-" if v is None else f"{float(v):,.{d}f}"

    same_pct = f"{100.0 * n_d1_same / n_d1:.0f}% same-sign" if (n_d1 and n_d1_same is not None) else ""
    drv_lbl = "shift" if n_nonsig_d1 == 1 else "shifts"
    if ratio_str and same_pct:
        d1_sub_html = f"<strong>{esc(ratio_str)}</strong><br>{esc(same_pct)}"
    elif ratio_str:
        if n_nonsig_d1 > 0 and not (n_d1 or 0):
            d1_sub_html = f"{esc(ratio_str)}<br>{n_nonsig_d1:,} non-sig &ge;2x {drv_lbl}"
        else:
            d1_sub_html = f"<strong>{esc(ratio_str)}</strong>"
    elif same_pct:
        d1_sub_html = esc(same_pct)
    elif n_nonsig_d1 > 0:
        d1_sub_html = f"{n_nonsig_d1:,} non-sig &ge;2x {drv_lbl}"
    else:
        d1_sub_html = "padj &lt; 0.05, |dLFC| &ge; 1"

    deg_info = (enr.get("deg") or {}) if (enr and enr.get("mapped")) else {}
    hid_deg_raw = deg_info.get("fix_only") if (enr and enr.get("mapped")) else gd.get("deg_fix_only")
    orig_deg_raw = deg_info.get("bug_only") if (enr and enr.get("mapped")) else gd.get("deg_bug_only")
    hid_deg_val = fmti(hid_deg_raw)
    orig_deg_val = fmti(orig_deg_raw)
    fg_total_str = f"{enr.get('total_fg_changed', 0):,}" if (enr and enr.get("mapped")) else "-"
    ora_total_str = f"{enr.get('total_ora_changed', 0):,}" if (enr and enr.get("mapped")) else "-"

    # Plain-English "What Changed in This Study" callout box
    cites = payload.get("citations") or {}
    cite_n = cites.get("cited_by_count")
    oa_id = cites.get("openalex_id") or ""
    cite_badge_html = ""
    if cite_n is not None:
        oa_url = f"https://openalex.org/works?filter=cites:{oa_id}" if oa_id else "#"
        cite_badge_html = f'<a class="badge" href="{esc(oa_url)}" target="_blank" rel="noopener" style="text-decoration:none;background:#EFF6FF;color:#1D4ED8;border-color:#BFDBFE">Cited {int(cite_n):,}&times; (OpenAlex) &nearr;</a>'

    top_gene_note = ""
    if gd.get("genes"):
        # Pick top sig shifted feature, else top non-sig driver
        g0 = next((g for g in gd["genes"] if not ((g[9] or 0) & 128)), None)
        is_ns_top = False
        if g0 is None and not gd.get("is_null_sample"):
            g0 = gd["genes"][0]
            is_ns_top = True
        if g0 is not None and not gd.get("is_null_sample"):
            g_name = g0[10] or g0[0]
            ns_lbl = "non-significant " if is_ns_top else "significant "
            top_gene_note = (
                f"Largest {ns_lbl}shift: "
                f"<code>{esc(g_name)}</code> moves from <strong>{g0[3]:+.3g}</strong> (Original) to "
                f"<strong>{g0[4]:+.3g}</strong> (Patched) log2FC."
            )

    top_pw_note = ""
    if enr and enr.get("mapped"):
        best_pw = None
        for kdb, dblbl in DB_ORDER:
            for r in ((enr.get("dbs") or {}).get(kdb) or {}).get("fg", {}).get("rows", [])[:3]:
                if r.get("dn") is None or r.get("nb") is None or r.get("nf") is None:
                    continue
                if best_pw is None or abs(r["dn"]) > abs(best_pw[1]["dn"]):
                    best_pw = (dblbl, r)
        if best_pw:
            dblbl, pr = best_pw
            pb_s = "0 at stored precision" if pr.get("pb") == 0 else (f"{pr['pb']:.3g}" if pr.get("pb") is not None else "-")
            pf_s = "0 at stored precision" if pr.get("pf") == 0 else (f"{pr['pf']:.3g}" if pr.get("pf") is not None else "-")
            top_pw_note = (
                f" Example ranked pathway shift ({esc(dblbl)}): <code>{esc(pr['p'])}</code> "
                f"(Original NES {pr['nb']:+.2f}, padj={pb_s} &rarr; Patched NES {pr['nf']:+.2f}, padj={pf_s})."
            )

    summary_parts = []
    if (n_d1 or 0) > 0:
        ratio_clause = "; ".join(x for x in [ratio_str, same_pct] if x) or "padj < 0.05"
        if is_gene_rnaseq:
            summary_parts.append(
                f"<strong>{fmti(n_d1)}</strong> significant {esc(feat_noun)} shifted &ge;2-fold ({esc(ratio_clause)}), "
                f"with <strong>{hid_deg_val}</strong> hidden DEGs (gained after patching) vs. <strong>{orig_deg_val}</strong> DEGs lost after patching."
            )
        else:
            summary_parts.append(
                f"<strong>{fmti(n_d1)}</strong> significant {esc(feat_noun)} shifted &ge;2-fold ({esc(ratio_clause)}), "
                f"with <strong>{hid_deg_val}</strong> {esc(feat_noun)} gained after patching vs. <strong>{orig_deg_val}</strong> lost after patching at the standardized <code>|LFC| &ge; 1</code> cutoff."
            )
    elif n_nonsig_d1 > 0:
        n_any_ns = n_any_shift_nonsig
        small_sig_clause = (
            f" ({n_any_shift_sig:,} smaller &lt;2-fold significant {'shift' if n_any_shift_sig == 1 else 'shifts'})"
            if n_any_shift_sig > 0 else ""
        )
        if has_fg_changes and n_nonsig_d1_finite > 0 and n_nonsig_d1_na == 0:
            summary_parts.append(
                f"<strong>0</strong> significant (<code>padj &lt; 0.05</code>) {esc(feat_noun)} shifted &ge;2-fold{small_sig_clause}, while "
                f"<strong>{n_any_ns:,}</strong> non-significant Cook-replaced {esc(feat_noun)} shifted "
                f"(including <strong>{n_nonsig_d1_finite:,}</strong> finite-<code>padj</code> &ge;2-fold {'shift' if n_nonsig_d1_finite == 1 else 'shifts'}; mapped finite-<code>padj</code> genes enter ranked GSEA)."
            )
        elif has_fg_changes and n_nonsig_d1_finite > 0:
            summary_parts.append(
                f"<strong>0</strong> significant (<code>padj &lt; 0.05</code>) {esc(feat_noun)} shifted &ge;2-fold{small_sig_clause}, while "
                f"<strong>{n_any_ns:,}</strong> non-significant (<code>padj &ge; 0.05</code> or NA) Cook-replaced {esc(feat_noun)} shifted "
                f"(including <strong>{n_nonsig_d1:,}</strong> &ge;2-fold: <strong>{n_nonsig_d1_finite:,}</strong> finite-<code>padj</code>, where mapped genes enter ranked GSEA, and <strong>{n_nonsig_d1_na:,}</strong> missing-<code>padj</code> excluded from GSEA)."
            )
        else:
            summary_parts.append(
                f"<strong>0</strong> significant (<code>padj &lt; 0.05</code>) {esc(feat_noun)} shifted &ge;2-fold{small_sig_clause}, while "
                f"<strong>{n_any_ns:,}</strong> non-significant (<code>padj &ge; 0.05</code> or NA) Cook-replaced {esc(feat_noun)} shifted "
                f"(including <strong>{n_nonsig_d1:,}</strong> &ge;2-fold) across the full feature table."
            )
    else:
        summary_parts.append(f"Zero large (<code>&ge;2-fold</code>) Cook-replaced shifts occurred across {esc(feat_noun)} in this contrast.")
    if enr and enr.get("mapped"):
        summary_parts.append(
            f"Enrichment changes across 6 MSigDB collections: <strong>{fg_total_str}</strong> ranked GSEA calls and <strong>{ora_total_str}</strong> deterministic ORA calls."
        )
    if top_gene_note:
        summary_parts.append(top_gene_note)
    if top_pw_note:
        summary_parts.append(top_pw_note)
    what_changed_html = " ".join(summary_parts)

    # Downstream Citation Provenance section
    cit_section_html = ""
    if cite_n is not None:
        oa_all_url = f"https://openalex.org/works?filter=cites:{oa_id}" if oa_id else ""
        top_citers = cites.get("top_citing_works") or []
        cit_rows = ""
        if top_citers:
            trs = []
            for cw in top_citers:
                cdoi = cw.get("doi") or ""
                ctitle = esc((cw.get("title") or "Untitled")[:120])
                tlink = f'<a href="https://doi.org/{esc(cdoi)}" target="_blank" rel="noopener">{ctitle}</a>' if cdoi else ctitle
                trs.append(
                    f"<tr><td>{tlink}</td>"
                    f"<td>{esc(cw.get('journal') or '-')}</td>"
                    f"<td class='num'>{esc(cw.get('year') or '-')}</td>"
                    f"<td class='num'><strong>{int(cw.get('cited_by_count') or 0):,}</strong></td></tr>"
                )
            cit_rows = (
                '<div class="tbl-wrap" style="margin-top:10px"><table>'
                '<thead><tr><th>Top Downstream Citing Paper</th><th>Journal</th><th class="num">Year</th><th class="num">2nd-Order Cites</th></tr></thead>'
                f'<tbody>{"".join(trs)}</tbody></table></div>'
            )
        browse_btn = (
            f' &middot; <a href="{esc(oa_all_url)}" target="_blank" rel="noopener" style="font-weight:600">Browse all {int(cite_n):,} downstream citing papers on OpenAlex &nearr;</a>'
            if oa_all_url else ""
        )
        cit_section_html = f"""
  <h2 id="citations-section">Downstream Citation Provenance <small>OpenAlex snapshot (6 December 2026)</small></h2>
  <p style="font-size:.88rem;color:var(--soft);margin:4px 0 8px">
    This paper has been cited <strong>{int(cite_n):,}</strong> {'time' if int(cite_n)==1 else 'times'} downstream.{browse_btn}
  </p>
  {cit_rows}"""

    # Build 6-DB scorecard HTML
    enr_section_html = ""
    if enr and enr.get("mapped"):
        deg = enr.get("deg") or {}
        score_rows = []
        for k, label in DB_ORDER:
            db = (enr.get("dbs") or {}).get(k) or {}
            fg = db.get("fg") or {}
            ora = db.get("ora") or {}
            score_rows.append(
                f"<tr><td><strong>{esc(label)}</strong></td>"
                f"<td class='num'>{fg.get('nt',0):,}</td>"
                f"<td class='num'><strong>{fg.get('chg',0):,}</strong></td>"
                f"<td class='num' style='color:#0F766E;font-weight:600'>{fg.get('fo',0):,}</td>"
                f"<td class='num' style='color:#B45309;font-weight:600'>{fg.get('bo',0):,}</td>"
                f"<td class='num' style='color:#B91C1C'>{fg.get('fb',0):,}</td>"
                f"<td class='num'>{ora.get('chg',0):,}</td>"
                f"<td class='num' style='color:#B91C1C'>{ora.get('flips',0):,}</td></tr>"
            )
        fo_n = int(deg.get('fix_only', 0) or 0)
        bo_n = int(deg.get('bug_only', 0) or 0)
        fl_n = int(deg.get('flips', 0) or 0)
        ch_n = int(deg.get('changed', 0) or 0)
        init_is_ora = ((enr.get('total_fg_changed') or 0) == 0 and (enr.get('total_ora_changed') or 0) > 0)
        enr_section_html = f"""
        <div class="design-box">
          <strong>DEG Cutoff Impact (<code>padj &lt; 0.05 &amp; |LFC| &ge; 1</code>, {esc(enr.get('species',''))}, {fmti(enr.get('n_mapped_genes'))} mapped genes):</strong>
          <strong>{fmti(ch_n)}</strong> {'DEG' if ch_n == 1 else 'DEGs'} changed:
          <span style="color:#0F766E"><strong>{fmti(fo_n)}</strong> hidden {'DEG' if fo_n == 1 else 'DEGs'} (gained after patching)</span>,
          <span style="color:#B45309"><strong>{fmti(bo_n)}</strong> {'DEG' if bo_n == 1 else 'DEGs'} lost after patching</span>, and
          <span style="color:#B91C1C"><strong>{fmti(fl_n)}</strong> direct UP &harr; DOWN {'inversion' if fl_n == 1 else 'inversions'}</span>
          <span style="color:var(--soft)">(directional arm changes incl. inversions: {fmti(deg.get('up_fix_only', 0))} UP / {fmti(deg.get('dn_fix_only', 0))} DOWN gained after patching vs. {fmti(deg.get('up_bug_only', 0))} UP / {fmti(deg.get('dn_bug_only', 0))} DOWN lost after patching)</span>.
        </div>
        <div class="tbl-wrap" style="margin-bottom:16px">
          <table>
            <thead><tr>
              <th>Database</th><th class="num">Tested</th>
              <th class="num">fgsea Changed</th><th class="num" style="color:#0F766E">Gained after patching</th>
              <th class="num" style="color:#B45309">Lost after patching</th><th class="num" style="color:#B91C1C">Direction Inverted</th>
              <th class="num">ORA Changed</th><th class="num">ORA Strict Flips</th>
            </tr></thead>
            <tbody>{''.join(score_rows)}</tbody>
          </table>
        </div>
        <div class="controls">
          <div class="pill-bar" aria-label="Database filter">
            <button type="button" class="pill active" data-pwdb="all">All 6 DBs</button>
            {''.join(f'<button type="button" class="pill" data-pwdb="{k}">{esc(lbl)}</button>' for k, lbl in DB_ORDER)}
          </div>
          <div class="pill-bar" aria-label="Enrichment method">
            <button type="button" class="pill{' ' if init_is_ora else ' active'}" data-pwmethod="fg">fgseaMultilevel (LFC-Ranked)</button>
            <button type="button" class="pill{' active' if init_is_ora else ''}" data-pwmethod="ora">Exact Fisher ORA</button>
          </div>
        </div>
        <div class="controls">
          <input type="search" id="pw-search" placeholder="Search pathway name, official description, or shifted member...">
          <div class="pill-bar" aria-label="Outcome filter">
            <button type="button" class="pill active" data-pwout="all">All Changed</button>
            <button type="button" class="pill" data-pwout="fix_only">Gained after patching</button>
            <button type="button" class="pill" data-pwout="bug_only">Lost after patching</button>
            <button type="button" class="pill" data-pwout="flip">Direction Inverted</button>
          </div>
          <button type="button" class="btn-dl" id="dl-pw-csv">Export CSV</button>
        </div>
        <div class="status-bar"><span id="pw-status"></span><button type="button" class="pill" id="pw-more-btn" style="display:none"></button></div>
        <div class="tbl-wrap"><table id="pw-tbl"><thead id="pw-thead"></thead><tbody id="pw-tbody"></tbody></table></div>
        """
    elif is_methods:
        enr_section_html = '<div class="empty-note"><code>PMC12089695</code> (<em>mirrorCheck</em>) is a diagnostic methods/QC benchmark rather than a primary biological study, so it is excluded from the biological 6-database enrichment rollups.</div>'
    elif enr and not enr.get("mapped"):
        if enr.get("id_type") == "non_human_mouse_vertebrate":
            enr_section_html = f'<div class="empty-note">6-database Human/Mouse MSigDB enrichment was excluded for this study because its biological species is <strong>{esc(enr.get("species", "non-human/mouse"))}</strong> rather than Human or Mouse. Feature-level Cook&rsquo;s shifts are shown above.</div>'
        elif not is_gene_rnaseq:
            enr_section_html = f'<div class="empty-note">6-database Human/Mouse MSigDB pathway enrichment does not apply to this <strong>{esc(feat_type)}</strong> count table. Cook&rsquo;s shifts across {esc(feat_noun)} are shown above.</div>'
        else:
            enr_section_html = '<div class="empty-note">6-database Human/Mouse MSigDB enrichment was not applied to this study because its feature IDs could not be mapped to Human/Mouse MSigDB symbols. Feature-level Cook&rsquo;s shifts are shown above.</div>'
    else:
        enr_section_html = '<div class="empty-note">No 6-database enrichment run recorded for this study.</div>'

    # Shift-first Independent Comparator Concordance section
    comp_html = ""
    if is_methods:
        comp_html = """
        <h2>Independent Comparator Concordance</h2>
        <div class="empty-note"><code>PMC12089695</code> (<em>mirrorCheck</em>) is a diagnostic methods/QC benchmark rather than a primary biological study, so it is excluded from the biological multi-method comparator rollups.</div>
        """
    elif isinstance(comps, dict) and comps.get("rows"):
        crows_list = []
        for c in comps["rows"]:
            is_base = (c.get("group") == "baseline")
            tr_cls = ' class="comp-baseline"' if is_base else ''
            role_note = ' <span style="font-size:.74rem;color:var(--muted);font-weight:400">(outlier-sensitive baseline)</span>' if is_base else ''
            if c.get("is_rank"):
                d1_cell = "<span style='color:var(--muted)'>&ndash; (sign-only; see flips)</span>"
            elif c["d1_total"] > 0 and c["d1_agree"] is not None:
                d1_cell = f"{c['d1_agree']:,} / {c['d1_total']:,} (<strong>{c['d1_pct']:.1f}%</strong>)"
            elif comps.get("n_sig_d1", 0) > 0:
                d1_cell = "<span style='color:var(--muted)'>n/a (giant-N timeout)</span>"
            else:
                d1_cell = "<span style='color:var(--muted)'>0 shifts &ge; 1 LFC</span>"
            if c["flip_total"] > 0 and c["flip_agree"] is not None:
                fl_cell = f"{c['flip_agree']:,} / {c['flip_total']:,} ({c['flip_pct']:.1f}%)"
            else:
                fl_cell = "<span style='color:var(--muted)'>0 flips</span>"
            crows_list.append(
                f"<tr{tr_cls}><td><strong>{esc(c['method'])}</strong>{role_note}</td>"
                f"<td class='num'>{d1_cell}</td>"
                f"<td class='num'><strong>{fmtf(c['spearman_fix'], 3)}</strong></td>"
                f"<td class='num'>{fmtf(c['spearman_bug'], 3)}</td>"
                f"<td class='num'>{fl_cell}</td></tr>"
            )
        err_line = ""
        if comps.get("n_sig_d1", 0) > 0 and comps.get("voom_med_err_buggy") is not None and comps.get("voom_med_err_fixed") is not None:
            err_line = (
                f"<div style='font-size:.86rem;color:var(--soft);margin:4px 0 10px'>"
                f"Median <code>|DESeq2 LFC &minus; exported voom_lfc|</code> across <strong>{comps['n_sig_d1']:,}</strong> significant <code>&ge; 1 LFC</code> shifts: "
                f"<strong>{comps['voom_med_err_buggy']:.3f}</strong> log2 (Original behaviour) &rarr; <strong>{comps['voom_med_err_fixed']:.3f}</strong> log2 (Patched behaviour).</div>"
            )
        comp_html = f"""
        <h2>Independent Verification <small>Alignment with Patched behaviour across <code>&ge; 1 LFC</code> shifts and Cook&rsquo;s-replaced {esc(feat_noun)} (finite-<code>padj</code> replaced denominator: n = {comps['n_replaced']:,})</small></h2>
        {err_line}
        <div class="tbl-wrap">
          <table class="comp-tbl">
            <thead><tr>
              <th>Method</th>
              <th class="num">&ge; 1 LFC Shifts<br>Closer to Patched</th>
              <th class="num">Replaced Spearman<br>(Patched; n={comps['n_replaced']:,})</th>
              <th class="num">Replaced Spearman<br>(Original; n={comps['n_replaced']:,})</th>
              <th class="num">Zero-Crossing<br>Flips</th>
            </tr></thead>
            <tbody>{''.join(crows_list)}</tbody>
          </table>
        </div>
        <p class="comp-note">Log-scale precision-weighted (<code>TMM limma-voom</code> / <code>voomQW</code>), median, and rank (<code>Wilcoxon AUC</code>) comparators test whether Patched behaviour aligns more closely with bulk-group estimators across <code>&ge; 1 LFC</code> shifts and zero-crossing sign flips (Wilcoxon AUC evaluates direction only on flips, where Original and Patched disagree in sign). Replaced Spearman correlations are evaluated across the <strong>{comps['n_replaced']:,}</strong> Cook&rsquo;s-replaced {esc(feat_noun)} with finite <code>padj</code> and finite LFCs (excluding NA-<code>padj</code> replaced features). The unreplaced <code>Raw Arithmetic Mean</code> provides the spike-sensitive baseline showing what Original behaviour tracks when an outlier spike dominates a group mean.</p>
        """
    else:
        comp_html = """
        <h2>Independent Comparator Concordance</h2>
        <div class="empty-note">Too few Cook&rsquo;s-replaced features (and zero <code>&ge; 1 LFC</code> shifts or sign flips) occurred in this contrast to compute multi-method comparator divergence.</div>
        """

    # Magnitude breakdown sidebar next to scatter
    nonsig_mag_lbl = f"Non-sig {esc(feat_noun)} (<code>|&Delta;LFC| &ge; 1</code>, <code>padj &ge; 0.05</code> or NA)"
    mag_rows = [
        (f"Cook's-replaced {esc(feat_noun)} (all features, any <code>padj</code>)", fmti(n_rep)),
        (f"Significant {esc(feat_noun)} (<code>padj &lt; 0.05</code>)", fmti(nsig_val)),
        ("Significant <code>|&Delta;LFC| &ge; 0.5</code> (&ge; 1.4-fold)", fmti(gd.get("n_sig_d05"))),
        ("<strong>Primary (<code>padj &lt; 0.05</code>): <code>|&Delta;LFC| &ge; 1.0</code> (&ge; 2-fold)</strong>", f"{fmti(n_d1)} ({fmti(n_d1_same)} same-sign)" if n_d1_same is not None else fmti(n_d1)),
        ("Significant <code>|&Delta;LFC| &ge; 2.0</code> (&ge; 4-fold)", f"{fmti(gd.get('n_sig_d2'))} ({fmti(gd.get('n_sig_d2_same'))} same-sign)" if gd.get("n_sig_d2_same") is not None else fmti(gd.get("n_sig_d2"))),
        ("Significant <code>|&Delta;LFC| &ge; 4.0</code> (&ge; 16-fold)", f"{fmti(gd.get('n_sig_d4'))} ({fmti(gd.get('n_sig_d4_same'))} same-sign)" if gd.get("n_sig_d4_same") is not None else fmti(gd.get("n_sig_d4"))),
        ("Significant zero-crossing sign flips", fmti(n_flips)),
        ("Max <code>|&Delta;LFC|</code> (significant)", fmtf(max_d, 3)),
        (nonsig_mag_lbl, fmti(n_nonsig_d1)),
    ]
    mag_tbl = "".join(f"<tr><td>{k}</td><td class='num'><strong>{v}</strong></td></tr>" for k, v in mag_rows)

    # Public source pointers
    pub_links = []
    if payload.get("doi"):
        pub_links.append(f'<a href="https://doi.org/{esc(payload["doi"])}" target="_blank" rel="noopener">DOI: {esc(payload["doi"])}</a>')
    if pm.startswith("PMC"):
        pub_links.append(f'<a href="https://pmc.ncbi.nlm.nih.gov/articles/{esc(pm)}/" target="_blank" rel="noopener">PubMed Central ({esc(pm)})</a>')
    if payload.get("public_accessions"):
        pub_links.append("Data: " + ", ".join(f"<code>{esc(a)}</code>" for a in payload["public_accessions"][:6]))
    if nav_mode == "whetstone":
        pub_links.append('<a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub (Replays) &nearr;</a>')
        pub_links.append(f'<a href="{esc(href_repro)}" target="_blank" rel="noopener">Companion Part 1 Archive (Zenodo)</a>')
    elif has_portable:
        pub_links.append(f'<a href="{esc(href_repro)}">Portable R Replay Script</a>')
        pub_links.append('<a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub (Replays) &nearr;</a>')
    elif gd.get("has_gene_table"):
        tbl_lbl = "Full Corrected Gene Table (.tsv.gz)" if is_gene_rnaseq else "Full Corrected Feature Table (.tsv.gz)"
        pub_links.append(f'<a href="{esc(href_repro)}">{tbl_lbl}</a>')
        pub_links.append('<a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub (Replays) &nearr;</a>')

    banner_html = ""
    if is_nearmiss:
        row_noun = "gene row" if is_gene_rnaseq else f"{esc(feat_noun)} row"
        if is_ran_unshrunk_export:
            banner_html = (
                '<div class="nearmiss-banner">'
                '<strong>PUBLISHED PAPER UNAFFECTED (SIMULATED WHAT-IF CHECK ONLY):</strong> '
                'Although the authors&rsquo; script ran <code>lfcShrink()</code>, their published table exported unshrunk <code>res</code> estimates, so the published paper avoided this bug. '
                'While study metadata, sample counts, and citation counts are observed, '
                f'all shrinkage comparisons below (LFC shifts, plots, {row_noun} shifts, and pathway differences) are simulated under the audit&rsquo;s standard test (<code>padj &lt; 0.05</code>, <code>|LFC| &ge; 1</code>) '
                'to show ONLY what <em>would</em> have happened if the shrunken estimates had been used in the reported table '
                '(under the authors&rsquo; <code>lfcThreshold = 1</code> test: 23 large shifts and 2 flips), NOT an error in the published paper.'
                '</div>'
            )
        else:
            pub_note = (
                'The authors&rsquo; published <code>mmc1.xlsx</code> exported unshrunk <code>results()</code> estimates, so the published paper avoided this bug.'
                if pm == "PMC13356667"
                else 'The authors&rsquo; published tables avoided this bug (using unshrunk <code>results()</code>, <code>ashr</code>, or an immune contrast).'
            )
            banner_html = (
                '<div class="nearmiss-banner">'
                '<strong>PUBLISHED PAPER UNAFFECTED (SIMULATED WHAT-IF CHECK ONLY):</strong> '
                f'{pub_note} While study metadata, sample counts, and citation counts are observed, '
                f'all shrinkage comparisons below (LFC shifts, plots, {row_noun} shifts, and pathway differences) are simulated to show ONLY what <em>would</em> have happened <em>if</em> default <code>lfcShrink()</code> had been run on their raw counts, NOT an error in the published paper.'
                '</div>'
            )
    elif is_methods:
        banner_html = (
            '<div style="background:#F8F9FA;border:1px solid #E2E4E8;border-left:4px solid #4B525E;'
            'padding:13px 16px;margin:14px 0 18px;font-size:.9rem;color:#374151;">'
            '<strong>Methods / QC Benchmark (Excluded from biological totals):</strong> '
            '<code>PMC12089695</code> (<em>mirrorCheck</em>, Scull et al. 2025) is a bioinformatics methods/QC tool benchmark rather than a primary biological study, so it is excluded from all biological prevalence rates, shift totals, and pathway benchmarks.</div>'
        )
    if pm in DOSSIER_CENSUS_NOTES:
        note_lead, note_body_tpl = DOSSIER_CENSUS_NOTES[pm]
        paper_href = "../meta-analysis.html" if nav_mode == "whetstone" else "https://whetstone.com.au/deseq2/meta-analysis"
        note_body = note_body_tpl.format(paper_href=paper_href)
        banner_html += (
            '<div class="census-note-banner" style="background:var(--accent-soft);border:1px solid #BFDBFE;'
            'border-left:4px solid var(--accent);padding:13px 16px;margin:14px 0 18px;'
            'font-size:.9rem;line-height:1.52;color:#1E3A8A;">'
            f'<strong>{note_lead}</strong> {note_body}</div>'
        )

    has_all_pill = bool((gd.get("total_shifted_genes", 0) or 0) > 0 or gd.get("is_null_sample"))
    all_pill_label = (
        f"All Sig Shifted {fnm['plural_title']} ({fmti(gd.get('total_shifted_genes', 0))})"
        if (gd.get('total_shifted_genes', 0) or 0) > 0
        else f"Sample Unshifted {fnm['plural_title']} (0 shifted)"
    )
    deg_pill_label = (
        f"DEG Cutoff Changed ({fmti(gd.get('deg_changed', 0))})"
        if is_gene_rnaseq
        else f"|LFC| &ge; 1 Cutoff Changed ({fmti(gd.get('deg_changed', 0))})"
    )
    n_nonsig_embedded = sum(1 for g in (gd.get("genes") or []) if (g[9] or 0) & 128)
    nonsig_pill_label = (
        f"Non-Sig Shifts &ge; 2-Fold (top {fmti(n_nonsig_embedded)} of {fmti(n_nonsig_d1)})"
        if (n_nonsig_d1 > n_nonsig_embedded and n_nonsig_embedded > 0)
        else f"Non-Sig Shifts &ge; 2-Fold ({fmti(n_nonsig_d1)})"
    )
    table_scope_noun = "per-gene" if is_gene_rnaseq else "per-feature"
    nonsig_note_noun = (
        f"shifts (top {fmti(n_nonsig_embedded)} of {fmti(n_nonsig_d1)} embedded by |&Delta;LFC|)"
        if (n_nonsig_d1 > n_nonsig_embedded and n_nonsig_embedded > 0)
        else "shifts"
    )

    if gd.get("has_gene_table"):
        genes_section_body = f"""
  <div class="controls">
    <input type="search" id="gene-search" placeholder="{esc(fnm['search_placeholder'])}">
    <div class="pill-bar">
      <button type="button" class="pill active" data-gfilter="d1">{sim_pill_prefix}Sig Shifts &ge; 1 LFC ({fmti(n_d1)})</button>
      <button type="button" class="pill" data-gfilter="flip">{sim_pill_prefix}Sign Flips ({fmti(n_flips)})</button>
      <button type="button" class="pill" data-gfilter="d2">&ge; 2 LFC / &ge; 4-Fold ({fmti(gd.get('n_sig_d2', 0))})</button>
      <button type="button" class="pill" data-gfilter="deg">{deg_pill_label}</button>
      {f'<button type="button" class="pill" data-gfilter="all">{esc(all_pill_label)}</button>' if has_all_pill else ''}
      {f'<button type="button" class="pill" data-gfilter="nonsig">{nonsig_pill_label}</button>' if n_nonsig_d1 > 0 else ''}
    </div>
    <button type="button" class="btn-dl" id="dl-genes-csv">Export CSV</button>
  </div>
  <div class="status-bar"><span id="gene-status"></span><button type="button" class="pill" id="gene-more-btn" style="display:none"></button></div>
  <div class="tbl-wrap">
    <table id="genes-table">
      <thead><tr>
        <th class="sortable col-gene" data-col="0">{esc(fnm['singular'])} &#8597;</th>
        <th class="num sortable col-bm" data-col="1">baseMean<br>&#8597;</th>
        <th class="num sortable col-p" data-col="2">Orig<br>padj &#8597;</th>
        <th class="num sortable col-num" data-col="3">Orig<br>LFC &#8597;</th>
        <th class="num sortable col-num" data-col="4">Patched<br>LFC &#8597;</th>
        <th class="num sortable col-num" data-col="5">&Delta;LFC<br>&#8597;</th>
        <th class="num col-num">Fold<br>Error</th>
        <th class="num sortable col-num" data-col="7">limma<br>voom &#8597;</th>
        <th class="num sortable col-num" data-col="8">Wilcoxon<br>AUC &#8597;</th>
        <th class="col-impact">Impact</th>
      </tr></thead>
      <tbody id="genes-tbody"></tbody>
    </table>
  </div>
  {'<p style="font-size:.78rem;color:var(--muted);margin:8px 0 0">Note: LFC values shown in scientific notation (e.g. <code>1.13e-6</code>) are genuine <code>apeglm</code> posterior modes. Under <code>apeglm</code>&rsquo;s continuous heavy-tailed Cauchy prior centred at zero, high-dispersion or small-group ' + esc(feat_noun) + ' can yield a bimodal posterior whose mode shifts near zero when outlier counts are added or replaced. This table displays significant (<code>padj &lt; 0.05</code>) Cook-shifted ' + esc(feat_noun) + ' plus top non-significant <code>|&Delta;LFC| &ge; 1</code> ' + nonsig_note_noun + '; full ' + table_scope_noun + ' tables are archived in the dataset release.</p>' if (payload.get('shrinkage_type') or 'apeglm').lower().startswith('apeglm') else '<p style="font-size:.78rem;color:var(--muted);margin:8px 0 0">Note: This table displays significant (<code>padj &lt; 0.05</code>) Cook-shifted ' + esc(feat_noun) + ' plus top non-significant <code>|&Delta;LFC| &ge; 1</code> ' + nonsig_note_noun + '; full ' + table_scope_noun + ' tables are archived in the dataset release.</p>'}"""
    else:
        genes_section_body = '<div class="empty-note">Per-feature standardized table is not packaged for this methods/QC benchmark (excluded from biological benchmarks; summary counts from the standalone replay script are shown above).</div>'

    repro_tbl_desc = "per-gene table" if is_gene_rnaseq else f"per-{fnm['singular'].lower()} table"
    precomp_line = (
        f"\n\n# Precomputed full corrected table already bundled in the archive:\n"
        f"#   corrected_tables/{esc(bid)}_deseq2_corrected.tsv.gz"
        if gd.get("has_gene_table") else ""
    )
    if has_portable and payload.get("has_auto_download_urls", True):
        repro_block = f"""
  <h2>Reproduce This Paper Locally</h2>
  <p style="font-size:.88rem;color:var(--soft);margin:6px 0">Clone the open <a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub replay repository</a> (locked with <code>SHA256SUMS.txt</code>) to fetch live public inputs and regenerate the exact standardized {esc(repro_tbl_desc)} (<code>deseq2_gene_table.tsv.gz</code>). The precomputed table is also bundled directly at <code>corrected_tables/{esc(bid)}_deseq2_corrected.tsv.gz</code>.</p>
  <div class="repro-box"># 1. Clone the open replay repository &amp; enter it:
git clone https://github.com/bennybuoy/deseq2-alltime-meta-analysis.git
cd deseq2-alltime-meta-analysis

# 2a. Auto-fetch live public inputs &amp; run the standardized replay:
python3 reviewer_replays/fetch_and_run.py --pmcid {esc(pm)} --run --standardized

# 2b. Or run the standalone R script directly (once inputs are in ./data/{esc(pm)}/):
Rscript reviewer_replays/replays/{esc(pm)}/replay_{esc(pm)}.R{precomp_line}</div>"""
    elif has_portable:
        repro_block = f"""
  <h2>Reproduce This Paper Locally</h2>
  <p style="font-size:.88rem;color:var(--soft);margin:6px 0">Clone the open <a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub replay repository</a> (which bundles both the portable R script <code>reviewer_replays/replays/{esc(pm)}/replay_{esc(pm)}.R</code> and the precomputed full corrected table <code>corrected_tables/{esc(bid)}_deseq2_corrected.tsv.gz</code> with locked SHA-256 checksums). Because the authors&rsquo; processed count matrix requires manual download from the paper&rsquo;s supplement or repository, place the count file in <code>./data/{esc(pm)}/</code> before running the replay:</p>
  <div class="repro-box"># 1. Clone the open replay repository &amp; enter it:
git clone https://github.com/bennybuoy/deseq2-alltime-meta-analysis.git
cd deseq2-alltime-meta-analysis

# 2. Place the authors' downloaded count matrix in ./data/{esc(pm)}/, then run:
Rscript reviewer_replays/replays/{esc(pm)}/replay_{esc(pm)}.R{precomp_line}</div>"""
    else:
        repro_block = f"""
  <h2>Reproduce &amp; Inspect Locally (Open Repository &amp; Archive)</h2>
  <p style="font-size:.88rem;color:var(--soft);margin:6px 0">Clone the open <a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub replay repository</a> (<code>git clone https://github.com/bennybuoy/deseq2-alltime-meta-analysis.git</code>) or unpack the companion Part 1 Zenodo release (<a href="https://doi.org/10.5281/zenodo.24589134" target="_blank" rel="noopener">DOI: 10.5281/zenodo.24589134</a>) to inspect the full precomputed {table_scope_noun} corrected DESeq2 output table at <code>corrected_tables/{esc(bid)}_deseq2_corrected.tsv.gz</code>.</p>"""

    kpi_gained_cls = "k-teal" if ((hid_deg_raw or 0) > 0 and not is_nearmiss) else ""
    kpi_lost_cls = "k-amber" if ((orig_deg_raw or 0) > 0 and not is_nearmiss) else ""
    kpi_gained_sub = "Crossed above |LFC| = 1 (padj < 0.05)"
    kpi_lost_sub = "Fell below |LFC| = 1 (still padj < 0.05)"
    unmapped_kpi_sub = esc(feat_type) if not is_gene_rnaseq else esc((enr or {}).get("species") or "Non-human/mouse")
    feat_section_title = (
        f"Simulated ({sim_cond_text}): {fnm['singular']}-Level Impact" if is_nearmiss else f"What {fnm['plural_title']} Changed"
    )
    enr_section_title = (
        f"Simulated ({sim_cond_text}): Enrichment Impact" if is_nearmiss else "What That Did to Enrichment Analysis"
    )
    def sanitize_sim_terms(s: Any) -> Any:
        if not isinstance(s, str):
            return s
        return s.replace("Counterfactual", "Simulated").replace("counterfactual", "simulated")

    shrink_lbl = sanitize_sim_terms(clean_authored_dashes(payload.get("shrinkage_type") or "apeglm"))
    contrast_lbl = sanitize_sim_terms(clean_authored_dashes(gd.get("coef_name") or payload.get("primary_contrast") or payload.get("design_formula") or "See replay script"))
    sample_detail = CONTRAST_SAMPLE_NOTES.get(pm) or (f"{gd.get('n_samples')}-sample fitted model" if gd.get("n_samples") else "")

    design_box_heading = (
        f"Simulated ({sim_cond_html}):"
        if is_nearmiss
        else "What Changed (Audit Rerun &middot; Original vs. Patched Behaviour):"
    )
    design_box_html = f"""  <div class="design-box">
    <strong>{design_box_heading}</strong> {what_changed_html}
    <br><span style="color:var(--muted);font-size:.82rem"><strong>Audited contrast:</strong> <code>{esc(contrast_lbl)}</code>{f" &middot; {esc(sample_detail)}" if sample_detail else ''}</span>
  </div>"""

    html_payload = dict(payload)
    for _k in ("shrinkage_type", "design_formula", "primary_contrast"):
        if html_payload.get(_k):
            html_payload[_k] = sanitize_sim_terms(html_payload[_k])
    html_payload["feature_type"] = feat_type
    html_payload["feature_noun"] = feat_noun
    html_payload["is_gene_rnaseq"] = is_gene_rnaseq
    html_payload["is_enr_mapped"] = is_enr_mapped
    html_payload["feature_meta"] = fnm
    safe_json = json.dumps(html_payload, separators=(",", ":")).replace("</", "<\\/")

    return f"""<!DOCTYPE html>
<html lang="en-AU">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(pm)}: DESeq2 lfcShrink() Audit | Whetstone</title>
{head_extra}
<style>{PAGE_CSS}</style>
</head>
<body>
<div id="progress-bar"></div>
<div class="mast-shell">
  <header class="mast">
    {brand_html}
    <nav class="nav-links">
      {nav_html}
    </nav>
  </header>
</div>
<div class="wrap">
  <div class="return-row">
    <a class="btn-return" href="{esc(href_checker)}" data-smart-return="1">&larr; Return to Compendium</a>
    <div style="display:flex;gap:6px;flex-wrap:wrap;align-items:center">
      <span class="badge {calm_st_cls}">{esc(calm_st_lbl)}</span>
      {feat_badge_html}
      <span class="badge">{esc(shrink_lbl)}</span>
      {cite_badge_html}
    </div>
  </div>
  <h1>{esc(pm)}: {esc((payload.get('title') or pm).replace(' — ', ': '))}</h1>
  <div class="meta-line">
    <span><strong>{esc(clean_journal(payload.get('journal','')))}</strong> ({esc(payload.get('pub_year') or '')})</span>
    {' · '.join(pub_links)}
  </div>
  {banner_html}
  {'' if is_nearmiss else design_box_html}

  <div class="kpi-grid">
    <div class="kpi {'k-amber' if (n_d1 or 0) > 0 and not is_nearmiss else 'k-ok'}"><div class="lbl">{sim_kpi_kicker}Sig Shifts (&ge; 2-Fold)</div><div class="val">{fmti(n_d1)}</div><div class="sub">{d1_sub_html}</div></div>
    <div class="kpi {kpi_gained_cls}"><div class="lbl">{sim_kpi_kicker}Gained After Patching</div><div class="val">{hid_deg_val}</div><div class="sub">{kpi_gained_sub}</div></div>
    <div class="kpi {kpi_lost_cls}"><div class="lbl">{sim_kpi_kicker}Lost After Patching</div><div class="val">{orig_deg_val}</div><div class="sub">{kpi_lost_sub}</div></div>
    <div class="kpi"><div class="lbl">{sim_kpi_kicker}Max |&Delta;LFC| {'(Sig)' if (n_d1 or 0) > 0 or not n_nonsig_d1 else '(Non-Sig)'}</div><div class="val">{fmtf(max_d if ((n_d1 or 0) > 0 or not n_nonsig_d1) else max_d_all, 2)}</div><div class="sub">{f'{2**float(max_d if ((n_d1 or 0) > 0 or not n_nonsig_d1) else max_d_all):,.1f}x fold error' if (max_d or max_d_all) and float(max_d if ((n_d1 or 0) > 0 or not n_nonsig_d1) else max_d_all) < 20 else 'log2 fold-change shift'}</div></div>
    <div class="kpi {'k-amber' if (enr and enr.get('mapped') and enr.get('total_fg_changed',0) > 0 and not is_nearmiss) else ''}"><div class="lbl">{sim_kpi_kicker}Ranked GSEA Changed</div><div class="val">{fg_total_str}</div><div class="sub">{'fgsea across 6 MSigDB DBs' if (enr and enr.get('mapped')) else unmapped_kpi_sub}</div></div>
    <div class="kpi {'k-amber' if (enr and enr.get('mapped') and enr.get('total_ora_changed',0) > 0 and not is_nearmiss) else ''}"><div class="lbl">{sim_kpi_kicker}Deterministic ORA Changed</div><div class="val">{ora_total_str}</div><div class="sub">{'padj < 0.05 DEGs only (6 DBs)' if (enr and enr.get('mapped')) else unmapped_kpi_sub}</div></div>
  </div>
  {design_box_html if is_nearmiss else ''}

  <div class="vis-grid">
    <div class="plot-card">
      <div class="plot-title">
        <div class="plot-tabs">
          <button type="button" class="pill active" data-plotmode="volcano">{'Simulated Volcano Animation (Original &rarr; Patched)' if is_nearmiss else 'Volcano Animation (Original &rarr; Patched)'}</button>
          <button type="button" class="pill" data-plotmode="scatter">Original vs. Patched Scatter</button>
        </div>
        <span>Hover dots to inspect</span>
      </div>
      <canvas id="lfc-canvas"></canvas>
      <div class="tooltip" id="plot-tip"></div>
      <div class="volc-bar" id="volc-controls">
        <button type="button" class="pill active" id="volc-play">&#9646;&#9646; Pause</button>
        <span class="volc-lbl">Original</span>
        <input type="range" id="volc-slider" min="0" max="1000" value="0" aria-label="Slide between Original behaviour and Patched behaviour">
        <span class="volc-lbl">Patched</span>
        <span class="volc-badge" id="volc-deg-badge"></span>
      </div>
      <div class="plot-legend" id="plot-legend">
        <span><i class="dot" style="background:#B91C1C"></i>Sign Flip (crosses 0)</span>
        <span><i class="dot" style="background:#D97706"></i>Sig Shift (&ge; 1 LFC / &ge; 2-Fold)</span>
        <span><i class="dot" style="background:#2563EB"></i>Sub-threshold Shift (&lt; 1 LFC)</span>
        <span><i class="dot" style="background:#CBD5E1"></i>Unshifted background (sampled)</span>
      </div>
    </div>
    <div>
      <div class="tbl-wrap">
        <table class="mag-tbl">
          <thead><tr><th>{'Simulated ' if is_nearmiss else ''}Shift Magnitude Breakdown</th><th class="num">Count</th></tr></thead>
          <tbody>{mag_tbl}</tbody>
        </table>
      </div>
    </div>
  </div>

  <h2 id="genes-section">{esc(feat_section_title)} <small>Original behaviour vs. Patched behaviour (<code>counts(dds, replaced=TRUE)</code> / Bioconductor 3.24 <code>useReplaced=TRUE</code>)</small></h2>
  {genes_section_body}

  <h2 id="enrichment-section">{esc(enr_section_title)} <small>Per-output comparison across 6 MSigDB collections (LFC-ranked <code>fgseaMultilevel</code> &amp; Exact Fisher over-representation analysis <code>ORA</code>)</small></h2>
  {enr_section_html}

  {comp_html}

  {cit_section_html}

  {repro_block}

  <div style="margin-top:28px;">
    <a class="btn-return" href="{esc(href_checker)}" data-smart-return="1">&larr; Return to Compendium</a>
  </div>

  <footer>
    <span>Whetstone &middot; DESeq2 <code>lfcShrink()</code> All-Time Shift Audit &middot; Ben Kamholtz (B Biomedical Science (Advanced Medical Research); Master of Teaching (Secondary))</span>
    <span><a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub (Replays) &nearr;</a> &middot; Built deterministically from SHA-256 verified DESeq2 replay bundles</span>
  </footer>
</div>
<div id="pw-doc-tip" class="pw-popover" role="tooltip" aria-hidden="true"></div>
<script type="application/json" id="paper-data">{safe_json}</script>
<script>{PAGE_JS}</script>
</body>
</html>
"""


def render_paper_md(payload: dict[str, Any]) -> str:
    pm = payload["pmcid"]
    gd = payload.get("gene_data") or {}
    enr = payload.get("enrichment")
    comps = payload.get("comparators") or []
    lines = [
        f"# {pm}: {payload.get('title') or pm}",
        "",
        f"- **Journal:** {clean_journal(payload.get('journal',''))} ({payload.get('pub_year','')})",
        f"- **DOI:** {payload.get('doi') or 'N/A'}",
        f"- **Audit status:** `{payload.get('final_status')}` | **Shrinkage:** `{payload.get('shrinkage_type')}`",
        f"- **Design:** `{payload.get('design_formula') or ''}`",
        f"- **Interactive results page:** [`{pm}.html`](./{pm}.html)",
        "",
        "## Core Shift & Flip Metrics (`padj < 0.05`)",
        "",
        "| Metric | Value |",
        "|---|---:|",
        f"| Features tested | {gd.get('n_genes_tested', payload.get('n_genes_tested', '-'))} |",
        f"| Cook's-replaced features | {gd.get('n_replaced', payload.get('n_replaced', '-'))} |",
        f"| Significant >= 2-fold shifts (`|ΔLFC| >= 1`) | {gd.get('n_sig_d1', payload.get('n_sig_delta_ge_1', '-'))} ({gd.get('n_sig_d1_same', '-')} same-sign) |",
        f"| Significant >= 4-fold shifts (`|ΔLFC| >= 2`) | {gd.get('n_sig_d2', '-')} ({gd.get('n_sig_d2_same', '-')} same-sign) |",
        f"| Significant >= 16-fold shifts (`|ΔLFC| >= 4`) | {gd.get('n_sig_d4', '-')} ({gd.get('n_sig_d4_same', '-')} same-sign) |",
        f"| Significant zero-crossing sign flips | {gd.get('n_sig_flips', payload.get('n_sig_flips', '-'))} |",
        f"| Max `|ΔLFC|` (significant) | {gd.get('max_abs_delta_sig', payload.get('max_abs_delta_sig', '-'))} |",
        "",
    ]
    genes = gd.get("genes") or []
    if genes and not gd.get("is_null_sample"):
        lines.extend([
            "## Top Shifted Features (`padj < 0.05`)",
            "",
            "| Feature | baseMean | padj | Original LFC | Patched LFC | ΔLFC | limma-voom | Wilcoxon AUC |",
            "|---|---:|---:|---:|---:|---:|---:|---:|",
        ])
        def _flfc_md(v: Any) -> str:
            if v is None:
                return "-"
            fv = float(v)
            return f"{fv:.2e}" if (fv != 0.0 and abs(fv) < 0.001) else f"{fv:.3f}"

        for g in genes[:20]:
            dstr = f"{g[5]:+.2e}" if (g[5] != 0.0 and abs(g[5]) < 0.001) else f"{g[5]:+.3f}"
            pstr = "-" if g[2] is None else ("0 at stored precision" if g[2] == 0 else f"{g[2]:.2e}")
            lines.append(
                f"| `{g[0]}` | {g[1]} | {pstr} | {_flfc_md(g[3])} | {_flfc_md(g[4])} | {dstr} | "
                f"{'-' if g[7] is None else f'{g[7]:.2f}'} | {'-' if g[8] is None else f'{g[8]:.3f}'} |"
            )
        lines.append("")

    if enr and enr.get("mapped"):
        deg = enr.get("deg") or {}
        lines.extend([
            f"## 6-Database Pathway Perturbation ({enr.get('species')}, {enr.get('n_mapped_genes'):,} mapped genes)",
            "",
            f"- **DEG cutoff (`padj < 0.05 & |LFC| >= 1`):** {deg.get('changed',0)} changed ({deg.get('fix_only',0)} gained after patching, {deg.get('bug_only',0)} lost after patching, {deg.get('flips',0)} UP <-> DOWN flips).",
            "",
            "| Database | fgsea Changed | Gained after patching | Lost after patching | Direction Inverted | ORA Changed | ORA Flips |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ])
        for k, label in DB_ORDER:
            db = (enr.get("dbs") or {}).get(k) or {}
            fg = db.get("fg") or {}
            ora = db.get("ora") or {}
            lines.append(
                f"| {label} | {fg.get('chg',0)} | {fg.get('fo',0)} | {fg.get('bo',0)} | {fg.get('fb',0)} | {ora.get('chg',0)} | {ora.get('flips',0)} |"
            )
        lines.append("")

    if isinstance(comps, dict) and comps.get("rows"):
        lines.extend([
            "## Independent Comparator Concordance",
            "",
            "| Method | >= 1 LFC Shifts Closer to Fixed | Replaced Spearman (Fixed vs Buggy) | Zero-Crossing Flips |",
            "|---|---:|---:|---:|",
        ])
        for c in comps["rows"]:
            d1s = f"{c['d1_agree']}/{c['d1_total']} ({c['d1_pct']:.1f}%)" if (c["d1_total"] > 0 and c["d1_agree"] is not None) else "0 shifts >= 1 LFC"
            sps = f"{c['spearman_fix']:.3f} vs {c['spearman_bug']:.3f}" if (c["spearman_fix"] is not None and c["spearman_bug"] is not None) else "-"
            fls = f"{c['flip_agree']}/{c['flip_total']} ({c['flip_pct']:.1f}%)" if (c["flip_total"] > 0 and c["flip_agree"] is not None) else "0 flips"
            lines.append(f"| {c['method']} | {d1s} | {sps} | {fls} |")
        lines.append("")

    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description="Build rich per-paper gene & 6-DB enrichment results pages")
    ap.add_argument("--bundles-dir", type=Path, default=None, help="Directory of standardized <PMCID>/ bundles")
    ap.add_argument("--pathway-dir", type=Path, default=None, help="Directory of full 6-DB results/<PMCID>.json")
    ap.add_argument("--comparators-dir", type=Path, default=None, help="Legacy directory of per-study comparator JSONs")
    ap.add_argument("--shift-comparators", type=Path, default=DATA_DIR / "all190_shift_comparators.json", help="Compiled all-190 shift-first comparators JSON")
    ap.add_argument("--from-local", action="store_true", help="Build locally using corrected_tables/ + existing data/paper_details/ enrichment + all190_shift_comparators.json")
    ap.add_argument("--gene-map", type=Path, default=DATA_DIR / "msigdbr_gene_id_map.json", help="Optional Ensembl/Entrez -> gene symbol map JSON")
    ap.add_argument("--citations", type=Path, default=DATA_DIR / "citations_openalex_snapshot.json", help="OpenAlex citations & downstream provenance snapshot JSON")
    ap.add_argument("--pathway-docs", type=Path, default=DATA_DIR / "pathway_descriptions.json", help="Official MSigDB pathway descriptions JSON")
    ap.add_argument("--feature-audit", type=Path, default=DATA_DIR / "study_feature_types_and_ratios.json", help="Verified study feature types and d1/nsig ratios JSON")
    ap.add_argument("--mirror-whetstone", type=Path, default=None, help="Optional dir to mirror Whetstone-nav HTML pages (e.g. whetstone-site/public/deseq2/papers)")
    ap.add_argument("--write-wiki", action="store_true", help="Also emit legacy wiki/papers/*.html & *.md (disabled by default; wiki ditched from publication)")
    ap.add_argument("--write-detail-json", action="store_true", help="Also overwrite data/paper_details/*.json when running with --from-local")
    args = ap.parse_args()

    gene_map = None
    if args.gene_map and args.gene_map.exists():
        gene_map = json.loads(args.gene_map.read_text(encoding="utf-8"))
        print(f"[build_paper_detail_pages] Loaded gene symbol map: {args.gene_map}")

    citations_all: dict[str, Any] = {}
    if args.citations and args.citations.exists():
        citations_all = json.loads(args.citations.read_text(encoding="utf-8")).get("by_study", {})
        print(f"[build_paper_detail_pages] Loaded OpenAlex citations: {len(citations_all)} studies")

    pw_docs_all: dict[str, Any] = {}
    if args.pathway_docs and args.pathway_docs.exists():
        pw_docs_all = json.loads(args.pathway_docs.read_text(encoding="utf-8"))
        print(f"[build_paper_detail_pages] Loaded MSigDB pathway docs: {len(pw_docs_all) - (1 if '_meta' in pw_docs_all else 0)} pathways")

    feature_audit_all: dict[str, Any] = {}
    if args.feature_audit and args.feature_audit.exists():
        feature_audit_all = json.loads(args.feature_audit.read_text(encoding="utf-8")).get("studies", {})
        print(f"[build_paper_detail_pages] Loaded study feature types & ratios: {len(feature_audit_all)} studies")

    shift_comps_all: dict[str, Any] = {}
    if args.shift_comparators and args.shift_comparators.exists():
        shift_comps_all = json.loads(args.shift_comparators.read_text(encoding="utf-8"))
        print(f"[build_paper_detail_pages] Loaded shift-first comparators: {len(shift_comps_all)} studies")

    live = json.loads((DATA_DIR / "live_replayed_studies.json").read_text(encoding="utf-8"))
    rev_manifest = {}
    mf_path = REL / "reviewer_replays" / "manifest.json"
    if mf_path.exists():
        for e in json.loads(mf_path.read_text(encoding="utf-8")).get("entries", []):
            rev_manifest[e["pmcid"]] = e

    DETAIL_JSON_DIR.mkdir(parents=True, exist_ok=True)
    if args.write_wiki:
        WIKI_PAPERS.mkdir(parents=True, exist_ok=True)
    if args.mirror_whetstone:
        args.mirror_whetstone.mkdir(parents=True, exist_ok=True)

    built = 0
    with_genes = 0
    with_pw = 0
    with_comp = 0
    corr_dir = REL / "corrected_tables"

    for rec in live:
        pm = rec["pmcid"]
        bid = BUNDLE_ID_ALIASES.get(pm, pm)
        prev_json_p = DETAIL_JSON_DIR / f"{pm}.json"
        prev_payload = json.loads(prev_json_p.read_text(encoding="utf-8")) if (args.from_local and prev_json_p.exists()) else {}

        if pm in NON_HUMAN_MOUSE_VERTEBRATES or bid in NON_HUMAN_MOUSE_VERTEBRATES:
            sp_lbl = NON_HUMAN_MOUSE_VERTEBRATES.get(pm) or NON_HUMAN_MOUSE_VERTEBRATES.get(bid)
            enr = {"mapped": False, "species": sp_lbl, "id_type": "non_human_mouse_vertebrate"}
        elif args.pathway_dir:
            pw_path = args.pathway_dir / f"{bid}.json"
            if not pw_path.exists():
                pw_path = args.pathway_dir / f"{pm}.json"
            enr = compact_enrichment(json.loads(pw_path.read_text(encoding="utf-8"))) if pw_path.exists() else None
        else:
            enr = prev_payload.get("enrichment")
        if enr and enr.get("mapped"):
            with_pw += 1

        enr_species = enr.get("species") if enr else None
        gd = None
        if args.bundles_dir:
            bdir = args.bundles_dir / bid
            if not bdir.exists():
                bdir = args.bundles_dir / pm
            if bdir.exists():
                gd = load_gene_table_summary(bdir, species=enr_species, gene_map=gene_map)
        elif args.from_local:
            gt_local = corr_dir / f"{bid}_deseq2_corrected.tsv.gz"
            if not gt_local.exists():
                gt_local = corr_dir / f"{pm}_deseq2_corrected.tsv.gz"
            if gt_local.exists():
                prev_gd = prev_payload.get("gene_data") or {}
                cmeta = {"coef_name": prev_gd.get("coef_name"), "n_samples": prev_gd.get("n_samples")}
                gd = load_gene_table_summary(gt_local, contrast_meta=cmeta, species=enr_species, gene_map=gene_map)
        if gd:
            with_genes += 1

        sc_raw = shift_comps_all.get(bid) or shift_comps_all.get(pm)
        comps = extract_shift_comparators(sc_raw)
        if comps:
            with_comp += 1

        me = rev_manifest.get(pm, {})
        exp_files = me.get("expected_files") or []
        has_auto_urls = bool(me) and (
            bool(me.get("geo_ftp_dirs") or me.get("zenodo_api_urls") or me.get("tcga_projects") or me.get("other_urls"))
            or (bool(exp_files) and all(bool(ef.get("urls")) for ef in exp_files))
        )
        accs = (me.get("geo_accessions") or []) + (me.get("arrayexpress_accessions") or []) + \
               [f"TCGA-{p}" for p in (me.get("tcga_projects") or [])] + \
               [f"Zenodo:{z}" for z in (me.get("zenodo_records") or [])]

        study_pw_docs = extract_study_pw_docs(enr, pw_docs_all)
        study_fa = feature_audit_all.get(pm) or feature_audit_all.get(bid)

        payload = {
            "pmcid": pm,
            "pmid": rec.get("pmid"),
            "doi": rec.get("doi"),
            "title": rec.get("title"),
            "journal": clean_journal(rec.get("journal", "")),
            "pub_year": rec.get("pub_year"),
            "wave": rec.get("wave"),
            "final_status": "METHODS_DIAGNOSTIC_BENCHMARK" if pm in EXCLUDED_METHODS else rec.get("final_status"),
            "shrinkage_type": rec.get("shrinkage_type"),
            "design_formula": rec.get("design_formula"),
            "primary_contrast": rec.get("primary_contrast"),
            "n_genes_tested": rec.get("n_genes_tested"),
            "n_replaced": rec.get("n_replaced"),
            "n_sig_flips": rec.get("n_sig_flips"),
            "n_sig_delta_ge_1": rec.get("n_sig_delta_ge_1"),
            "max_abs_delta_sig": rec.get("max_abs_delta_sig"),
            "public_accessions": accs,
            "has_portable_script": pm in rev_manifest,
            "has_auto_download_urls": has_auto_urls,
            "gene_data": gd,
            "enrichment": enr,
            "comparators": comps,
            "citations": citations_all.get(bid) or citations_all.get(pm),
        }

        if not args.from_local or args.write_detail_json:
            (DETAIL_JSON_DIR / f"{pm}.json").write_text(json.dumps(payload, separators=(",", ":")), encoding="utf-8")

        render_payload = dict(payload)
        render_payload["pw_docs"] = study_pw_docs
        if study_fa:
            render_payload["feature_audit"] = study_fa

        if args.write_wiki:
            WIKI_PAPERS.mkdir(parents=True, exist_ok=True)
            (WIKI_PAPERS / f"{pm}.html").write_text(render_paper_html(render_payload, nav_mode="wiki"), encoding="utf-8")
            (WIKI_PAPERS / f"{pm}.md").write_text(render_paper_md(render_payload), encoding="utf-8")
        if args.mirror_whetstone:
            (args.mirror_whetstone / f"{pm}.html").write_text(render_paper_html(render_payload, nav_mode="whetstone"), encoding="utf-8")
        built += 1

    print(f"[build_paper_detail_pages] Built {built} detailed paper pages | with_gene_table={with_genes} | with_6db_enrichment={with_pw}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
