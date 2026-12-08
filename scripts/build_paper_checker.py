#!/usr/bin/env python3
"""
build_paper_checker.py
======================
Clean-slate Whetstone Compendium & Paper Lookup builder for the All-Time
DESeq2 lfcShrink() Shift Audit (2,248 screened PMC records; 190 live-replayed
biological studies).

Outputs:
  - release_alltime_2017_2026/DESeq2_MetaAnalysis_Compendium.html (portable)
  - --whetstone-out /.../whetstone-site/public/deseq2/compendium.html (Whetstone Compendium)
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

REL = Path(__file__).resolve().parent.parent
DATA = REL / "data"
OUT_PORTABLE = REL / "DESeq2_MetaAnalysis_Compendium.html"
OUT_SITE = Path("/home/ben/Projects/whetstone-site/public/deseq2/compendium.html")


def norm_id(pmcid: str) -> str:
    return "PMID33859429" if pmcid == "PMID33833465" else pmcid


def clean_journal(j: str) -> str:
    j = (j or "").strip()
    if "/" in j:
        parts = [p.strip() for p in j.split("/", 1)]
        if parts[0].lower() == parts[1].lower():
            j = parts[0]
    fixes = {
        "plos one": "PLOS ONE",
        "plos computational biology": "PLOS Computational Biology",
        "cell communication and signaling : ccs": "Cell Communication and Signaling",
        "thyroid : official journal of the american thyroid association": "Thyroid",
        "cell host & microbe": "Cell Host & Microbe",
        "kidney international": "Kidney International",
        "american journal of physiology. endocrinology and metabolism": "American Journal of Physiology-Endocrinology and Metabolism",
    }
    return fixes.get(j.lower(), j)


VERBATIM_TITLES = {
    "PMC13526953": "Plectin promotes an aggressive phenotype and represses cytotoxic T cell activity in pancreatic cancer",
    "PMC13759453": "NeuroBase: A Web-Based Transcriptomic Resource and R Package for Cross-Disorder Analysis of Neurodegenerative and Neuropsychiatric Diseases",
    "PMC12852738": "Comprehensive transcriptomic analysis reveals canonical and novel pathways modulated by nanoceria in mammalian retinal degeneration",
    "PMC12650030": "A Prognostic Neuromodulation-Related Gene Signature Identifies Immunomodulation and Tumour-Associated Hallmarks in Glioblastoma",
    "PMC12204788": "Widespread impact of nucleosome remodelers on transcription at cis-regulatory elements",
    "PMC11882983": "Multi-omics insights into the molecular signature and prognosis of hypopharyngeal squamous cell carcinoma",
    "PMC12704925": "Interleukin-15-armoured GPC3 CAR T cells for patients with solid cancers",
    "PMC11994452": "Single-nucleus multi-omics implicates androgen receptor signaling in cardiomyocytes and NR4A1 regulation in fibroblasts during atrial fibrillation",
    "PMC12749967": "Palbociclib and endocrine therapy diminish adaptive anti-tumor immunity in early breast cancer: The NeoRHEA phase 2 study",
    "PMC12357944": "Proteogenomic approach to immunopeptidomics of ovarian tumors identifies shared peptide vaccine candidates",
    "PMC12783092": "Explainable machine learning identifies immune-inflammatory biomarkers and therapeutic candidates in drug-resistant epilepsy",
    "PMC11186631": "Transcriptional immune suppression and up-regulation of double-stranded DNA damage and repair repertoires in ecDNA-containing tumors",
    "PMC11613732": "Subtype-specific analysis of gene co-expression networks and immune cell profiling reveals high grade serous ovarian cancer subtype linkage to variable immune microenvironment",
    "PMC8390461": "Tracheal aspirate RNA sequencing identifies distinct immunological features of COVID-19 ARDS",
    "PMID33833465": "Respiratory complex and tissue lineage drive recurrent mutations in tumour mtDNA",
    "PMID33859429": "Respiratory complex and tissue lineage drive recurrent mutations in tumour mtDNA",
}


def clean_title(pm: str, raw: str) -> str:
    if pm in VERBATIM_TITLES:
        return VERBATIM_TITLES[pm]
    return (raw or pm).replace(" — ", ": ").strip()


def human_screen_status(st: str, pmcid: str, cross_flag: str = "", notes: str = "") -> tuple[str, str]:
    """Returns (category_key, readable_label) matching the exact 2,248 master ledger buckets."""
    if pmcid == "PMC12089695":
        return ("benchmark", "Methods Benchmark (Excluded)")
    if st == "W1_IMMUNE_CONTROL" or pmcid == "PMC10560290":
        return ("immune", "Unaffected: Author-Patched")
    if st in ("REPLAYED_SIG_FLIP", "REPLAYED_SHIFT_ONLY", "REPLAYED_ZERO_REPLACED"):
        return ("replayed", "Replayed (Exposed Active)")
    if st == "REPLAYED_NEARMISS":
        return ("control", "Unaffected Workflow Control (Published Safe)")
    if "review_or_tool" in st or st == "REJECTED":
        return ("excluded", "Excluded: Non-DE / Review / Tool")
    if "DUPLICATE" in st.upper():
        return ("excluded", "Excluded: Duplicate Preprint")
    if "W1_SCREENED" in st or st == "SILVER_CANDIDATE":
        return ("excluded", "Excluded: Initial Screening Pool")
    if "BLOCKED" in st.upper() or "NO_BODY_XML" in st:
        return ("blocked", "Blocked: No Open Raw Counts / XML")
    if st == "TRIAGE_IMMUNE_OR_INELIGIBLE:n<7":
        cf = (cross_flag or "").strip().lower()
        if pmcid == "PMC8991457" or cf == "true":
            return ("immune", "Unaffected: Mixed-Contrast (apeglm <7/Cell)")
        if pmcid == "PMC11879013" or cf == "uncertain":
            return ("immune", "Unaffected: Classified <7/Cell (Uncertain)")
        return ("immune", "Unaffected: <7 Replicates/Cell")
    if "ASHR" in st.upper():
        if pmcid == "PMC13717238" or "post-hoc ashr" in (notes or "").lower():
            return ("immune", "Unaffected: Post-Hoc ashr")
        return ("immune", "Unaffected: type='ashr'")
    if "continuous_cov" in st:
        return ("immune", "Unaffected: Continuous Covariate")
    if "paired_only" in st:
        return ("immune", "Unaffected: Paired Design (<7/cell)")
    if "IMMUNE" in st.upper() or "no_lfcshrink" in st or "NO_SHRINKAGE" in st:
        return ("immune", "Unaffected / Immune")
    return ("excluded", "Excluded / Other")


MOSAIC_PMCIDS = [
    # Top 16 (4x4 showstoppers: highest visual impact + flagship venue diversity)
    "PMC9980163",   # Nature (2023)
    "PMC10721793",  # Nature Communications (2023) - Claim Audit spotlight
    "PMC13419425",  # bioRxiv (2026) - largest overall shift
    "PMC8595642",   # Cell Reports (2021)
    "PMC9719521",   # Nature Communications (2022) - ATAC-seq peaks
    "PMC10982989",  # Cell Reports Medicine (2024)
    "PMC12541897",  # Glia (2025) - Claim Audit spotlight (78 flips)
    "PMC11186631",  # eLife (2024)
    "PMC13502177",  # JCI Insight (2026)
    "PMC13678053",  # Translational Oncology (2026) - Claim Audit spotlight
    "PMC9123517",   # IOVS (2022)
    "PMC12357944",  # npj Vaccines (2025)
    "PMC7612252",   # Leukemia (2020)
    "PMC13061324",  # PLOS Computational Biology (2026)
    "PMC12407147",  # Frontiers in Anesthesiology (2024) - Claim Audit
    "PMC10436499",  # Journal of Translational Medicine (2023)
    # Next 20 (completing the 6x6 living wall of 36 studies)
    "PMC12704925",  # Nature (2025, 356 cites)
    "PMC11970547",  # International Journal of Cancer (2024)
    "PMC10814462",  # Cancers (2024)
    "PMC11511894",  # Scientific Reports (2024)
    "PMC12103653",  # MedComm (2025)
    "PMC11801271",  # Briefings in Bioinformatics (2025)
    "PMC9922463",   # Cancer Cell International (2023)
    "PMC13526953",  # Frontiers in Immunology (2026)
    "PMC12403600",  # Mobile DNA (2025) - Claim Audit
    "PMC8829779",   # iScience (2022)
    "PMC12749967",  # Nature Communications (2025)
    "PMC9729884",   # Cell Reports Medicine (2022, 94 cites)
    "PMC7650662",   # Cancers (2020) - Claim Audit spotlight
    "PMC13739945",  # Acta Neuropathologica (2026)
    "PMC10843743",  # Kidney International (2023)
    "PMC11994452",  # Nature Cardiovascular Research (2025)
    "PMC8202013",   # Frontiers in Immunology (2021) - Claim Audit
    "PMC13723727",  # Advanced Science (2026)
    "PMC8977517",   # Cell Reports (2022) - 0 flips, 12 gained DEGs
    "PMC13198548",  # Nature Communications (2026)
    # Next 28 (completing the 8x8 living wall of top 64 active exposed studies)
    "PMC8996906",   # Cancers (2022) - 621 shifts, 182 gained
    "PMC11073506",  # FEBS Open Bio (2024) - 541 shifts
    "PMC9902330",   # Stem Cell Reviews and Reports (2022) - 379 shifts
    "PMC13704336",  # Genes (2026) - 313 shifts
    "PMC12467038",  # Biology (2025) - 253 shifts
    "PMC8834136",   # Cancers (2022) - 175 shifts
    "PMC13713623",  # Frontiers in Cell and Developmental Biology (2026) - 152 shifts
    "PMC10510514",  # ACS Materials Au (2023) - 123 shifts
    "PMC12650030",  # Biomedicines (2025) - 120 shifts
    "PMC9264760",   # Cancers (2022) - 106 shifts
    "PMC11515559",  # Cancer & Metabolism (2024) - 94 shifts
    "PMC12879437",  # Journal of Animal Science and Biotechnology (2026) - 80 shifts
    "PMC10382942",  # Patterns (2023) - 68 shifts
    "PMC8000255",   # Cells (2021) - 57 shifts
    "PMC13510167",  # Bioengineering (2026) - Claim Audit, 54 shifts
    "PMC12312178",  # bioRxiv (2025) - 50 shifts
    "PMC9019032",   # Nature Communications (2022) - 36 shifts
    "PMC12970191",  # Advanced Science (2026) - 34 shifts
    "PMC13286202",  # PLOS ONE (2026) - 33 shifts
    "PMC13140379",  # Journal of Diabetes Research (2026) - 29 shifts
    "PMC13818940",  # iScience (2026) - 28 shifts
    "PMC10502896",  # Pain (2023) - 26 shifts
    "PMC13378363",  # iScience (2026) - 26 shifts
    "PMC12906604",  # Journal of Cutaneous Medicine and Surgery (2025) - 25 shifts, 51 gained
    "PMC7431518",   # Frontiers in Oncology (2020) - 22 shifts
    "PMC12829788",  # PLOS ONE (2026) - 19 shifts
    "PMC9748020",   # Scientific Reports (2022) - 19 shifts
    "PMC13759453",  # Molecular Neurobiology (2026) - rank #64: 17 shifts, 31 gained, 35 flips
]

SHORT_JOURNAL_MAP = {
    "Nature": "Nature",
    "Nature Communications": "Nat. Commun.",
    "Nature Cardiovascular Research": "Nat. Cardiovasc. Res.",
    "Cell Reports": "Cell Reports",
    "Cell Reports Medicine": "Cell Rep. Med.",
    "Glia": "Glia",
    "eLife": "eLife",
    "bioRxiv": "bioRxiv",
    "JCI Insight": "JCI Insight",
    "Translational Oncology": "Transl. Oncol.",
    "Investigative Ophthalmology & Visual Science": "IOVS",
    "npj Vaccines": "npj Vaccines",
    "Leukemia": "Leukemia",
    "PLOS Computational Biology": "PLOS Comp. Biol.",
    "Frontiers in Anesthesiology": "Front. Anesthesiol.",
    "Journal of Translational Medicine": "J. Transl. Med.",
    "International Journal of Cancer": "Int. J. Cancer",
    "Cancers": "Cancers",
    "Scientific Reports": "Sci. Reports",
    "MedComm": "MedComm",
    "Briefings in Bioinformatics": "Brief. Bioinform.",
    "Cancer Cell International": "Cancer Cell Int.",
    "Frontiers in Immunology": "Front. Immunol.",
    "Mobile DNA": "Mobile DNA",
    "iScience": "iScience",
    "Acta Neuropathologica": "Acta Neuropathol.",
    "Kidney International": "Kidney Int.",
    "Advanced Science": "Adv. Science",
    "FEBS Open Bio": "FEBS Open Bio",
    "Stem Cell Reviews and Reports": "Stem Cell Rev.",
    "Genes": "Genes",
    "Biology": "Biology",
    "Frontiers in Cell and Developmental Biology": "Front. Cell Dev.",
    "ACS Materials Au": "ACS Mat. Au",
    "Biomedicines": "Biomedicines",
    "Cancer & Metabolism": "Cancer Metab.",
    "Journal of Animal Science and Biotechnology": "J. Anim. Sci.",
    "Patterns": "Patterns",
    "Cells": "Cells",
    "Bioengineering": "Bioengineering",
    "PLOS ONE": "PLOS ONE",
    "Journal of Diabetes Research": "J. Diabetes Res.",
    "Pain": "Pain",
    "Journal of Cutaneous Medicine and Surgery": "J. Cutan. Med.",
    "Frontiers in Oncology": "Front. Oncol.",
    "Molecular Neurobiology": "Mol. Neurobiol.",
}


def _even_stride(items: list, limit: int) -> list:
    if len(items) <= limit:
        return items
    step = len(items) / float(limit)
    return [items[int(i * step)] for i in range(limit)]


def build_mosaic_data(replayed: list[dict], detail_dir: Path) -> list[dict]:
    """Extract lean, 100%-faithful real volcano trajectories for 64 curated active studies."""
    rmap = {x["id"]: x for x in replayed}
    out = []
    for idx, pm in enumerate(MOSAIC_PMCIDS):
        r = rmap.get(pm)
        jp = detail_dir / f"{pm}.json"
        if not r or not jp.exists():
            raise RuntimeError(f"Missing mosaic study payload for {pm}")
        d = json.loads(jp.read_text(encoding="utf-8"))
        gd = d.get("gene_data") or {}
        y_cap = float(gd.get("volcano_y_cap") or 15.0)
        raw_bg = gd.get("volcano_bg") or []
        raw_genes = gd.get("genes") or []

        # Keep full detail for top 36 (4x4 & 6x6), trim slightly for ranks 37-64 (8x8) to keep JSON compact
        mv_limit = 90 if idx < 36 else 65
        bg_sig_limit = 55 if idx < 36 else 32
        bg_ns_limit = 35 if idx < 36 else 20

        # Partition significant finite-padj moving genes by visual category:
        # kind: 3=crimson flip, 1=teal gained DEG (|LFC|>=1), 2=amber lost DEG (<1), 0=other sig shift
        buckets: dict[int, list[tuple[float, float, float, float, int]]] = {1: [], 2: [], 3: [], 0: []}
        for g in raw_genes:
            flags = int(g[9] or 0)
            if flags & 128:
                continue
            padj, b_lfc, f_lfc = g[2], g[3], g[4]
            if padj is None or b_lfc is None or f_lfc is None:
                continue
            b_f, f_f = float(b_lfc), float(f_lfc)
            if not (math.isfinite(b_f) and math.isfinite(f_f)):
                continue
            y_val = min(y_cap, -math.log10(max(float(padj), 1e-300)))
            ad = abs(f_f - b_f)
            if flags & 1:
                k = 3
            elif flags & 8:
                k = 1
            elif flags & 16:
                k = 2
            else:
                k = 0
            buckets[k].append((ad, b_f, f_f, y_val, k))

        for k in buckets:
            buckets[k].sort(key=lambda t: -t[0])

        # Stratified selection up to mv_limit moving points so flips, gains, and losses all shine
        selected: list[tuple[float, float, float, float, int]] = []
        primary_keys = [1, 3, 2]
        rem_slots = mv_limit
        avail = {k: list(buckets[k]) for k in primary_keys}
        while rem_slots > 0:
            active_k = [k for k in primary_keys if avail[k]]
            if not active_k:
                break
            share = max(1, rem_slots // len(active_k))
            progressed = False
            for k in active_k:
                take = min(share, len(avail[k]), rem_slots)
                if take > 0:
                    selected.extend(avail[k][:take])
                    avail[k] = avail[k][take:]
                    rem_slots -= take
                    progressed = True
            if not progressed:
                break
        if rem_slots > 0 and buckets[0]:
            other_big = [t for t in buckets[0] if t[0] >= 0.35]
            selected.extend(other_big[:rem_slots])

        # Focus each mosaic tile's linear y-cap on the active eruption window (100% faithful linear -log10(padj),
        # capped cleanly like volcano_y_cap so shifted genes fill the full vertical height instead of hugging the floor)
        mv_ys = sorted([t[3] for t in selected])
        if mv_ys:
            p92_mv = mv_ys[min(len(mv_ys) - 1, int(0.92 * (len(mv_ys) - 1)))]
            tile_ym = round(min(y_cap, max(6.5, min(24.0, math.ceil(p92_mv * 1.22)))), 1)
        else:
            tile_ym = round(min(y_cap, 15.0), 1)

        # Robust symmetric xMax (97th percentile of |x|, capped cleanly between 3.5 and 12.0)
        abs_xs = [abs(float(p[0])) for p in raw_bg if p and len(p) >= 2]
        for _, bx, fx, _, _ in selected:
            abs_xs.append(abs(bx))
            abs_xs.append(abs(fx))
        abs_xs.sort()
        p97 = abs_xs[int(0.97 * (len(abs_xs) - 1))] if abs_xs else 4.0
        x_max = round(min(12.0, max(3.5, math.ceil(p97 * 1.15 * 2.0) / 2.0)), 1)

        # Stratified background sample sorted by x for even coverage
        bg_sig = sorted([p for p in raw_bg if p[1] >= 1.301], key=lambda p: p[0])
        bg_ns = sorted([p for p in raw_bg if p[1] < 1.301], key=lambda p: p[0])
        bg_keep = _even_stride(bg_sig, bg_sig_limit) + _even_stride(bg_ns, bg_ns_limit)
        bg_pts = [
            [
                round(max(-x_max, min(x_max, float(p[0]))), 2),
                round(max(0.0, min(tile_ym, float(p[1]))), 2),
            ]
            for p in bg_keep
        ]
        # Draw order: other (0) -> amber (2) -> teal (1) -> crimson (3) on top
        kind_order = {0: 0, 2: 1, 1: 2, 3: 3}
        selected.sort(key=lambda t: (kind_order[t[4]], t[0]))
        mv_pts = [
            [
                round(max(-x_max, min(x_max, bx)), 2),
                round(max(-x_max, min(x_max, fx)), 2),
                round(max(0.0, min(tile_ym, yv)), 2),
                k,
            ]
            for _, bx, fx, yv, k in selected
        ]

        short_j = SHORT_JOURNAL_MAP.get(r["j"], r["j"][:22])
        out.append({
            "id": pm,
            "j": short_j,
            "jf": r["j"],
            "y": r["y"],
            "hd": int(r["hd"] or 0),
            "od": int(r["od"] or 0),
            "fl": int(r["fl"] or 0),
            "d1": int(r["d1"] or 0),
            "xm": x_max,
            "ym": tile_ym,
            "bg": bg_pts,
            "mv": mv_pts,
        })
    return out


def load_all_data():
    master = list(csv.DictReader((DATA / "master_meta_analysis.csv").open(encoding="utf-8")))
    live_rows = list(csv.DictReader((DATA / "live_replayed_studies.csv").open(encoding="utf-8")))
    mag = json.loads((DATA / "per_bundle_shift_magnitudes.json").read_text(encoding="utf-8"))
    pw = json.loads((DATA / "pathway_extended_6db.json").read_text(encoding="utf-8"))["per_bundle"]
    comp = json.loads((DATA / "all190_shift_comparators.json").read_text(encoding="utf-8"))
    cites_snap = json.loads((DATA / "citations_openalex_snapshot.json").read_text(encoding="utf-8"))
    cites_by = cites_snap.get("by_study", {})
    ft_data = json.loads((DATA / "study_feature_types_and_ratios.json").read_text(encoding="utf-8"))
    ft_by = ft_data.get("studies", {})

    # Load per-paper detail JSONs for n_nonsig_d1 & deg_fix_only fallback
    detail_dir = DATA / "paper_details"
    nonsig_map = {}
    deg_fallback = {}
    for p in detail_dir.glob("*.json"):
        try:
            d = json.loads(p.read_text(encoding="utf-8"))
            gd = d.get("gene_data") or {}
            nonsig_map[p.stem] = int(gd.get("n_nonsig_d1") or 0)
            deg_fallback[p.stem] = (int(gd.get("deg_fix_only") or 0), int(gd.get("deg_bug_only") or 0))
        except Exception:
            pass

    replayed = []
    replayed_ids = set()
    for r in live_rows:
        pm = r["pmcid"]
        if pm == "PMC12089695":
            continue
        bid = norm_id(pm)
        replayed_ids.add(pm)
        replayed_ids.add(bid)
        m = mag.get(bid) or mag.get(pm) or {}
        p = pw.get(bid) or pw.get(pm) or {}
        c = cites_by.get(bid) or cites_by.get(pm) or {}
        ft = ft_by.get(pm) or ft_by.get(bid) or {}
        if not ft:
            raise RuntimeError(f"Missing feature type / ratio entry for {pm} ({bid}) in study_feature_types_and_ratios.json")
        is_ctrl = (r["final_status"] == "REPLAYED_NEARMISS")
        mapped = bool(p.get("mapped"))
        fg_chg = sum(int(p.get(f"fg_{d}", {}).get("chg") or 0) for d in ["gobp", "r", "wp", "kleg", "kmed", "h"]) if mapped else None
        ora_chg = sum(int(p.get(f"ora_{d}", {}).get("chg") or 0) for d in ["gobp", "r", "wp", "kleg", "kmed", "h"]) if mapped else None
        hid_deg = int(p.get("deg", {}).get("fix_only") or 0) if mapped else deg_fallback.get(pm, (0, 0))[0]
        orig_deg = int(p.get("deg", {}).get("bug_only") or 0) if mapped else deg_fallback.get(pm, (0, 0))[1]
        ns_d1 = nonsig_map.get(pm, nonsig_map.get(bid, 0))
        d1_val = int(m.get("d1") or 0)
        nsig_val = int(ft.get("nsig") or 0)
        assert int(ft.get("d1") or 0) == d1_val, f"d1 mismatch for {pm}: {ft.get('d1')} vs {d1_val}"
        if nsig_val > 0:
            raw_pct = 100.0 * float(d1_val) / float(nsig_val)
            pct_val = round(raw_pct, 6)
            raw_dec = Decimal(d1_val) * Decimal(100) / Decimal(nsig_val)
            if d1_val > 0 and raw_dec < Decimal("0.01"):
                pct_lbl = "<0.01%"
            elif d1_val > 0 and raw_dec < Decimal("0.1"):
                pct_lbl = f"{raw_dec.quantize(Decimal('0.01'), rounding=ROUND_HALF_UP)}%"
            else:
                pct_lbl = f"{raw_dec.quantize(Decimal('0.1'), rounding=ROUND_HALF_UP)}%"
        else:
            pct_val = None
            pct_lbl = ""
        replayed.append({
            "id": pm,
            "j": clean_journal(r["journal"]),
            "y": int(r["pub_year"]) if (r.get("pub_year") or "").isdigit() else 0,
            "t": clean_title(pm, r.get("title") or pm),
            "doi": (r.get("doi") or "").strip(),
            "ctrl": 1 if is_ctrl else 0,
            "sh": (r.get("shrinkage_type") or "apeglm").split("(")[0].strip(),
            "d1": d1_val,
            "nsig": nsig_val,
            "pct": pct_val,
            "pl": pct_lbl,
            "ft": ("Tumour-tissue ATAC-seq peaks" if pm == "PMC9719521" and str(ft.get("feature_type") or "") == "cfDNA / ATAC-seq peaks" else str(ft.get("feature_type") or "RNA-seq (genes)")),
            "gr": 1 if ft.get("is_gene_rnaseq", True) else 0,
            "ss": int(m.get("ss_d1") or 0),
            "fl": int(m.get("fl") or 0),
            "asig": int(m.get("any_shift_sig") or 0),
            "aall": int(m.get("any_shift") or 0),
            "nsd1": ns_d1,
            "md": round(float(m.get("maxd") or 0.0), 2),
            "hd": hid_deg,
            "od": orig_deg,
            "map": 1 if mapped else 0,
            "fg": fg_chg,
            "ora": ora_chg,
            "c": int(c["cited_by_count"]) if "cited_by_count" in c else None,
            "oa": c.get("openalex_id") or "",
        })

    # Load crosses_n_ge_7 flags from census ledgers for exact uncertain / mixed-contrast labels
    cross_flags = {}
    for fn in (
        "census_417_master_ledger.json",
        "census_3yr_master_ledger.json",
        "census_alltime_master_ledger.json",
        "followup_master_ledger.json",
    ):
        fp = DATA / fn
        if not fp.exists():
            continue
        raw_led = json.loads(fp.read_text(encoding="utf-8"))
        items = raw_led if isinstance(raw_led, list) else (raw_led.get("papers") or raw_led.get("records") or list(raw_led.values()))
        if isinstance(items, dict):
            items = list(items.values())
        for it in items:
            if isinstance(it, dict) and it.get("pmcid") and "crosses_n_ge_7" in it:
                cross_flags[it["pmcid"]] = str(it.get("crosses_n_ge_7"))

    # Compact 2,248 screened ledger for All-Screened lookup tab
    # [pmcid, journal, year, title, cat_key, status_label, has_page (0/1), doi]
    has_page_ids = {p.stem for p in detail_dir.glob("*.json")} | {"PMC10560290"}
    screened = []
    for r in master:
        pm = r["pmcid"].strip()
        cat, lbl = human_screen_status(
            r["final_status"],
            pm,
            cross_flag=cross_flags.get(pm, ""),
            notes=r.get("notes") or "",
        )
        screened.append([
            pm,
            clean_journal(r["journal"]),
            r.get("pub_year") or "",
            clean_title(pm, r.get("title") or pm)[:160],
            cat,
            lbl,
            1 if pm in has_page_ids else 0,
            (r.get("doi") or "").strip(),
        ])

    # Compute exact live metrics for embedded charts
    active = [x for x in replayed if x["ctrl"] == 0]
    act_map = [x for x in active if x["map"] == 1]
    zflip_map = [x for x in act_map if x["fl"] == 0]

    # 6-DB percentages for Tab 2 chart
    dbs = [
        ("gobp", "GO:BP"), ("r", "Reactome"), ("wp", "WikiPathways"),
        ("kleg", "KEGG Legacy"), ("kmed", "KEGG Medicus"), ("h", "Hallmark"),
    ]
    pw_chart = []
    for dk, dlbl in dbs:
        fg_a = 100.0 * sum(pw[norm_id(x["id"])][f"fg_{dk}"]["chg"] > 0 for x in act_map) / len(act_map)
        fg_z = 100.0 * sum(pw[norm_id(x["id"])][f"fg_{dk}"]["chg"] > 0 for x in zflip_map) / len(zflip_map)
        ora_a = 100.0 * sum(pw[norm_id(x["id"])][f"ora_{dk}"]["chg"] > 0 for x in act_map) / len(act_map)
        pw_chart.append({"db": dlbl, "fg": round(fg_a, 1), "zf": round(fg_z, 1), "ora": round(ora_a, 1)})
    pw_chart.append({
        "db": "Any of 6 DBs",
        "fg": round(100.0 * sum((x["fg"] or 0) > 0 for x in act_map) / len(act_map), 1),
        "zf": round(100.0 * sum((x["fg"] or 0) > 0 for x in zflip_map) / len(zflip_map), 1),
        "ora": round(100.0 * sum((x["ora"] or 0) > 0 for x in act_map) / len(act_map), 1),
    })

    # Ordered shift-band synthesis (n=175 active, ordered from most to least shifted)
    active_ranked = sorted(active, key=lambda x: (-x["d1"], -x["asig"], x["id"]))
    slice_defs = [
        ("#1-#25 (254-3,089 shifts)", 0, 25),
        ("#26-#50 (36-253 shifts)", 25, 50),
        ("#51-#80 (9-34 shifts)", 50, 80),
        ("#81-#110 (2-8 shifts)", 80, 110),
        ("#111-#142 (1-2 shifts)", 110, 142),
        ("#143-#175 (0 large shifts)", 142, 175),
    ]
    tier_chart = []
    for sname, a, b in slice_defs:
        xs = active_ranked[a:b]
        mxs = [x for x in xs if x["map"] == 1]
        tier_chart.append({
            "tier": sname,
            "n": len(xs),
            "nm": len(mxs),
            "cites": sum(x["c"] or 0 for x in xs),
            "hd": round(100.0 * sum(x["hd"] > 0 for x in mxs) / len(mxs), 1),
            "pw": round(100.0 * sum(((x["fg"] or 0) > 0 or (x["ora"] or 0) > 0) for x in mxs) / len(mxs), 1),
        })

    # Independent comparator aggregate (no edgeR)
    def agg_c(key, is_auc=False):
        d1c = d1t = flc = flt = 0
        for s in comp.values():
            m = s.get(key) or {}
            if not m.get("ok"):
                continue
            if not is_auc:
                d1c += int(m.get("d1_closer_fixed") or 0)
                d1t += int(m.get("d1_total") or 0)
            flc += int(m.get("flip_agree_fixed") or 0)
            flt += int(m.get("flip_total") or 0)
        return (round(100.0 * d1c / d1t, 1) if d1t else None), (round(100.0 * flc / flt, 1) if flt else None)

    comp_chart = [
        {"m": "Group median expression", "d1": agg_c("cpm_median")[0], "fl": agg_c("cpm_median")[1], "base": 0},
        {"m": "limma-voom (quality weights)", "d1": agg_c("limma_voomqw")[0], "fl": agg_c("limma_voomqw")[1], "base": 0},
        {"m": "limma-voom (TMM standard)", "d1": agg_c("limma_voom")[0], "fl": agg_c("limma_voom")[1], "base": 0},
        {"m": "Wilcoxon rank-sum AUC (flips only)", "d1": None, "fl": agg_c("wilcoxon_auc", True)[1], "base": 0},
        {"m": "CPM arithmetic mean (unreplaced)", "d1": agg_c("raw_mean")[0], "fl": agg_c("raw_mean")[1], "base": 1},
    ]

    summary = {
        "n_screened": len(screened),
        "n_replayed": len(replayed),
        "n_active": len(active),
        "n_ctrl": sum(x["ctrl"] == 1 for x in replayed),
        "n_act_map": len(act_map),
        "n_d1": sum(x["d1"] > 0 for x in active),
        "n_sev": sum(x["d1"] >= 10 for x in active),
        "n_tar": sum(1 <= x["d1"] <= 9 for x in active),
        "n_min": sum(x["d1"] == 0 for x in active),
        "n_hd": sum(x["hd"] > 0 for x in act_map),
        "n_fg": sum((x["fg"] or 0) > 0 for x in act_map),
        "n_ora": sum((x["ora"] or 0) > 0 for x in act_map),
        "n_pw": sum(((x["fg"] or 0) > 0 or (x["ora"] or 0) > 0) for x in act_map),
        "n_zflip_act": sum(x["fl"] == 0 and x["d1"] > 0 for x in active),
        "n_nonsig_only": sum(x["asig"] == 0 and (x["fg"] or 0) > 0 for x in act_map),
        "cites_active": sum(x["c"] or 0 for x in active),
        "cites_d1": sum(x["c"] or 0 for x in active if x["d1"] > 0),
        "cites_pw": sum(x["c"] or 0 for x in act_map if (x["fg"] or 0) > 0 or (x["ora"] or 0) > 0),
        "cites_hd": sum(x["c"] or 0 for x in act_map if x["hd"] > 0),
        "pw_chart": pw_chart,
        "tier_chart": tier_chart,
        "comp_chart": comp_chart,
    }
    mosaic = build_mosaic_data(replayed, detail_dir)
    return replayed, screened, summary, mosaic


CSS = r"""
:root {
  --bg: #FFFFFF;
  --tint: #F8F9FA;
  --ink: #0D0E10;
  --soft: #4B525E;
  --muted: #767D8A;
  --hair: #E2E4E8;
  --rule: #0D0E10;
  --accent: #1D4ED8;
  --accent-bg: #EFF6FF;
  --red: #B91C1C;
  --red-bg: #FEF2F2;
  --amber: #B45309;
  --amber-bg: #FFFBEB;
  --teal: #0F766E;
  --teal-bg: #F0FDFA;
  --green: #15803D;
  --green-bg: #F0FDF4;
  --purple: #6D28D9;
  --purple-bg: #F5F3FF;
  --sans: "Inter", -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
  --mono: "IBM Plex Mono", ui-monospace, SFMono-Regular, Menlo, monospace;
}
* { box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
  margin: 0;
  background: var(--bg);
  color: var(--ink);
  font-family: var(--sans);
  font-size: 16px;
  line-height: 1.58;
  -webkit-font-smoothing: antialiased;
}
#progress-bar {
  position: fixed; top: 0; left: 0; height: 3px; width: 0;
  background: var(--accent); z-index: 200; transition: width 60ms linear;
}
.mast-shell {
  position: sticky; top: 0; z-index: 100;
  background: rgba(255, 255, 255, 0.96);
  backdrop-filter: blur(8px);
  border-bottom: 2px solid var(--rule);
}
.mast {
  max-width: 1180px; margin: 0 auto; padding: 13px 24px;
  display: flex; align-items: center; justify-content: space-between; gap: 16px;
}
.brand {
  display: inline-flex; align-items: baseline; gap: 0;
  font-weight: 800; font-size: 1.08rem; letter-spacing: -0.025em;
  color: var(--ink); text-decoration: none; white-space: nowrap;
}
.brand-dot { color: var(--accent); }
.brand-sub {
  margin-left: 11px; padding-left: 11px; border-left: 1px solid var(--hair);
  font-family: var(--mono); font-size: 0.72rem; font-weight: 500;
  letter-spacing: 0.08em; text-transform: uppercase; color: var(--muted);
}
.nav-links { display: flex; align-items: center; gap: 9px; flex-wrap: nowrap; min-width: 0; overflow-x: auto; max-width: 100%; }
.nav-links a {
  font-size: 0.76rem; font-weight: 500; color: var(--soft);
  text-decoration: none; white-space: nowrap; transition: color 120ms;
}
.nav-links a:hover { color: var(--accent); }
.hero-meta-bar {
  display: flex; flex-wrap: wrap; align-items: center; gap: 6px 11px;
  margin: -6px 0 18px; padding: 8px 13px;
  background: var(--tint); border: 1px solid var(--hair); border-left: 3px solid var(--accent);
  font-family: var(--mono); font-size: 0.72rem; color: var(--soft);
}
.hero-meta-bar a {
  color: var(--accent); font-weight: 600; text-decoration: none;
}
.hero-meta-bar a:hover { text-decoration: underline; }
.hero-meta-sep { color: var(--hair); }
.wrap { max-width: 1180px; margin: 0 auto; padding: 34px 24px 64px; }
.kicker {
  display: inline-flex; align-items: center; gap: 8px;
  font-family: var(--mono); font-size: 0.74rem; font-weight: 500;
  letter-spacing: 0.06em; text-transform: uppercase; color: var(--accent);
  margin-bottom: 12px;
}
.kicker-sq { width: 8px; height: 8px; background: var(--accent); display: inline-block; }
h1 {
  font-size: clamp(1.95rem, 3.6vw, 2.8rem);
  font-weight: 800; letter-spacing: -0.03em; line-height: 1.12;
  margin: 0 0 16px; max-width: 920px;
}
.hero-story {
  max-width: 860px; margin: 0 0 24px;
}
.hero-story p {
  font-size: 0.97rem; line-height: 1.66; color: #262E3A;
  margin: 0 0 13px;
}
.hero-story p:first-child {
  font-size: 1.04rem; color: #141923;
}
.hero-story p:last-child { margin-bottom: 0; }
.hero-story a { color: var(--accent); text-decoration: none; border-bottom: 1px solid rgba(29, 78, 216, 0.28); }
.hero-story a:hover { border-bottom-color: var(--accent); }
.hero-story code {
  font-family: var(--mono); font-size: 0.85em;
  background: var(--tint); padding: 1px 4px; border-radius: 2px;
}
.hero-actions {
  display: flex; gap: 10px; flex-wrap: nowrap; align-items: stretch;
  margin: 0 0 24px; max-width: 1020px;
}
.hero-search {
  flex: 1 1 280px; min-width: 220px; padding: 11px 15px; font-family: var(--sans); font-size: 0.94rem;
  border: 2px solid var(--ink); border-radius: 3px; background: #fff; color: var(--ink);
  outline: none;
}
.hero-search:focus { border-color: var(--accent); box-shadow: 0 0 0 3px rgba(29, 78, 216, 0.12); }
.btn-primary {
  display: inline-flex; align-items: center; gap: 6px;
  padding: 11px 18px; background: var(--accent); color: #fff;
  font-weight: 600; font-size: 0.9rem; border-radius: 3px; text-decoration: none;
  border: 2px solid var(--accent); white-space: nowrap; cursor: pointer;
}
.btn-primary:hover { background: #1E40AF; border-color: #1E40AF; }
.btn-ghost {
  display: inline-flex; align-items: center; gap: 6px;
  padding: 11px 16px; background: #fff; color: var(--ink);
  font-weight: 600; font-size: 0.88rem; border-radius: 3px; text-decoration: none;
  border: 2px solid var(--hair); white-space: nowrap; cursor: pointer;
}
.btn-ghost:hover { border-color: var(--ink); }

.kpi-grid {
  display: grid; grid-template-columns: repeat(4, 1fr); gap: 14px; margin: 0 0 34px;
}
.kpi {
  border: 1px solid var(--hair); border-top: 3px solid var(--ink);
  padding: 15px 16px; background: #fff;
}
.kpi.k-red { border-top-color: var(--red); }
.kpi.k-blue { border-top-color: var(--accent); }
.kpi.k-teal { border-top-color: var(--teal); }
.kpi .lbl {
  font-family: var(--mono); font-size: 0.7rem; font-weight: 500;
  letter-spacing: 0.06em; text-transform: uppercase; color: var(--muted);
}
.kpi .val {
  font-size: 2rem; font-weight: 800; letter-spacing: -0.03em; line-height: 1.15;
  margin: 5px 0 4px; color: var(--ink); font-variant-numeric: tabular-nums;
}
.kpi.k-red .val { color: var(--red); }
.kpi.k-blue .val { color: var(--accent); }
.kpi.k-teal .val { color: var(--teal); }
.kpi-pair {
  display: flex; align-items: flex-start; gap: 12px;
  margin: 5px 0 6px; font-variant-numeric: tabular-nums;
}
.kpi-pair-item { display: flex; flex-direction: column; }
.kpi-pair-item + .kpi-pair-item { padding-left: 12px; border-left: 1px solid var(--hair); }
.kpi-pair-num {
  font-size: 1.55rem; font-weight: 800; letter-spacing: -0.03em; line-height: 1.1;
}
.kpi-pair-lbl {
  font-family: var(--mono); font-size: 0.68rem; font-weight: 600;
  text-transform: uppercase; letter-spacing: 0.04em; margin-top: 2px;
}
.kpi-pair-item.k-gain .kpi-pair-num, .kpi-pair-item.k-gain .kpi-pair-lbl { color: var(--teal); }
.kpi-pair-item.k-loss .kpi-pair-num, .kpi-pair-item.k-loss .kpi-pair-lbl { color: var(--amber); }
.kpi .sub { font-size: 0.78rem; color: var(--soft); line-height: 1.4; }

section.sec { padding-top: 30px; margin-top: 28px; border-top: 1px solid var(--hair); }
section.sec h2 {
  font-size: 1.38rem; font-weight: 800; letter-spacing: -0.025em;
  margin: 0 0 6px; display: flex; align-items: baseline; flex-wrap: wrap; gap: 10px;
}
section.sec h2 small {
  font-size: 0.82rem; font-weight: 500; color: var(--muted); letter-spacing: 0;
}
.sec-lead { font-size: 0.92rem; color: var(--soft); margin: 0 0 16px; max-width: 880px; }

.mode-bar {
  display: flex; align-items: center; justify-content: space-between; flex-wrap: wrap;
  gap: 10px; margin-bottom: 12px;
}
.seg-tabs { display: inline-flex; border: 1.5px solid var(--ink); border-radius: 3px; overflow: hidden; }
.seg-tab {
  padding: 8px 14px; font-family: var(--sans); font-size: 0.84rem; font-weight: 600;
  background: #fff; color: var(--soft); border: 0; cursor: pointer;
}
.seg-tab.active { background: var(--ink); color: #fff; }
.seg-tab + .seg-tab { border-left: 1px solid var(--hair); }

.controls {
  display: flex; gap: 8px; flex-wrap: wrap; align-items: center; margin-bottom: 10px;
  max-width: 100%; min-width: 0;
}
.controls input[type="search"], .controls select {
  padding: 8px 11px; font-family: var(--sans); font-size: 0.84rem;
  border: 1px solid var(--hair); border-radius: 3px; background: #fff; color: var(--ink);
  max-width: 100%; min-width: 0;
}
.controls input[type="search"] { flex: 1 1 260px; }
.pill-bar { display: flex; gap: 6px; flex-wrap: wrap; }
.pill {
  padding: 6px 10px; font-family: var(--sans); font-size: 0.78rem; font-weight: 600;
  border: 1px solid var(--hair); background: #fff; color: var(--soft);
  border-radius: 3px; cursor: pointer; transition: all 120ms;
}
.pill:hover { border-color: var(--ink); color: var(--ink); }
.pill.active { background: var(--ink); border-color: var(--ink); color: #fff; }
.chips-row {
  display: flex; gap: 6px; flex-wrap: wrap; align-items: center;
  margin: 0 0 12px; font-size: 0.78rem; color: var(--muted);
}
.chip {
  padding: 4px 9px; font-family: var(--mono); font-size: 0.73rem;
  background: var(--tint); border: 1px solid var(--hair); border-radius: 3px;
  color: var(--ink); cursor: pointer; text-decoration: none;
}
.chip:hover { border-color: var(--accent); color: var(--accent); background: var(--accent-bg); }

.status-bar {
  display: flex; align-items: center; justify-content: space-between;
  font-size: 0.8rem; color: var(--muted); margin: 6px 0 8px; flex-wrap: wrap; gap: 8px;
}
.ctrl-banner {
  display: none;
  background: var(--green-bg);
  border: 1px solid #BBF7D0;
  border-left: 3.5px solid var(--green);
  color: #14532D;
  padding: 11px 14px;
  font-size: 0.85rem;
  line-height: 1.5;
  margin: 0 0 10px;
  border-radius: 2px;
}
.ctrl-banner code {
  font-family: var(--mono);
  font-size: 0.82em;
  background: rgba(21, 128, 61, 0.09);
  padding: 1px 4px;
  border-radius: 2px;
}
.tbl-wrap {
  border: 1px solid var(--hair); overflow-x: auto; background: #fff;
}
table { width: 100%; border-collapse: collapse; font-size: 0.84rem; }
th {
  background: var(--tint); border-bottom: 1.5px solid var(--ink);
  padding: 8px 8px; text-align: left; font-family: var(--mono);
  font-size: 0.7rem; font-weight: 600; text-transform: uppercase;
  letter-spacing: 0.03em; color: var(--soft); white-space: nowrap;
}
td { padding: 8px 8px; border-bottom: 1px solid #EEF0F3; vertical-align: top; }
tr:hover td { background: #FAFBFD; }
th.num, td.num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
table.comp-tbl { table-layout: fixed; width: 100%; }
table.comp-tbl th { white-space: normal; line-height: 1.25; vertical-align: bottom; }
table.comp-tbl th.num, table.comp-tbl td.num { padding-left: 6px; padding-right: 6px; }
table.comp-tbl col.c-paper { width: auto; }
table.comp-tbl col.c-year { width: 52px; }
table.comp-tbl col.c-cite { width: 62px; }
table.comp-tbl col.c-d1 { width: 92px; }
table.comp-tbl col.c-gain { width: 92px; }
table.comp-tbl col.c-fg { width: 70px; }
table.comp-tbl col.c-ora { width: 68px; }
table.comp-tbl col.c-act { width: 94px; }
table.comp-tbl col.cs-paper { width: auto; }
table.comp-tbl col.cs-journal { width: 185px; }
table.comp-tbl col.cs-year { width: 56px; }
table.comp-tbl col.cs-status { width: 220px; }
table.comp-tbl col.cs-act { width: 94px; }
table.comp-tbl td { overflow-wrap: break-word; }
.paper-title { font-weight: 600; color: var(--ink); line-height: 1.35; }
.paper-meta {
  font-size: 0.75rem; color: var(--muted); margin-top: 3px; font-family: var(--mono);
  display: flex; flex-wrap: wrap; align-items: center; gap: 4px 6px; line-height: 1.35;
}
.tag {
  display: inline-block; padding: 2px 6px; font-family: var(--mono);
  font-size: 0.68rem; font-weight: 500; border-radius: 2px; border: 1px solid var(--hair);
  white-space: nowrap;
}
.t-sev { background: var(--red-bg); color: var(--red); border-color: #FECACA; }
.t-tar { background: var(--amber-bg); color: var(--amber); border-color: #FDE68A; }
.t-hid { background: var(--accent-bg); color: var(--accent); border-color: #BFDBFE; }
.t-ns  { background: var(--teal-bg); color: var(--teal); border-color: #99F6E4; }
.t-ok  { background: var(--green-bg); color: var(--green); border-color: #BBF7D0; }
.t-blk { background: var(--tint); color: var(--soft); }
.t-ft  { background: #F1F5F9; color: #334155; border-color: #CBD5E1; font-weight: 600; }
.pct-sub { font-size: 0.68rem; color: var(--muted); font-family: var(--mono); margin-top: 1px; cursor: help; }
.lost-sub { font-size: 0.68rem; color: var(--amber); font-family: var(--mono); margin-top: 1px; }
.inspect-link {
  display: inline-block; padding: 4px 8px; font-size: 0.74rem; font-weight: 600;
  color: var(--accent); border: 1px solid #BFDBFE; background: var(--accent-bg);
  border-radius: 3px; text-decoration: none; white-space: nowrap;
}
.inspect-link:hover { background: var(--accent); color: #fff; border-color: var(--accent); }
.case-link {
  display: inline-block; padding: 4px 8px; font-size: 0.74rem; font-weight: 600;
  color: var(--ink); border: 1px solid #CBD5E1; background: var(--tint);
  border-radius: 3px; text-decoration: none; white-space: nowrap;
}
.case-link:hover { background: var(--ink); color: #fff; border-color: var(--ink); }
.mag-callout-grid {
  display: grid; grid-template-columns: repeat(4, 1fr); gap: 10px; margin: 0 0 16px;
}
.mag-pill {
  border: 1px solid var(--hair); border-top: 3px solid var(--accent);
  background: var(--tint); padding: 10px 12px;
}
.mag-pill.mp-teal { border-top-color: var(--teal); }
.mag-pill.mp-amber { border-top-color: var(--amber); }
.mag-pill.mp-red { border-top-color: var(--red); }
.mag-pill .mp-lbl {
  font-family: var(--mono); font-size: 0.66rem; font-weight: 600;
  text-transform: uppercase; letter-spacing: 0.04em; color: var(--muted);
}
.mag-pill .mp-val {
  font-size: 1.18rem; font-weight: 800; letter-spacing: -0.02em;
  color: var(--ink); margin: 3px 0 2px; font-variant-numeric: tabular-nums;
}
.mag-pill .mp-sub { font-size: 0.74rem; color: var(--soft); line-height: 1.38; }

.code-card {
  background: #0D0E10; color: #F1F5F9; border-radius: 4px;
  padding: 18px 20px; position: relative; margin: 12px 0;
}
.code-card pre {
  margin: 0; overflow-x: auto; font-family: var(--mono);
  font-size: 0.8rem; line-height: 1.55;
}
.btn-copy {
  position: absolute; top: 12px; right: 12px;
  padding: 5px 10px; font-family: var(--mono); font-size: 0.74rem;
  background: #1E293B; color: #E2E8F0; border: 1px solid #334155;
  border-radius: 3px; cursor: pointer;
}
.btn-copy:hover { background: var(--accent); border-color: var(--accent); color: #fff; }
.note-box {
  background: var(--tint); border: 1px solid var(--hair); border-left: 3.5px solid var(--accent);
  padding: 13px 16px; font-size: 0.87rem; color: var(--soft); margin: 12px 0;
}

.ev-tabs { display: flex; gap: 6px; flex-wrap: wrap; margin-bottom: 14px; }
.ev-panel { display: none; }
.ev-panel.active { display: block; }
.grid-2 { display: grid; grid-template-columns: 1fr 1fr; gap: 18px; }
.grid-3 { display: grid; grid-template-columns: repeat(3, 1fr); gap: 16px; }
.card {
  border: 1px solid var(--hair); padding: 18px; background: #fff;
}
.card.c-green { border-top: 3px solid var(--green); }
.card.c-red { border-top: 3px solid var(--red); }
.card.c-blue { border-top: 3px solid var(--accent); }
.card.c-amber { border-top: 3px solid var(--amber); }
.card ul { margin: 8px 0 0; padding-left: 18px; font-size: 0.85rem; color: var(--soft); }
.card ul li { margin-bottom: 6px; }
.card h3 {
  font-size: 0.98rem; font-weight: 700; margin: 0 0 4px; letter-spacing: -0.01em;
}
.card .card-sub { font-size: 0.8rem; color: var(--muted); margin: 0 0 14px; }
.pager {
  display: flex; align-items: center; justify-content: space-between;
  flex-wrap: wrap; gap: 10px; margin-top: 12px;
  font-size: 0.82rem; color: var(--soft);
}
.pager-btns { display: flex; align-items: center; gap: 8px; }
.pager-btn {
  padding: 6px 13px; font-family: var(--sans); font-size: 0.8rem; font-weight: 600;
  border: 1.5px solid var(--ink); background: #fff; color: var(--ink);
  border-radius: 3px; cursor: pointer; transition: all 120ms;
}
.pager-btn:hover:not(:disabled) { background: var(--ink); color: #fff; }
.pager-btn:disabled { opacity: 0.35; cursor: not-allowed; border-color: var(--hair); color: var(--muted); }
.pager-info { font-family: var(--mono); font-size: 0.76rem; color: var(--muted); }
.legend-row {
  display: flex; flex-wrap: wrap; gap: 14px; margin: 0 0 14px;
  font-size: 0.79rem; color: var(--soft);
}
.legend-item { display: inline-flex; align-items: center; gap: 6px; font-weight: 600; }
.legend-swatch { width: 11px; height: 11px; border-radius: 2px; display: inline-block; }
.pw-row { margin-bottom: 13px; }
.pw-row.pw-total {
  margin-top: 15px; padding-top: 13px; border-top: 1.5px solid var(--ink); margin-bottom: 4px;
}
.pw-title { font-size: 0.84rem; font-weight: 700; color: var(--ink); margin-bottom: 5px; }
.pw-bar-line {
  display: grid; grid-template-columns: 44px 1fr 48px; align-items: center; gap: 8px;
  margin-bottom: 4px;
}
.pw-bar-lbl { font-family: var(--mono); font-size: 0.7rem; font-weight: 600; color: var(--muted); text-transform: uppercase; }
.pw-bar-val { font-family: var(--mono); font-size: 0.76rem; font-weight: 600; text-align: right; color: var(--ink); font-variant-numeric: tabular-nums; }
.bar-row { margin-bottom: 11px; }
.bar-head {
  display: flex; justify-content: space-between; font-size: 0.8rem; margin-bottom: 3px;
}
.bar-track {
  height: 10px; background: #F1F5F9; border-radius: 2px; overflow: hidden;
  display: flex;
}
.bar-fill { height: 100%; }
footer {
  margin-top: 44px; padding-top: 18px; border-top: 2px solid var(--rule);
  font-size: 0.8rem; color: var(--muted);
  display: flex; justify-content: space-between; flex-wrap: wrap; gap: 10px;
}
footer a { color: var(--soft); text-decoration: none; }
footer a:hover { color: var(--accent); }
.author-note {
  background: var(--tint); border: 1px solid var(--hair); border-left: 3.5px solid var(--ink);
  padding: 14px 18px; font-size: 0.88rem; line-height: 1.62; color: var(--soft);
  margin: 0 0 10px;
}
.author-note strong { color: var(--ink); }
.story-grid {
  display: grid; grid-template-columns: 1fr 1fr; gap: 18px; margin-top: 14px;
}
.story-card {
  border: 1px solid var(--hair); border-top: 3px solid var(--ink);
  padding: 18px 20px; background: #fff;
}
.story-card.s-blue { border-top-color: var(--accent); }
.story-card.s-teal { border-top-color: var(--teal); }
.story-card.s-amber { border-top-color: var(--amber); }
.story-card.s-red { border-top-color: var(--red); }
.story-num {
  font-family: var(--mono); font-size: 0.7rem; font-weight: 600;
  letter-spacing: 0.06em; text-transform: uppercase; color: var(--muted);
  margin-bottom: 4px;
}
.story-card h3 {
  font-size: 1.04rem; font-weight: 800; letter-spacing: -0.015em;
  margin: 0 0 8px; color: var(--ink); line-height: 1.3;
}
.story-card p {
  font-size: 0.89rem; line-height: 1.62; color: var(--soft); margin: 0 0 10px;
}
.story-card p:last-child { margin-bottom: 0; }
.story-card a { color: var(--accent); font-weight: 600; text-decoration: none; }
.story-card a:hover { text-decoration: underline; }
.claim-strip {
  display: grid; grid-template-columns: repeat(3, 1fr); gap: 14px; margin: 0 0 18px;
}
.claim-stat {
  border: 1px solid var(--hair); border-top: 3px solid var(--ink);
  padding: 13px 15px; background: #fff;
}
.claim-stat.cs-green { border-top-color: var(--green); }
.claim-stat.cs-red { border-top-color: var(--red); }
.claim-stat.cs-amber { border-top-color: var(--amber); }
.claim-stat .lbl {
  font-family: var(--mono); font-size: 0.69rem; font-weight: 600;
  letter-spacing: 0.05em; text-transform: uppercase; color: var(--muted);
}
.claim-stat .val {
  font-size: 1.5rem; font-weight: 800; letter-spacing: -0.025em; line-height: 1.15;
  margin: 4px 0 3px; color: var(--ink); font-variant-numeric: tabular-nums;
}
.claim-stat.cs-green .val { color: var(--green); }
.claim-stat.cs-red .val { color: var(--red); }
.claim-stat.cs-amber .val { color: var(--amber); }
.claim-stat .sub { font-size: 0.78rem; color: var(--soft); line-height: 1.4; }
.claim-list { margin: 10px 0 0; padding-left: 18px; font-size: 0.85rem; color: var(--soft); }
.claim-list li { margin-bottom: 8px; line-height: 1.52; }
.claim-list li:last-child { margin-bottom: 0; }
.claim-list a { color: var(--accent); font-weight: 600; text-decoration: none; }
.claim-list a:hover { text-decoration: underline; }
.claim-list code {
  font-family: var(--mono); font-size: 0.84em;
  background: var(--tint); padding: 1px 4px; border-radius: 2px;
}

/* ---- Live Animated Volcano Wall (#mosaic) ---- */
.mosaic-toolbar {
  display: flex; align-items: center; justify-content: space-between;
  flex-wrap: wrap; gap: 12px;
  padding: 12px 15px;
  background: var(--tint);
  border: 1px solid var(--hair);
  border-top: 2.5px solid var(--ink);
  margin-bottom: 10px;
}
.mosaic-left {
  display: flex; align-items: center; gap: 10px; flex-wrap: wrap;
}
.mosaic-play-btn {
  display: inline-flex; align-items: center; justify-content: center; gap: 6px;
  min-width: 90px;
  padding: 7px 13px;
  font-family: var(--sans); font-size: 0.82rem; font-weight: 700;
  background: var(--ink); color: #fff;
  border: 1.5px solid var(--ink); border-radius: 3px; cursor: pointer;
  transition: background 120ms, border-color 120ms;
}
.mosaic-play-btn:hover { background: var(--accent); border-color: var(--accent); }
.mosaic-scrub-wrap {
  display: flex; align-items: center; gap: 10px; flex: 1 1 280px; min-width: 240px;
}
.mosaic-end-lbl {
  font-family: var(--mono); font-size: 0.71rem; font-weight: 600;
  color: var(--soft); white-space: nowrap; cursor: pointer; user-select: none;
}
.mosaic-end-lbl:hover { color: var(--accent); }
.mosaic-slider {
  flex: 1 1 auto; min-width: 110px;
  accent-color: var(--accent); cursor: pointer; height: 6px;
}
.mosaic-state-pill {
  display: inline-flex; align-items: center; gap: 7px;
  padding: 5px 11px; border-radius: 3px;
  font-family: var(--mono); font-size: 0.73rem; font-weight: 600;
  border: 1px solid var(--hair); background: #fff; color: var(--ink);
  white-space: nowrap; font-variant-numeric: tabular-nums;
}
.mosaic-state-dot {
  width: 8px; height: 8px; border-radius: 50%; display: inline-block;
  background: var(--amber);
}
.mosaic-state-pill.st-orig { background: var(--amber-bg); border-color: #FDE68A; color: #92400E; }
.mosaic-state-pill.st-orig .mosaic-state-dot { background: #D97706; }
.mosaic-state-pill.st-morph { background: var(--accent-bg); border-color: #BFDBFE; color: #1E40AF; }
.mosaic-state-pill.st-morph .mosaic-state-dot { background: var(--accent); }
.mosaic-state-pill.st-pat { background: var(--teal-bg); border-color: #99F6E4; color: #115E59; }
.mosaic-state-pill.st-pat .mosaic-state-dot { background: var(--teal); }

.mosaic-legend {
  display: flex; align-items: center; justify-content: space-between;
  flex-wrap: wrap; gap: 10px;
  margin: 0 0 12px; font-size: 0.75rem; color: var(--soft);
}
.mosaic-legend-items { display: flex; flex-wrap: wrap; gap: 12px; align-items: center; }
.mosaic-leg-item { display: inline-flex; align-items: center; gap: 5px; font-weight: 500; }
.mosaic-dot { width: 9px; height: 9px; border-radius: 50%; display: inline-block; }
.mosaic-hint { font-family: var(--mono); font-size: 0.7rem; color: var(--muted); white-space: nowrap; }

.mosaic-grid {
  display: grid; gap: 9px;
}
.mosaic-grid.g8 { grid-template-columns: repeat(8, minmax(0, 1fr)); gap: 6px; }
.mosaic-grid.g6 { grid-template-columns: repeat(6, minmax(0, 1fr)); }
.mosaic-grid.g4 { grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 12px; }
.mosaic-tile {
  display: flex; flex-direction: column;
  background: #fff;
  border: 1px solid var(--hair);
  border-radius: 3px;
  text-decoration: none; color: inherit;
  overflow: hidden;
  transition: border-color 140ms, box-shadow 140ms, transform 140ms;
}
.mosaic-tile:hover, .mosaic-tile:focus-visible {
  border-color: var(--accent);
  box-shadow: 0 4px 14px rgba(29, 78, 216, 0.13);
  transform: translateY(-1px);
  outline: none;
}
.mt-head {
  padding: 6px 7px 5px;
  border-bottom: 1px solid #F1F5F9;
  background: #FCFDFF;
}
.mt-top {
  display: flex; align-items: center; justify-content: space-between; gap: 4px;
}
.mt-id {
  font-family: var(--mono); font-size: 0.67rem; font-weight: 700;
  color: var(--ink); letter-spacing: -0.02em; white-space: nowrap;
  overflow: hidden; text-overflow: ellipsis;
}
.mt-badge {
  font-family: var(--mono); font-size: 0.61rem; font-weight: 700;
  color: var(--teal); background: var(--teal-bg);
  border: 1px solid #99F6E4; border-radius: 2px;
  padding: 1px 4px; white-space: nowrap; font-variant-numeric: tabular-nums;
}
.mt-sub {
  display: flex; align-items: center; justify-content: space-between; gap: 4px;
  margin-top: 2px;
}
.mt-j {
  font-size: 0.67rem; font-style: italic; color: var(--soft);
  white-space: nowrap; overflow: hidden; text-overflow: ellipsis;
}
.mt-fl {
  font-family: var(--mono); font-size: 0.6rem; color: var(--muted);
  white-space: nowrap; font-variant-numeric: tabular-nums;
}
.mt-fl.has-fl { color: var(--red); }
.mosaic-grid.g8 .mt-head { padding: 4px 5px 4px; }
.mosaic-grid.g8 .mt-id { font-size: 0.60rem; letter-spacing: -0.03em; }
.mosaic-grid.g8 .mt-badge { font-size: 0.56rem; padding: 1px 3px; }
.mosaic-grid.g8 .mt-j { font-size: 0.59rem; }
.mosaic-grid.g8 .mt-fl { font-size: 0.55rem; }
.mosaic-grid.g4 .mt-head { padding: 8px 10px 6px; }
.mosaic-grid.g4 .mt-id { font-size: 0.76rem; }
.mosaic-grid.g4 .mt-badge { font-size: 0.68rem; padding: 1px 6px; }
.mosaic-grid.g4 .mt-j { font-size: 0.75rem; }
.mosaic-grid.g4 .mt-fl { font-size: 0.67rem; }

.mt-canvas-wrap {
  position: relative; width: 100%; background: #fff;
}
.mosaic-grid.g8 .mt-canvas-wrap { height: 86px; }
.mosaic-grid.g6 .mt-canvas-wrap { height: 112px; }
.mosaic-grid.g4 .mt-canvas-wrap { height: 158px; }
.mt-canvas {
  display: block; width: 100%; height: 100%;
}

/* ---- Expanded Published Claims Section (#claims) ---- */
.why-survived {
  background: var(--green-bg);
  border: 1px solid #BBF7D0;
  border-left: 4px solid var(--green);
  padding: 16px 18px;
  margin: 0 0 22px;
}
.why-survived h3 {
  font-size: 0.98rem; font-weight: 800; color: #14532D;
  margin: 0 0 6px; letter-spacing: -0.01em;
}
.why-survived > p {
  font-size: 0.87rem; color: #166534; margin: 0 0 12px; line-height: 1.56;
}
.why-grid {
  display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px;
}
.why-item {
  background: rgba(255, 255, 255, 0.85);
  border: 1px solid #DCFCE7;
  padding: 10px 12px; border-radius: 2px;
  font-size: 0.8rem; line-height: 1.48; color: #1F2937;
}
.why-item strong {
  display: block; font-size: 0.81rem; color: #14532D; margin-bottom: 3px;
}
.why-item code {
  font-family: var(--mono); font-size: 0.82em;
  background: rgba(21, 128, 61, 0.08); padding: 1px 3px; border-radius: 2px;
}

.claims-subhead {
  font-size: 1.04rem; font-weight: 800; letter-spacing: -0.015em;
  margin: 22px 0 6px; color: var(--ink);
  display: flex; align-items: baseline; flex-wrap: wrap; gap: 8px;
}
.claims-subhead small {
  font-size: 0.8rem; font-weight: 500; color: var(--muted); letter-spacing: 0;
}

.spotlight-grid {
  display: grid; grid-template-columns: repeat(3, 1fr); gap: 16px;
  margin: 10px 0 24px;
}
.spot-card {
  display: flex; flex-direction: column;
  border: 1px solid var(--hair); border-top: 3.5px solid var(--ink);
  background: #fff; padding: 16px 17px 14px;
}
.spot-card.sc-red { border-top-color: var(--red); }
.spot-card.sc-amber { border-top-color: var(--amber); }
.spot-meta {
  display: flex; align-items: center; justify-content: space-between; gap: 6px;
  flex-wrap: wrap; margin-bottom: 6px;
}
.spot-pmcid {
  font-family: var(--mono); font-size: 0.74rem; font-weight: 700;
  color: var(--ink);
}
.spot-pmid {
  font-weight: 500; color: var(--muted); font-size: 0.68rem;
}
.spot-venue {
  font-size: 0.76rem; color: var(--muted); margin-bottom: 8px;
}
.spot-card h4 {
  font-size: 0.96rem; font-weight: 800; letter-spacing: -0.015em;
  margin: 0 0 8px; color: var(--ink); line-height: 1.32;
}
.spot-delta {
  font-family: var(--mono); font-size: 0.74rem; font-weight: 600;
  padding: 5px 8px; border-radius: 2px; margin: 0 0 10px;
  background: var(--tint); border: 1px solid var(--hair); color: var(--ink);
  line-height: 1.4;
}
.spot-card.sc-red .spot-delta { background: var(--red-bg); border-color: #FECACA; color: #991B1B; }
.spot-card.sc-amber .spot-delta { background: var(--amber-bg); border-color: #FDE68A; color: #92400E; }
.spot-card p {
  font-size: 0.83rem; line-height: 1.56; color: var(--soft); margin: 0 0 10px;
}
.spot-card p code {
  font-family: var(--mono); font-size: 0.83em;
  background: var(--tint); padding: 1px 4px; border-radius: 2px;
}
.spot-foot {
  margin-top: auto; padding-top: 9px; border-top: 1px solid #F1F5F9;
  display: flex; flex-direction: column; gap: 7px;
}
.spot-foot-note {
  font-family: var(--mono); font-size: 0.69rem; color: var(--muted);
}
.spot-links {
  display: flex; flex-wrap: wrap; gap: 6px; align-items: center;
}

.claims-tbl { table-layout: fixed; width: 100%; }
.claims-tbl th { white-space: normal; line-height: 1.25; vertical-align: bottom; }
.claims-tbl td { font-size: 0.8rem; line-height: 1.44; overflow-wrap: break-word; }
.claims-tbl code {
  font-family: var(--mono); font-size: 0.83em;
  background: var(--tint); padding: 1px 4px; border-radius: 2px;
}
.claims-pm-link {
  font-family: var(--mono); font-weight: 700; color: var(--accent);
  text-decoration: none; white-space: nowrap;
}
.claims-pm-link:hover { text-decoration: underline; }
.claims-actions {
  display: flex; flex-direction: column; gap: 5px; align-items: flex-start;
}
.claims-actions a { font-size: 0.71rem; padding: 3px 7px; }

@media (max-width: 1099px) {
  .mosaic-grid.g8 { grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 8px; }
  .mosaic-grid.g6 { grid-template-columns: repeat(4, minmax(0, 1fr)); }
  .spotlight-grid { grid-template-columns: repeat(2, 1fr); }
  .why-grid, .mag-callout-grid { grid-template-columns: repeat(2, 1fr); }
}
@media (max-width: 900px) {
  .mast { flex-wrap: wrap; padding: 11px 16px; gap: 8px; }
  .kpi-grid { grid-template-columns: repeat(2, 1fr); }
  .grid-2, .grid-3, .sim-grid, .story-grid, .claim-strip, .spotlight-grid, .why-grid, .mag-callout-grid { grid-template-columns: 1fr; }
  .mosaic-grid.g8, .mosaic-grid.g6, .mosaic-grid.g4 { grid-template-columns: repeat(2, minmax(0, 1fr)); }
  .hero-actions { flex-wrap: wrap; }
  .brand-sub { display: none; }
  table.comp-tbl, table.claims-tbl { min-width: 780px; }
}
@media (max-width: 560px) {
  .kpi-grid { grid-template-columns: 1fr; }
  .mosaic-grid.g8, .mosaic-grid.g6, .mosaic-grid.g4 { grid-template-columns: 1fr; }
  .nav-links { gap: 10px; font-size: 0.78rem; }
}
"""


def build_html(replayed, screened, summary, mosaic, is_whetstone: bool) -> str:
    paper_base = "papers/" if is_whetstone else "https://whetstone.com.au/deseq2/papers/"
    paper_html_href = "meta-analysis.html" if is_whetstone else "https://whetstone.com.au/deseq2/meta-analysis"
    part1_href = "./" if is_whetstone else "https://whetstone.com.au/deseq2/"
    part1_attrs = "" if is_whetstone else ' target="_blank" rel="noopener"'
    pdf_href = "DESeq2_AllTime_MetaAnalysis.pdf"
    head_extra = ""
    brand_href = "/" if is_whetstone else "#top"
    if is_whetstone:
        head_extra = (
            '<link rel="canonical" href="https://whetstone.com.au/deseq2/compendium">\n'
            '<meta property="og:url" content="https://whetstone.com.au/deseq2/compendium">\n'
            '<meta property="og:type" content="website">\n'
            '<meta property="og:title" content="DESeq2 lfcShrink() All-Time Meta-Analysis &amp; Compendium | Whetstone">\n'
            '<link rel="icon" href="/favicon.svg" type="image/svg+xml">\n'
            '<style>\n'
            '  @font-face { font-family: "Inter"; src: url("/fonts/InterVariable.woff2") format("woff2"); font-weight: 100 900; font-style: normal; font-display: swap; }\n'
            '  @font-face { font-family: "Inter"; src: url("/fonts/InterVariable-Italic.woff2") format("woff2"); font-weight: 100 900; font-style: italic; font-display: swap; }\n'
            '  @font-face { font-family: "IBM Plex Mono"; src: url("/fonts/IBMPlexMono-Regular.woff2") format("woff2"); font-weight: 400; font-style: normal; font-display: swap; }\n'
            '  @font-face { font-family: "IBM Plex Mono"; src: url("/fonts/IBMPlexMono-Medium.woff2") format("woff2"); font-weight: 500; font-style: normal; font-display: swap; }\n'
            '</style>'
        )

    # Exact dynamic pill counts for All-2248 Screened tab
    sc_cnt = Counter(r[4] for r in screened)
    sc_replayed_n = sc_cnt["replayed"]
    sc_ctrl_n = sc_cnt["control"]
    sc_immune_n = sc_cnt["immune"]
    sc_blocked_n = sc_cnt["blocked"]
    sc_excl_n = sc_cnt["excluded"] + sc_cnt["benchmark"]
    # Venue list for dropdown
    jc = Counter(x["j"] for x in replayed)
    j_opts = [f'<option value="">All {len(jc)} publication venues (190 studies)</option>']
    for j, cnt in jc.most_common():
        j_opts.append(f'<option value="{html.escape(j)}">{html.escape(j)} ({cnt})</option>')

    payload = {
        "replayed": replayed,
        "screened": screened,
        "summary": summary,
        "mosaic": mosaic,
        "paperBase": paper_base,
        "isWhetstone": is_whetstone,
    }
    safe_json = json.dumps(payload, separators=(",", ":")).replace("</", "<\\/")

    r_snippet = """# Set shrink_type to "apeglm" or "normal" to match your original lfcShrink() call
shrink_type <- "apeglm"

# 1. Original behaviour (what release DESeq2 runs by default)
res_orig <- lfcShrink(dds, coef = target_coef, type = shrink_type)

# 2. Patched behaviour (works on ALL DESeq2 versions; identical to
#    useReplaced = TRUE introduced in Bioconductor 3.24 / DESeq2 1.54.1)
dds_patched <- dds
counts(dds_patched) <- counts(dds, replaced = TRUE)
res_patched <- lfcShrink(dds_patched, coef = target_coef, type = shrink_type)

# 3. Check both significant and non-significant shifts, and print top 20 gained
orig_lfc <- res_orig$log2FoldChange
pat_lfc  <- res_patched$log2FoldChange
valid_all <- !is.na(orig_lfc) & !is.na(pat_lfc)
sig <- !is.na(res_orig$padj) & res_orig$padj < 0.05
nonsig_d1 <- sum(valid_all & !sig & abs(pat_lfc - orig_lfc) >= 1)
if (any(sig)) {
  valid <- sig & valid_all
  gained <- valid & abs(orig_lfc) < 1 & abs(pat_lfc) >= 1
  lost   <- valid & abs(orig_lfc) >= 1 & abs(pat_lfc) < 1
  flips  <- valid & (orig_lfc * pat_lfc) < 0
  cat("Sig >=2-fold shifts:", sum(valid & abs(pat_lfc - orig_lfc) >= 1), "\\n")
  cat("Gained after patching (|LFC| >= 1):", sum(gained), "\\n")
  cat("Lost after patching (|LFC| >= 1):", sum(lost), "\\n")
  cat("Zero-crossing flips:", sum(flips), "\\n")
  cat("Non-sig >=2-fold shifts (padj >= 0.05 or NA):", nonsig_d1, "\\n")
  if (any(gained)) {
    idx <- which(gained)
    idx <- idx[order(-abs(pat_lfc[idx] - orig_lfc[idx]))]
    print(head(data.frame(
      feature = rownames(res_patched)[idx],
      orig_lfc = round(orig_lfc[idx], 3),
      patched_lfc = round(pat_lfc[idx], 3),
      padj = signif(res_orig$padj[idx], 3)
    ), 20), row.names = FALSE)
  }
} else {
  cat("0 significant features at padj < 0.05\\n")
  cat("Non-sig >=2-fold shifts (padj >= 0.05 or NA):", nonsig_d1, "\\n")
}"""

    js = r"""
(function(){
  const DATA = JSON.parse(document.getElementById('audit-data').textContent);
  const REPLAYED = DATA.replayed;
  const SCREENED = DATA.screened;
  const SUM = DATA.summary;
  const MOSAIC = DATA.mosaic || [];
  const PBASE = DATA.paperBase;

  function esc(s){ return String(s ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c])); }
  function fmtI(v){ return (v === null || v === undefined) ? '-' : Number(v).toLocaleString(); }

  // Progress bar
  const pb = document.getElementById('progress-bar');
  window.addEventListener('scroll', () => {
    const h = document.documentElement.scrollHeight - window.innerHeight;
    if (pb && h > 0) pb.style.width = Math.min(100, (window.scrollY / h) * 100) + '%';
  }, {passive: true});

  // ---- Compendium State ----
  let mode = 'replayed'; // 'replayed' | 'screened'
  let rFilter = 'all';
  let sFilter = 'all';
  let page = 1;
  const PAGE_SIZE = 20;

  const heroSearch = document.getElementById('hero-search');
  const qInput = document.getElementById('comp-search');
  const jSel = document.getElementById('comp-journal');
  const sortSel = document.getElementById('comp-sort');
  const rPills = document.getElementById('replayed-pills');
  const sPills = document.getElementById('screened-pills');
  const rControlsExtra = document.getElementById('replayed-extra');
  const colgroup = document.getElementById('comp-colgroup');
  const thead = document.getElementById('comp-thead');
  const tbody = document.getElementById('comp-tbody');
  const statusEl = document.getElementById('comp-status');
  const pagerEl = document.getElementById('comp-pager');
  const pagerSummary = document.getElementById('comp-pager-summary');
  const pagerInfo = document.getElementById('comp-pager-info');
  const prevBtn = document.getElementById('comp-prev');
  const nextBtn = document.getElementById('comp-next');
  const ctrlBanner = document.getElementById('ctrl-banner');

  function setMode(m){
    mode = m;
    page = 1;
    document.querySelectorAll('[data-mode]').forEach(b => b.classList.toggle('active', b.dataset.mode === m));
    rPills.style.display = (m === 'replayed') ? 'flex' : 'none';
    rControlsExtra.style.display = (m === 'replayed') ? 'flex' : 'none';
    sPills.style.display = (m === 'screened') ? 'flex' : 'none';
    renderTable();
  }

  function updatePager(total){
    const totalPages = Math.max(1, Math.ceil(total / PAGE_SIZE));
    if (page > totalPages) page = totalPages;
    const startIdx = (page - 1) * PAGE_SIZE;
    const endIdx = Math.min(total, startIdx + PAGE_SIZE);
    if (pagerEl){
      pagerEl.style.display = total > 0 ? 'flex' : 'none';
      pagerSummary.textContent = total > 0 ? `Showing ${startIdx + 1}-${endIdx} of ${total.toLocaleString()}` : '';
      pagerInfo.textContent = `Page ${page} of ${totalPages}`;
      prevBtn.disabled = page <= 1;
      nextBtn.disabled = page >= totalPages;
    }
    return [startIdx, endIdx];
  }

  function renderTable(){
    const q = (qInput.value || '').trim().toLowerCase();
    if (ctrlBanner) ctrlBanner.style.display = (mode === 'replayed' && rFilter === 'ctrl') ? 'block' : 'none';
    if (mode === 'replayed'){
      const jv = jSel.value;
      const sv = sortSel.value;
      let rows = REPLAYED.filter(r => {
        if (rFilter === 'all' && !q && r.ctrl !== 0) return false;
        if (rFilter === 'ge10' && !(r.ctrl === 0 && r.d1 >= 10)) return false;
        if (rFilter === 'gained' && !(r.ctrl === 0 && r.map === 1 && r.hd > 0)) return false;
        if (rFilter === 'pathways' && !(r.ctrl === 0 && r.map === 1 && ((r.fg || 0) > 0 || (r.ora || 0) > 0))) return false;
        if (rFilter === 'zflip' && !(r.ctrl === 0 && r.fl === 0 && r.d1 > 0)) return false;
        if (rFilter === 'nonsig' && !(r.ctrl === 0 && r.map === 1 && r.asig === 0 && (r.fg || 0) > 0)) return false;
        if (rFilter === 'ctrl' && r.ctrl !== 1) return false;
        if (jv && r.j !== jv) return false;
        if (q && !(r.id.toLowerCase().includes(q) || r.t.toLowerCase().includes(q) || r.j.toLowerCase().includes(q) || r.doi.toLowerCase().includes(q) || (r.ft || '').toLowerCase().includes(q))) return false;
        return true;
      });
      rows.sort((a, b) => {
        if (sv === 'cites') return ((b.c ?? -1) - (a.c ?? -1)) || (b.d1 - a.d1);
        if (sv === 'pct') return ((b.pct ?? -1) - (a.pct ?? -1)) || (b.d1 - a.d1) || (b.nsig - a.nsig);
        if (sv === 'gained') return (b.hd - a.hd) || (b.d1 - a.d1);
        if (sv === 'shifts') return (b.d1 - a.d1) || (b.md - a.md);
        if (sv === 'fgsea') return ((b.fg ?? -1) - (a.fg ?? -1)) || (b.d1 - a.d1);
        if (sv === 'ora') return ((b.ora ?? -1) - (a.ora ?? -1)) || (b.d1 - a.d1);
        if (sv === 'year') return (b.y - a.y) || (b.d1 - a.d1);
        return (b.d1 - a.d1);
      });

      if (colgroup){
        colgroup.innerHTML = '<col class="c-paper"><col class="c-year"><col class="c-cite"><col class="c-d1"><col class="c-gain"><col class="c-fg"><col class="c-ora"><col class="c-act">';
      }
      thead.innerHTML = '<tr><th>Paper &amp; Venue</th><th class="num">Year</th><th class="num">Cites</th><th class="num" title="Significant (padj &lt; 0.05) features shifted &ge;2-fold; sub-line shows % of all significant features (hover for exact denominator)">Sig Shifts<br>(&ge;2&times;)</th><th class="num" title="Standardized |LFC| &ge; 1 features (DEGs in gene-level RNA-seq) gained after patching; sub-line shows features lost after patching">Features<br>Gained</th><th class="num" title="Altered fgseaMultilevel calls across 6 MSigDB databases">fgsea<br>Chg.</th><th class="num" title="Altered Exact Fisher ORA calls across 6 MSigDB databases">ORA<br>Chg.</th><th>Evidence</th></tr>';
      const [startIdx, endIdx] = updatePager(rows.length);
      const sl = rows.slice(startIdx, endIdx);
      if (!sl.length){
        tbody.innerHTML = '<tr><td colspan="8" style="text-align:center;padding:24px;color:var(--muted)">No matching studies in the 190 live-replayed set. Try switching to <strong>All 2,248 Screened</strong> to check if your paper was immune or lacked open counts.</td></tr>';
      } else {
        tbody.innerHTML = sl.map(r => {
          const badge = r.ctrl
            ? '<span class="tag t-ok">Published Safe (Unaffected)</span>'
            : (r.d1 >= 10 ? '<span class="tag t-sev">&ge;10 Sig. Shifts</span>'
               : (r.d1 >= 1 ? '<span class="tag t-tar">1&ndash;9 Sig. Shifts</span>'
                  : (r.map && r.asig === 0 && (r.fg || 0) > 0 ? '<span class="tag t-ns">0 Large Sig. Shifts &middot; Non-Sig GSEA</span>'
                     : (r.map && (r.fg || 0) > 0 ? '<span class="tag t-ns">0 Large Sig. Shifts &middot; Sub-2x GSEA</span>'
                        : (r.nsd1 > 0 ? '<span class="tag t-blk">0 Large Sig. Shifts &middot; Non-Sig</span>' : '<span class="tag t-blk">0 Large Sig. Shifts</span>')))));
          const ftBadge = (!r.gr && r.ft) ? `<span class="tag t-ft">${esc(r.ft)}</span>` : '';
          const cfNote = r.ctrl ? '<div style="font-size:.66rem;color:var(--muted)" title="Simulated what-if value if shrunken lfcShrink() estimates had been reported; published outputs unaffected">simulated</div>' : '';
          const unmapNote = (!r.ctrl && !r.map && r.hd > 0) ? '<div style="font-size:.66rem;color:var(--muted)" title="Unmapped feature IDs (non-human/mouse or non-gene)">unmapped</div>' : '';
          const pctTitle = r.nsig > 0
            ? `${fmtI(r.d1)} of ${fmtI(r.nsig)} significant features (padj < 0.05)`
            : '0 significant features (padj < 0.05)';
          const pctStr = (r.nsig > 0 && r.pl)
            ? `${esc(r.pl)} sig`
            : '0 sig';
          const pctLine = `<div class="pct-sub" title="${esc(pctTitle)}">${pctStr}</div>`;
          const flipLine = (!r.ctrl && r.d1 > 0 && r.fl === 0) ? '<div style="font-size:.66rem;color:var(--muted)">0 flips</div>' : '';
          const citeCell = r.c === null ? '-' : (r.oa ? `<a href="https://openalex.org/works?filter=cites:${esc(r.oa)}" target="_blank" rel="noopener" style="color:var(--ink);font-weight:600;text-decoration:none" title="Browse downstream citing works on OpenAlex">${fmtI(r.c)}</a>` : fmtI(r.c));
          const lostLine = r.od > 0 ? `<div class="${r.ctrl ? 'pct-sub' : 'lost-sub'}">${fmtI(r.od)} lost</div>` : '';
          const hidCell = (r.hd > 0 ? `<strong style="color:${r.ctrl?'var(--muted)':'var(--teal)'}">${fmtI(r.hd)}</strong>` : '0') + lostLine + (cfNote || unmapNote);
          const fgCell = r.map ? (r.fg > 0 ? `<strong style="color:${r.ctrl?'var(--muted)':'inherit'}">${fmtI(r.fg)}</strong>${cfNote}` : '0') : '<span style="color:var(--muted)">n/a</span>';
          const oraCell = r.map ? (r.ora > 0 ? `<strong style="color:${r.ctrl?'var(--muted)':'inherit'}">${fmtI(r.ora)}</strong>${cfNote}` : '0') : '<span style="color:var(--muted)">n/a</span>';
          const href = `${PBASE}${esc(r.id)}.html`;
          return `<tr>
            <td>
              <div class="paper-title">${esc(r.t)}</div>
              <div class="paper-meta"><span><strong>${esc(r.id)}</strong> &middot; ${esc(r.j)} &middot; ${esc(r.sh)}</span>${badge}${ftBadge}</div>
            </td>
            <td class="num">${r.y || '-'}</td>
            <td class="num">${citeCell}</td>
            <td class="num" title="${esc(pctTitle)}"><strong style="color:${r.ctrl?'var(--muted)':'inherit'}">${fmtI(r.d1)}</strong>${pctLine}${cfNote || flipLine}</td>
            <td class="num">${hidCell}</td>
            <td class="num">${fgCell}</td>
            <td class="num">${oraCell}</td>
            <td><a class="inspect-link" href="${href}">Inspect &rarr;</a></td>
          </tr>`;
        }).join('');
      }
      const nCtrlMatch = rows.filter(r => r.ctrl === 1).length;
      const nActMatch = rows.length - nCtrlMatch;
      const rng = rows.length > 0 ? `${startIdx + 1}-${endIdx}` : '0';
      statusEl.textContent = rFilter === 'ctrl'
        ? `Showing ${rng} of ${rows.length} unaffected open-data workflow controls (published outputs unaffected; excluded from all 175-study active rates)`
        : (nCtrlMatch > 0
           ? (nActMatch === 0
              ? `Showing ${rng} of ${rows.length.toLocaleString()} matching unaffected workflow ${rows.length === 1 ? 'control' : 'controls'} (published outputs unaffected; grey values show simulated effects if shrunken lfcShrink() estimates had been reported, excluded from all 175-study rates)`
              : `Showing ${rng} of ${rows.length.toLocaleString()} matching live-replayed studies (${nActMatch.toLocaleString()} exposed active + ${nCtrlMatch.toLocaleString()} unaffected workflow ${nCtrlMatch === 1 ? 'control' : 'controls'})`)
           : (rFilter === 'all'
              ? `Showing ${rng} of ${rows.length.toLocaleString()} exposed active studies (search also covers the 15 unaffected workflow controls)`
              : `Showing ${rng} of ${rows.length.toLocaleString()} exposed active studies`));
    } else {
      let rows = SCREENED.filter(r => {
        if (sFilter === 'excluded' && !(r[4] === 'excluded' || r[4] === 'benchmark')) return false;
        else if (sFilter !== 'all' && sFilter !== 'excluded' && r[4] !== sFilter) return false;
        if (q && !(r[0].toLowerCase().includes(q) || r[1].toLowerCase().includes(q) || r[3].toLowerCase().includes(q) || (r[7] || '').toLowerCase().includes(q))) return false;
        return true;
      });
      if (colgroup){
        colgroup.innerHTML = '<col class="cs-paper"><col class="cs-journal"><col class="cs-year"><col class="cs-status"><col class="cs-act">';
      }
      thead.innerHTML = '<tr><th>PMCID / Paper</th><th>Journal</th><th class="num">Year</th><th>Screening Disposition</th><th>Evidence</th></tr>';
      const [startIdx, endIdx] = updatePager(rows.length);
      const sl = rows.slice(startIdx, endIdx);
      if (!sl.length){
        tbody.innerHTML = '<tr><td colspan="5" style="text-align:center;padding:24px;color:var(--muted)">No matching papers across the 2,248 screened PMC records.</td></tr>';
      } else {
        tbody.innerHTML = sl.map(r => {
          const cls = r[4] === 'replayed' ? 't-sev' : (r[4] === 'immune' || r[4] === 'control' ? 't-ok' : 't-blk');
          const link = r[6] ? `<a class="inspect-link" href="${PBASE}${esc(r[0])}.html">Inspect &rarr;</a>` : '<span style="color:var(--muted);font-size:.76rem">-</span>';
          return `<tr>
            <td><div class="paper-title">${esc(r[3])}</div><div class="paper-meta"><strong>${esc(r[0])}</strong></div></td>
            <td>${esc(r[1])}</td>
            <td class="num">${esc(r[2] || '-')}</td>
            <td><span class="tag ${cls}">${esc(r[5])}</span></td>
            <td>${link}</td>
          </tr>`;
        }).join('');
      }
      const rng = rows.length > 0 ? `${startIdx + 1}-${endIdx}` : '0';
      statusEl.textContent = `Showing ${rng} of ${rows.length.toLocaleString()} screened PMC records (2017 to 2026)`;
    }
  }

  document.querySelectorAll('[data-mode]').forEach(b => b.addEventListener('click', () => setMode(b.dataset.mode)));
  document.querySelectorAll('[data-rfilter]').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('[data-rfilter]').forEach(x => x.classList.remove('active'));
    b.classList.add('active'); rFilter = b.dataset.rfilter; page = 1; renderTable();
  }));
  document.querySelectorAll('[data-sfilter]').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('[data-sfilter]').forEach(x => x.classList.remove('active'));
    b.classList.add('active'); sFilter = b.dataset.sfilter; page = 1; renderTable();
  }));
  qInput.addEventListener('input', () => { page = 1; renderTable(); });
  jSel.addEventListener('change', () => { page = 1; renderTable(); });
  sortSel.addEventListener('change', () => { page = 1; renderTable(); });
  prevBtn.addEventListener('click', () => { if (page > 1){ page--; renderTable(); document.getElementById('lookup').scrollIntoView({behavior: 'smooth'}); } });
  nextBtn.addEventListener('click', () => { page++; renderTable(); document.getElementById('lookup').scrollIntoView({behavior: 'smooth'}); });

  // Hero instant search syncs directly to Compendium (auto-switches to All 2,248 if 0 hits in 190!)
  heroSearch.addEventListener('input', () => {
    qInput.value = heroSearch.value;
    page = 1;
    const q = heroSearch.value.trim().toLowerCase();
    if (q.length >= 4 && mode === 'replayed'){
      const hit190 = REPLAYED.some(r => r.id.toLowerCase().includes(q) || r.t.toLowerCase().includes(q) || r.j.toLowerCase().includes(q) || r.doi.toLowerCase().includes(q) || (r.ft || '').toLowerCase().includes(q));
      if (!hit190) setMode('screened');
      else renderTable();
    } else {
      renderTable();
    }
  });
  heroSearch.addEventListener('keydown', e => {
    if (e.key === 'Enter'){
      document.getElementById('lookup').scrollIntoView({behavior: 'smooth'});
    }
  });

  // Copy code buttons
  document.querySelectorAll('[data-copy-target]').forEach(btn => {
    btn.addEventListener('click', () => {
      const el = document.getElementById(btn.dataset.copyTarget);
      if (!el) return;
      navigator.clipboard.writeText(el.textContent);
      const orig = btn.textContent;
      btn.textContent = 'Copied!';
      setTimeout(() => { btn.textContent = orig; }, 1800);
    });
  });

  // ---- Evidence at Scale Tabs ----
  document.querySelectorAll('[data-evtab]').forEach(b => b.addEventListener('click', () => {
    const t = b.dataset.evtab;
    document.querySelectorAll('[data-evtab]').forEach(x => x.classList.toggle('active', x.dataset.evtab === t));
    document.querySelectorAll('.ev-panel').forEach(p => p.classList.toggle('active', p.id === 'ev-' + t));
  }));

  // Render clean HTML bar visualizations from verified summary JSON
  function renderEvidenceCharts(){
    // Tab 2: 6-DB pathways (clean two-bar comparison: Ranked GSEA vs Deterministic ORA)
    const pwBox = document.getElementById('chart-6db');
    if (pwBox){
      pwBox.innerHTML = SUM.pw_chart.map(r => `
        <div class="pw-row${r.db === 'Any of 6 DBs' ? ' pw-total' : ''}">
          <div class="pw-title">${esc(r.db)}</div>
          <div class="pw-bar-line">
            <span class="pw-bar-lbl">GSEA</span>
            <div class="bar-track"><div class="bar-fill" style="width:${r.fg}%;background:var(--accent)"></div></div>
            <span class="pw-bar-val">${Number(r.fg).toFixed(1)}%</span>
          </div>
          <div class="pw-bar-line">
            <span class="pw-bar-lbl">ORA</span>
            <div class="bar-track"><div class="bar-fill" style="width:${r.ora}%;background:var(--teal)"></div></div>
            <span class="pw-bar-val">${Number(r.ora).toFixed(1)}%</span>
          </div>
        </div>`).join('');
    }
    // Tab 3A: All 175 studies ranked by shift count
    const tierBox = document.getElementById('chart-tiers');
    if (tierBox){
      tierBox.innerHTML = SUM.tier_chart.map(r => `
        <div class="bar-row">
          <div class="bar-head"><strong>${esc(r.tier)} <span style="color:var(--muted);font-weight:400">(${r.nm}/${r.n} mapped &middot; ${r.cites.toLocaleString()} cites)</span></strong><span style="font-family:var(--mono);font-size:.74rem">Gained DEGs ${r.hd}% &middot; Pathways ${r.pw}%</span></div>
          <div class="bar-track" style="margin-bottom:3px"><div class="bar-fill" style="width:${r.hd}%;background:var(--teal)"></div></div>
          <div class="bar-track" style="height:7px"><div class="bar-fill" style="width:${r.pw}%;background:var(--accent)"></div></div>
        </div>`).join('');
    }
    // Tab 3B: Independent comparators vs Raw mean
    const compBox = document.getElementById('chart-comp');
    if (compBox){
      compBox.innerHTML = SUM.comp_chart.map(r => {
        const c1 = r.base ? 'var(--red)' : 'var(--green)';
        const c2 = r.base ? '#FCA5A5' : '#86EFAC';
        const d1Bar = r.d1 !== null ? `<div class="bar-track" style="margin-bottom:3px"><div class="bar-fill" style="width:${r.d1}%;background:${c1}"></div></div>` : '';
        const lbl = r.d1 !== null ? `Shifts ${r.d1}% &middot; Flips ${r.fl}%` : `Flips only ${r.fl}%`;
        return `<div class="bar-row">
          <div class="bar-head"><strong>${esc(r.m)}</strong><span style="font-family:var(--mono);font-size:.75rem;color:${r.base?'var(--red)':'var(--soft)'}">${lbl}</span></div>
          ${d1Bar}
          <div class="bar-track" style="height:7px"><div class="bar-fill" style="width:${r.fl}%;background:${c2}"></div></div>
        </div>`;
      }).join('');
    }
  }

  // ---- Live Animated Volcano Wall (#mosaic) ----
  (function initMosaic(){
    const gridEl = document.getElementById('mosaic-grid');
    const playBtn = document.getElementById('mosaic-play');
    const slider = document.getElementById('mosaic-slider');
    const statePill = document.getElementById('mosaic-state');
    const endOrig = document.getElementById('mosaic-end-orig');
    const endPat = document.getElementById('mosaic-end-pat');
    const denseBtns = document.querySelectorAll('[data-mdense]');
    if (!gridEl || !MOSAIC.length) return;

    const reduceMotion = Boolean(window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches);
    let gridCols = (window.innerWidth <= 900) ? 4 : 6;
    let playing = !reduceMotion;
    let animT = reduceMotion ? 1.0 : 0.0;
    let tiles = []; // { canvas, ctx, s, w, h }
    let rafId = null;
    let isVisible = true;
    let cycleElapsed = reduceMotion ? 3800 : 0;
    let lastTs = null;

    // 7.6s synchronized cycle: hold Original (1.5s) -> morph 0..1 (2.3s) -> hold Patched (2.3s) -> morph 1..0 (1.5s)
    const D_HOLD0 = 1500;
    const D_UP = 2300;
    const D_HOLD1 = 2300;
    const D_DOWN = 1500;
    const D_TOTAL = D_HOLD0 + D_UP + D_HOLD1 + D_DOWN;

    function easeInOutCubic(u){
      return u < 0.5 ? 4 * u * u * u : 1 - Math.pow(-2 * u + 2, 3) / 2;
    }

    function tFromCycle(ms){
      const m = ((ms % D_TOTAL) + D_TOTAL) % D_TOTAL;
      if (m < D_HOLD0) return 0;
      if (m < D_HOLD0 + D_UP) return easeInOutCubic((m - D_HOLD0) / D_UP);
      if (m < D_HOLD0 + D_UP + D_HOLD1) return 1;
      return 1 - easeInOutCubic((m - D_HOLD0 - D_UP - D_HOLD1) / D_DOWN);
    }

    function updateControlsUI(t){
      if (slider) slider.value = String(Math.round(t * 1000));
      if (playBtn) playBtn.textContent = playing ? 'Pause' : 'Play';
      if (statePill){
        const pct = Math.round(t * 100);
        if (t <= 0.03){
          statePill.className = 'mosaic-state-pill st-orig';
          statePill.innerHTML = '<span class="mosaic-state-dot"></span>Showing: Original DESeq2 (Default)';
        } else if (t >= 0.97){
          statePill.className = 'mosaic-state-pill st-pat';
          statePill.innerHTML = '<span class="mosaic-state-dot"></span>Showing: Patched DESeq2 (Replaced Counts)';
        } else {
          statePill.className = 'mosaic-state-pill st-morph';
          statePill.innerHTML = `<span class="mosaic-state-dot"></span>Morphing&hellip; (${pct}%)`;
        }
      }
    }

    function sizeAllCanvases(){
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const defW = gridCols === 8 ? 136 : (gridCols === 6 ? 180 : 270);
      const defH = gridCols === 8 ? 86 : (gridCols === 6 ? 112 : 158);
      for (const item of tiles){
        const wrap = item.canvas.parentElement;
        const w = Math.max(96, Math.round(wrap.clientWidth || defW));
        const h = Math.max(72, Math.round(wrap.clientHeight || defH));
        item.w = w;
        item.h = h;
        item.dpr = dpr;
        const pw = Math.round(w * dpr);
        const ph = Math.round(h * dpr);
        if (item.canvas.width !== pw || item.canvas.height !== ph){
          item.canvas.width = pw;
          item.canvas.height = ph;
        }
      }
    }

    const COLOR_DOT = ['#64748B', '#0F766E', '#D97706', '#B91C1C'];
    const COLOR_TRAIL = [
      'rgba(100, 116, 139, 0.22)',
      'rgba(15, 118, 110, 0.34)',
      'rgba(217, 119, 6, 0.32)',
      'rgba(185, 28, 28, 0.38)',
    ];

    function drawTile(item, t){
      const { ctx, s, w, h, dpr } = item;
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, w, h);

      const padL = 6, padR = 6, padT = 6, padB = 6;
      const pw = w - padL - padR;
      const ph = h - padT - padB;
      const xm = s.xm || 5;
      const ym = s.ym || 15;
      const sx = v => padL + ((Math.max(-xm, Math.min(xm, v)) + xm) / (2 * xm)) * pw;
      const sy = v => padT + (1 - Math.max(0, Math.min(ym, v)) / ym) * ph;

      const xNeg1 = sx(-1);
      const xPos1 = sx(1);
      const xZero = sx(0);
      const ySig = sy(Math.min(ym, 1.30103));

      // Faint DEG quadrant tinting (|LFC| >= 1, padj < 0.05)
      ctx.fillStyle = `rgba(15, 118, 110, ${(0.025 + 0.03 * t).toFixed(3)})`;
      ctx.fillRect(padL, padT, Math.max(0, xNeg1 - padL), Math.max(0, ySig - padT));
      ctx.fillRect(xPos1, padT, Math.max(0, (padL + pw) - xPos1), Math.max(0, ySig - padT));

      // Dashed |LFC| = 1 and padj = 0.05 threshold guides
      ctx.strokeStyle = '#DCE2EA';
      ctx.lineWidth = 0.9;
      ctx.setLineDash([3, 3]);
      ctx.beginPath();
      ctx.moveTo(xNeg1, padT); ctx.lineTo(xNeg1, padT + ph);
      ctx.moveTo(xPos1, padT); ctx.lineTo(xPos1, padT + ph);
      ctx.moveTo(padL, ySig);  ctx.lineTo(padL + pw, ySig);
      ctx.stroke();
      ctx.setLineDash([]);

      // Solid x = 0 spine
      ctx.strokeStyle = '#CBD5E1';
      ctx.lineWidth = 0.9;
      ctx.beginPath();
      ctx.moveTo(xZero, padT); ctx.lineTo(xZero, padT + ph);
      ctx.stroke();

      const isUltra = (gridCols === 8);
      const isDense = (gridCols === 6);
      const rBg = isUltra ? 1.05 : (isDense ? 1.25 : 1.65);

      // Grey unchanged background points
      ctx.fillStyle = 'rgba(148, 163, 184, 0.42)';
      ctx.beginPath();
      for (let i = 0; i < s.bg.length; i++){
        const p = s.bg[i];
        const bx = sx(p[0]);
        const by = sy(p[1]);
        ctx.moveTo(bx + rBg, by);
        ctx.arc(bx, by, rBg, 0, Math.PI * 2);
      }
      ctx.fill();

      // Trailing horizontal motion lines from Original -> Current during morph / Patched
      if (t > 0.02){
        ctx.lineWidth = isUltra ? 0.8 : (isDense ? 0.95 : 1.25);
        for (let i = 0; i < s.mv.length; i++){
          const m = s.mv[i];
          const x0 = sx(m[0]);
          const x1 = sx(m[0] + t * (m[1] - m[0]));
          if (Math.abs(x1 - x0) < 1.2) continue;
          const yy = sy(m[2]);
          ctx.strokeStyle = COLOR_TRAIL[m[3]] || COLOR_TRAIL[0];
          ctx.beginPath();
          ctx.moveTo(x0, yy);
          ctx.lineTo(x1, yy);
          ctx.stroke();
        }
      }

      // Moving shifted / gained / lost / flipped dots
      for (let i = 0; i < s.mv.length; i++){
        const m = s.mv[i];
        const k = m[3];
        const cx = sx(m[0] + t * (m[1] - m[0]));
        const cy = sy(m[2]);
        const rad = k === 3
          ? (isUltra ? 1.95 : (isDense ? 2.35 : 3.25))
          : (k === 1 || k === 2 ? (isUltra ? 1.7 : (isDense ? 2.05 : 2.8)) : (isUltra ? 1.25 : (isDense ? 1.55 : 2.1)));
        ctx.fillStyle = COLOR_DOT[k] || COLOR_DOT[0];
        ctx.globalAlpha = k === 0 ? 0.55 : 0.92;
        ctx.beginPath();
        ctx.arc(cx, cy, rad, 0, Math.PI * 2);
        ctx.fill();
      }
      ctx.globalAlpha = 1;
    }

    function renderFrame(t){
      for (let i = 0; i < tiles.length; i++){
        drawTile(tiles[i], t);
      }
      updateControlsUI(t);
    }

    function buildGrid(cols){
      gridCols = cols;
      gridEl.className = 'mosaic-grid ' + (cols === 8 ? 'g8' : (cols === 6 ? 'g6' : 'g4'));
      denseBtns.forEach(b => b.classList.toggle('active', Number(b.dataset.mdense) === cols));
      const count = cols === 8 ? Math.min(64, MOSAIC.length) : (cols === 6 ? Math.min(36, MOSAIC.length) : Math.min(16, MOSAIC.length));
      const slice = MOSAIC.slice(0, count);
      const compact = (cols === 8);
      gridEl.innerHTML = slice.map(s => {
        const href = `${PBASE}${esc(s.id)}.html`;
        const gainBadge = compact
          ? (s.hd > 0 ? `+${s.hd.toLocaleString()}` : `${s.d1.toLocaleString()} sh`)
          : (s.hd > 0 ? `+${s.hd.toLocaleString()} gained` : `${s.d1.toLocaleString()} shifts`);
        const subStat = compact
          ? (s.fl > 0 ? `<span class="mt-fl has-fl">${s.fl.toLocaleString()} fl</span>` : `<span class="mt-fl">0 fl</span>`)
          : (s.fl > 0 ? `<span class="mt-fl has-fl">${s.fl.toLocaleString()} ${s.fl === 1 ? 'flip' : 'flips'}</span>` : `<span class="mt-fl">0 flips</span>`);
        const tip = `${s.id} (${s.jf}, ${s.y}): +${s.hd} gained DEGs, ${s.od} lost, ${s.fl} sign flips, ${s.d1} large shifts. Click to open full dossier.`;
        return `<a class="mosaic-tile" href="${href}" title="${esc(tip)}">
          <div class="mt-head">
            <div class="mt-top">
              <span class="mt-id">${esc(s.id)}</span>
              <span class="mt-badge">${gainBadge}</span>
            </div>
            <div class="mt-sub">
              <span class="mt-j">${esc(s.j)}</span>
              ${subStat}
            </div>
          </div>
          <div class="mt-canvas-wrap"><canvas class="mt-canvas" aria-label="Animated volcano plot for ${esc(s.id)}"></canvas></div>
        </a>`;
      }).join('');

      tiles = Array.from(gridEl.querySelectorAll('.mosaic-tile')).map((el, idx) => {
        const c = el.querySelector('canvas');
        return { canvas: c, ctx: c.getContext('2d'), s: slice[idx], w: compact ? 136 : 180, h: compact ? 86 : 112, dpr: 1 };
      });
      sizeAllCanvases();
      renderFrame(animT);
    }

    function tick(ts){
      if (!playing || !isVisible){
        rafId = null;
        lastTs = null;
        return;
      }
      if (lastTs === null) lastTs = ts;
      const dt = Math.min(64, Math.max(0, ts - lastTs));
      lastTs = ts;
      cycleElapsed = (cycleElapsed + dt) % D_TOTAL;
      animT = tFromCycle(cycleElapsed);
      renderFrame(animT);
      rafId = requestAnimationFrame(tick);
    }

    function startLoop(){
      if (!rafId && playing && isVisible){
        lastTs = null;
        rafId = requestAnimationFrame(tick);
      }
    }

    denseBtns.forEach(b => b.addEventListener('click', () => {
      buildGrid(Number(b.dataset.mdense));
    }));

    if (playBtn){
      playBtn.addEventListener('click', () => {
        playing = !playing;
        if (playing){
          // Resume smoothly from current scrubber position
          cycleElapsed = animT <= 0.02 ? D_HOLD0 : (animT >= 0.98 ? D_HOLD0 + D_UP + D_HOLD1 : D_HOLD0 + animT * D_UP);
          startLoop();
        }
        updateControlsUI(animT);
      });
    }

    if (slider){
      slider.addEventListener('input', () => {
        playing = false;
        animT = Math.max(0, Math.min(1, Number(slider.value) / 1000));
        renderFrame(animT);
      });
    }
    if (endOrig){
      endOrig.addEventListener('click', () => {
        playing = false;
        animT = 0;
        renderFrame(0);
      });
    }
    if (endPat){
      endPat.addEventListener('click', () => {
        playing = false;
        animT = 1;
        renderFrame(1);
      });
    }

    if ('IntersectionObserver' in window){
      const obs = new IntersectionObserver(entries => {
        isVisible = entries.some(e => e.isIntersecting);
        if (isVisible && playing) startLoop();
      }, { rootMargin: '120px 0px' });
      obs.observe(document.getElementById('mosaic'));
    }

    let resizeTimer = null;
    window.addEventListener('resize', () => {
      clearTimeout(resizeTimer);
      resizeTimer = setTimeout(() => {
        sizeAllCanvases();
        renderFrame(animT);
      }, 120);
    }, { passive: true });

    buildGrid(gridCols);
    if (playing) startLoop();
  })();

  renderEvidenceCharts();
  renderTable();
})();
"""

    return f"""<!DOCTYPE html>
<html lang="en-AU">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>DESeq2 lfcShrink() All-Time Meta-Analysis &amp; Compendium | Whetstone</title>
<meta name="description" content="All-time PubMed Central systematic meta-analysis (2,248 screened, 190 live-replayed biological studies, 4.13M features across 99 publication venues) showing DESeq2 lfcShrink() is a fold-change shift bug that suppresses candidate DEGs below |LFC| = 1 and perturbs ranked GSEA and ORA.">
{head_extra}
<style>{CSS}</style>
</head>
<body id="top">
<div id="progress-bar"></div>
<div class="mast-shell">
  <header class="mast">
    <a class="brand" href="{brand_href}">Whetstone<span class="brand-dot">.</span><span class="brand-sub">DESeq2 Meta-Analysis</span></a>
    <nav class="nav-links">
      <a href="#story">Story</a>
      <a href="#landscape">Sciences</a>
      <a href="#mosaic">Volcanoes</a>
      <a href="#lookup">Compendium</a>
      <a href="#rerun">Rerun Check</a>
      <a href="#evidence">Evidence</a>
      <a href="#claims">Claims</a>
      <a href="{paper_html_href}">Full Article</a>
      <a href="{pdf_href}">PDF</a>
      <a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub (Replays) &nearr;</a>
      <a href="{part1_href}"{part1_attrs}>Part 1</a>
    </nav>
  </header>
</div>

<div class="wrap">
  <div class="kicker"><span class="kicker-sq"></span>BEN KAMHOLTZ &middot; NEWCASTLE, NSW &middot; ALL-TIME SYSTEMATIC META-ANALYSIS (2,248 SCREENED &middot; 190 LIVE REPLAYS &middot; 4.13M FEATURES)</div>
  <h1>Not just sign flips: 80.6% of large significant DESeq2 <code>lfcShrink()</code> shifts never cross zero</h1>
  <div class="hero-meta-bar">
    <span><strong>Open Replays:</strong> <a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub (Replays) &nearr;</a></span>
    <span class="hero-meta-sep">|</span>
    <span><strong>Part 1:</strong> <a href="{part1_href}"{part1_attrs}>Interactive Report</a> &middot; <a href="https://doi.org/10.5281/zenodo.24589134" target="_blank" rel="noopener">10.5281/zenodo.24589134 &nearr;</a></span>
    <span class="hero-meta-sep">|</span>
    <span><strong>Paper 2:</strong> <a href="{paper_html_href}">Full Article (HTML)</a> &middot; <a href="{pdf_href}">PDF</a> &middot; <a href="https://doi.org/10.5281/zenodo.24976063" target="_blank" rel="noopener">10.5281/zenodo.24976063 &nearr;</a></span>
    <span class="hero-meta-sep">|</span>
    <span><strong>Verification:</strong> All 190 replay bundles SHA-256 locked</span>
  </div>
  <div class="hero-story">
    <p>
      In <strong>Part 1</strong> (<a href="https://doi.org/10.5281/zenodo.24589134" target="_blank" rel="noopener"><code>10.5281/zenodo.24589134</code></a>), we documented a mismatch inside <code>DESeq2</code> where <code>DESeq()</code> automatically applies Cook&rsquo;s-distance outlier replacement (<code>n &ge; 7</code>) before the vignette-recommended <code>lfcShrink()</code> step reads back unreplaced raw counts, placing outlier-replaced <em>p</em>-values beside unreplaced fold changes in the same results row. Part 1 focused on zero-crossing sign flips across 16 TCGA cancer cohorts and 12 published studies. The obvious next question was whether those 12 studies were unlucky outliers or the tip of a decade-long iceberg across clinical sequencing.
    </p>
    <p>
      We ran one continuous pipeline across every PubMed Central paper mentioning <code>DESeq2</code> alongside <code>lfcShrink()</code> or <code>apeglm</code> from 2017 to 2026: <strong>2,248 papers screened</strong> with zero skipping. For every open-data study whose raw count matrix could be reconstructed, we downloaded the original counts and live-replayed it from scratch under Original versus Patched <code>DESeq2</code>, six pathway databases, and independent statistical packages. That yielded <strong>190 live-replayed biological studies</strong> spanning <strong>4.13 million tested features</strong> across <strong>99 journals and preprint venues</strong>, from <em>bioRxiv</em> to <em>Nature</em> and <em>Cell</em> (175 exposed active cohorts plus 15 unaffected workflow controls kept strictly separate).
    </p>
    <p>
      Measuring the full literature overturned our own Part 1 framing in three unexpected ways. First, Part 1 understated the damage: sign flips account for only <strong>19.4%</strong> of large significant shifts, while <strong>80.6% stay on the same side of zero</strong> and slip straight past R DESeq2&rsquo;s new sign-flip warning. Second, default <code>DESeq2</code> does not mainly inflate false positives; it quietly squashes real biology down near zero, hiding <strong>7,729</strong> significant genes below the standard 2-fold cutoff versus <strong>4,839</strong> that drop below after patching. Third, downstream pathway damage is large in magnitude and driven heavily by non-significant genes: <strong>159,893 (74.1%)</strong> of all 215,861 moved features are non-significant (<code>padj &ge; 0.05</code> or NA), including <strong>23,605</strong> &ge;2-fold shifts (55.5% of all &ge;2-fold moves) and <strong>18,913</strong> sign flips that contaminate ranked GSEA invisibly. Across six pathway databases, ranked GSEA changes in <strong>88.1% (119/135)</strong> of mapped studies (<strong>median 77</strong> altered pathways per affected study, mean 130.7; <strong>54.8%</strong> alter &ge;50) and DEG-only ORA changes in <strong>65.2% (88/135; median 28.5)</strong>, totalling <strong>21,685</strong> altered pathway calls (<strong>median 114</strong> combined per affected study; <strong>60.7%</strong> alter &ge;50).
    </p>
    <p>
      Reading author Methods also turned up a striking twist: back in 2023, the bioinformatician behind <a href="{paper_base}PMC10560290.html"><code>PMC10560290</code></a> (<em>Nature Communications</em>) had already spotted this exact wiring flaw and locally patched <code>lfcShrink()</code> to keep their cohort safe. Today, Python&rsquo;s <code>PyDESeq2</code> (<a href="https://github.com/scverse/PyDESeq2/pull/565" target="_blank" rel="noopener"><code>scverse/PyDESeq2#565</code></a>, merged 4 December 2026) has fixed this as the default behaviour on <code>main</code>, whereas R <code>DESeq2</code> (<code>1.54.1</code> / <code>1.55.3</code>) remains broken by default. Search any of the 2,248 screened papers below, or inspect the 190 live replays directly.
    </p>
  </div>

  <div class="note-box" style="max-width:860px;margin:0 0 22px;border-left-color:#0F766E;background:#F0FDFA;border-color:#CCFBF1;color:#134E4A">
    <strong style="color:#0F766E">A big upside for reanalysis:</strong> Because default <code>lfcShrink()</code> mainly squashes real signal toward zero rather than fabricating false positives, thousands of genuine candidate genes (<code>7,729</code> hidden DEGs, <code>1.60:1</code>) and suppressed pathways (<code>9,754</code> gained GSEA calls, <code>1.69:1</code>) remain unmined inside already-published <code>n &ge; 7</code> datasets, ready to recover in minutes with <a href="#rerun" style="color:#0F766E;font-weight:600;border-bottom:1px solid rgba(15,118,110,0.35);text-decoration:none">two lines of code</a> at zero sequencing cost.
  </div>

  <div class="hero-actions">
    <input type="search" id="hero-search" class="hero-search" placeholder="Search 2,248 papers by PMCID, DOI, title, or journal...">
    <a class="btn-primary" href="#lookup">Browse 190 Studies &darr;</a>
    <a class="btn-ghost" href="{paper_html_href}">Read Full Article</a>
    <a class="btn-ghost" href="{pdf_href}">PDF</a>
    <a class="btn-ghost" href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub &nearr;</a>
  </div>

  <div class="kpi-grid">
    <div class="kpi k-red">
      <div class="lbl">Exposed Studies With Large Shifts</div>
      <div class="val">81.1%</div>
      <div class="sub">142 of 175 exposed studies had &ge;1 significant &ge;2-fold shift (44% of studies had &ge;10), and 80.6% of those shifted genes never flipped sign.</div>
    </div>
    <div class="kpi k-teal">
      <div class="lbl">Standardized |LFC| = 1 Cutoff Crossings</div>
      <div class="kpi-pair">
        <div class="kpi-pair-item k-gain">
          <span class="kpi-pair-num">7,729</span>
          <span class="kpi-pair-lbl">Gained</span>
        </div>
        <div class="kpi-pair-item k-loss">
          <span class="kpi-pair-num">4,839</span>
          <span class="kpi-pair-lbl">Lost</span>
        </div>
      </div>
      <div class="sub">Across 135 Human &amp; Mouse studies, 7,729 significant genes crossed above 2-fold after patching (hidden under default DESeq2) vs. 4,839 that fell below (1.60:1).</div>
    </div>
    <div class="kpi k-blue">
      <div class="lbl">6-DB Pathways Altered (Per-Study Scale)</div>
      <div class="val">88.1% / 65.2%</div>
      <div class="sub"><strong>21,685</strong> altered calls (<strong>median 114</strong>/affected study; 60.7% alter &ge;50): GSEA in 119/135 (<strong>median 77</strong>, mean 130.7; 54.8% &ge;50) &amp; ORA in 88/135 (<strong>median 28.5</strong>).</div>
    </div>
    <div class="kpi">
      <div class="lbl">Downstream Citations to Shifted Papers</div>
      <div class="val">{summary['cites_d1']:,}</div>
      <div class="sub">Published citations already building on the 142 shifted studies ({summary['cites_active']:,} across all 175 exposed studies; OpenAlex, Dec 2026).</div>
    </div>
  </div>

  <div class="author-note">
    <strong>Author Note:</strong> I&rsquo;m Ben Kamholtz (B Biomedical Science (Advanced Medical Research); Master of Teaching (Secondary)), independent researcher &amp; chief AI wrangler (Whetstone, Newcastle, NSW, Australia). Every corrected gene table, 6-database pathway result, cross-package check, and portable R replay script in this compendium is published openly on <a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub</a> with locked SHA-256 checksums so any scientist can inspect, re-run, or challenge a single row directly.
  </div>

  <section class="sec" id="story">
    <h2>How It Breaks in Practice <small>The four concrete mechanisms and real gene examples behind the headline numbers</small></h2>
    <p class="sec-lead">
      None of the 175 exposed studies involve author error: these teams ran standard <code>DESeq()</code> (which automatically runs Cook&rsquo;s-distance outlier replacement whenever a design cell reaches <code>n &ge; 7</code>) and then followed the official Bioconductor vignette&rsquo;s recommended <code>lfcShrink()</code> step, which silently reads back the unreplaced raw counts. Here is exactly how that mismatch distorts real genes, pathways, and current R versus Python pipelines:
    </p>
    <div class="story-grid">
      <div class="story-card s-blue">
        <div class="story-num">01 &middot; Why Part 1 Understated It</div>
        <h3>Four in five large shifts never cross zero</h3>
        <p>
          A significant gene reversing direction is the symptom easiest to spot by eye, which is why Part 1 focused on sign flips. Across all <strong>18,892</strong> significant &ge;2-fold shifts in the 175 exposed cohorts, however, sign flips account for just <strong>19.4%</strong> (3,666), while <strong>80.6% (15,226 / 18,892) stay on the same side of zero</strong>, including three-quarters of shifts above 16-fold. Same-sign shifts are far sneakier: a gene jumping from <code>-0.3</code> to <code>-3.5</code> or shrinking from <code>+4.0</code> to <code>+1.2</code> never reverses direction, so R <code>DESeq2</code>&rsquo;s new sign-flip warning stays completely silent while candidate tables quietly warp.
        </p>
        <p>
          <strong>Right-tailed scale across 175 active cohorts:</strong> Damage is neither rare nor confined to a handful of outliers. <strong>44.0% (77 / 175)</strong> carry <strong>10 or more</strong> large significant shifts (median <strong>76</strong>, peaking at <strong>3,089</strong> in <a href="{paper_base}PMC13419425.html"><code>PMC13419425</code></a>), and another <strong>37.1% (65 / 175)</strong> carry <strong>1 to 9</strong> (still with a median worst shift of <strong>2.6 log2FC</strong>, ~6&times;). In <strong>10 studies</strong>, at least <strong>10%</strong> of all significant findings shift &ge;2-fold, peaking at <strong>29.9%</strong> in gene-level RNA-seq (<a href="{paper_base}PMC13723727.html"><code>PMC13723727</code></a>) and <strong>50.0%</strong> in 16S microbiome taxa (<a href="{paper_base}PMC9374303.html"><code>PMC9374303</code></a>), with a median worst-case error of <strong>3.45 log2FC (~11&times;)</strong> and <strong>75.4%</strong> of exposed cohorts still affected even at <code>baseMean &ge; 10</code>.
        </p>
        <p>
          <strong>Invisible to a sign-flip check, confirmed across packages:</strong> Twenty-four of the 142 shifted studies carry <strong>zero sign flips</strong> at all (for example, <a href="{paper_base}PMC8977517.html"><code>PMC8977517</code></a> in <em>Cell Reports</em> has 0 flips yet 17 large same-sign shifts up to 8.32 log2FC and 148 altered GSEA pathways). Across independent estimators (<code>limma-voom</code>, <code>limma-voomQW</code>, and group medians), <strong>77.4% to 80.3%</strong> of large shifts agree closer with Patched <code>DESeq2</code> (and <strong>86.1% to 96.0%</strong> on flips).
        </p>
      </div>

      <div class="story-card s-teal">
        <div class="story-num">02 &middot; The Hidden-DEG Trap &amp; File-Drawer Effect</div>
        <h3>Nobody checks raw counts for a gene sitting at zero</h3>
        <p>
          Every bioinformatician warns wet-lab teams to plot raw counts before chasing a flashy +5 log2FC hit. Almost nobody plots raw counts for a gene buried among ~20,000 tested genes near 0.0 that never made their DEG table.
        </p>
        <p>
          <strong>Why real genes get squashed to zero:</strong> When an extreme upward count spike sits in the <em>lower-expression (depleted)</em> group, <code>DESeq()</code> replaces it and returns a genuine <code>padj &lt; 0.01</code>. Original <code>lfcShrink()</code> keeps that <code>padj</code> but evaluates <code>apeglm</code>&rsquo;s negative-binomial likelihood on the <em>unreplaced</em> raw counts, where the spike pulls the raw likelihood peak itself near zero and <code>apeglm</code>&rsquo;s zero-centered Cauchy prior locks the shrunken fold change onto <code>~0.0</code>. In <a href="{paper_base}PMC9980163.html"><code>PMC9980163</code></a> (<em>Nature</em>, 2023), <code>Tom1l1</code> (<code>padj = 7.2e-6</code>) sits at <strong>0.00</strong> under default DESeq2 and jumps to <strong>-7.08 log2FC</strong> once patched (<code>limma-voom = -4.78</code>); in <a href="{paper_base}PMC8595642.html"><code>PMC8595642</code></a> (<em>Cell Reports</em>, 2021), <code>CA9</code> (<code>padj = 5.4e-5</code>) moves from <strong>-0.07</strong> to <strong>-3.59 log2FC</strong> (<code>limma-voom = -2.61</code>). Across 135 mapped studies, patching recovers <strong>7,729 gained vs. 4,839 lost DEGs</strong> (<strong>1.60:1</strong> overall, <code>p = 1.39e-4</code>; pure sub-threshold gains: <strong>3,815 vs. 1,900</strong> [<strong>2.01:1</strong>] downregulated and <strong>3,914 vs. 2,939</strong> [<strong>1.33:1</strong>] upregulated).
        </p>
        <p>
          <strong>The separate file-drawer consequence:</strong> Published papers are only the cohorts whose main story cleared significance despite this suppression. When dozens of genes in one pathway get damped together, a whole biological signal can look null: in our replay of <a href="{paper_base}PMC12541897.html"><code>PMC12541897</code></a> (<em>Glia</em>, 2025), 39 of 194 <code>HALLMARK_OXIDATIVE_PHOSPHORYLATION</code> members shifted, holding the pathway at <code>NES = +1.23</code> (<code>padj = 0.142</code>, non-significant) under default DESeq2 before jumping to <code>NES = +2.04</code> (<code>padj = 8.16e-8</code>) once patched. How many unpublished projects went into the file drawer after a flat volcano plot cannot be counted retrospectively.
        </p>
      </div>

      <div class="story-card s-amber">
        <div class="story-num">03 &middot; Pathway Scale &amp; Hidden Non-Significant Moves</div>
        <h3>Median 114 altered pathways per affected study, driven heavily by non-significant gene moves</h3>
        <p>
          Downstream pathway disruption is not a handful of edge-case calls. Across 135 mapped Human and Mouse cohorts, patching alters <strong>21,685</strong> pathway calls in total (<strong>median 114</strong> combined per affected study; <strong>60.7%</strong> alter &ge;50): ranked GSEA changes in <strong>88.1% (119 / 135)</strong> of studies (<strong>median 77</strong> per affected study, mean <strong>130.7</strong>, <strong>54.8%</strong> alter &ge;50) and DEG-only ORA changes in <strong>65.2% (88 / 135)</strong> of studies (<strong>median 28.5</strong> per affected study).
        </p>
        <p>
          <strong>Why it hits so broadly:</strong> Of all <strong>215,861</strong> moved features across the 175 active cohorts, <strong>159,893 (74.1%)</strong> are non-significant (<code>padj &ge; 0.05</code> or NA), including <strong>23,605</strong> &ge;2-fold shifts (<strong>55.5%</strong> of all &ge;2-fold shifts, present in <strong>89.7%</strong> of studies, median <strong>25</strong> per affected study) and <strong>18,913</strong> sign flips. Ranked GSEA ingests every finite-<code>padj</code> gene, so non-significant Cook-replaced moves scramble enrichment invisibly even when zero significant genes shift (<strong>14 of 20</strong> zero-large-shift mapped studies still alter GSEA; in <a href="{paper_base}PMC11157763.html"><code>PMC11157763</code></a>, 0 significant genes moved yet 830 non-significant genes shifted, changing <strong>198 GSEA pathways</strong> and inverting <code>REACTOME_ATTENUATION_PHASE</code> from <code>NES = -2.00</code> to <code>+2.03</code>).
        </p>
      </div>

      <div class="story-card s-red">
        <div class="story-num">04 &middot; R vs. Python Today</div>
        <h3>Opt-in in R DESeq2, fixed by default in PyDESeq2</h3>
        <p>
          When the authors of <a href="{paper_base}PMC10560290.html"><code>PMC10560290</code></a> noticed in 2023 that <code>lfcShrink()</code> ignored outlier replacement, they wrote a local patch directly into their Methods so shrunken fold changes matched <code>results()</code>. Years later, following <a href="https://github.com/thelovelab/DESeq2/issues/136" target="_blank" rel="noopener"><code>thelovelab/DESeq2#136</code></a> and Part 1, R <code>DESeq2 1.54.1</code> (Bioconductor 3.24) and <code>1.55.3</code> (<code>devel</code>) added an opt-in <code>useReplaced = TRUE</code> flag while keeping <strong><code>useReplaced = FALSE</code> as the default</strong>.
        </p>
        <p>
          Standard R scripts therefore still receive unreplaced shrinkage silently, and the new sign-reversal warning stays quiet on four of every five large shifts as well as the non-significant rank moves driving GSEA. Evaluating R <code>DESeq2</code>&rsquo;s warning predicate against archived replay outputs fires on <strong>0 / 15,572</strong> evaluable large same-sign shifts across all 190 cohorts, and <strong>14 authors</strong> among our 190 live replays only stayed safe because they exported unshrunk <code>results()</code> instead of <code>lfcShrink()</code>. By contrast, <strong>PyDESeq2</strong> (<a href="https://github.com/scverse/PyDESeq2/pull/565" target="_blank" rel="noopener"><code>scverse/PyDESeq2#565</code></a>) explicitly chose to diverge from R <code>DESeq2</code> on <code>main</code> so shrunken fold changes match their accompanying <em>p</em>-values out of the box.
        </p>
      </div>
    </div>
  </section>

  <section class="sec" id="landscape">
    <h2>Which Sciences Are Hit vs. Which Are Safe <small>Matching Figure 1B: why clinical n &ge; 7 fields get hit hard while classic bench molecular biology stays safe</small></h2>
    <p class="sec-lead">
      <code>DESeq()</code> automatically turns on Cook&rsquo;s-distance outlier replacement whenever at least one complete design cell (an identical row of the design matrix) has <strong>7 or more replicates (<code>n &ge; 7</code>)</strong>, creating the mismatch whenever analysts follow up with vignette-recommended <code>lfcShrink()</code> (<code>apeglm</code> or <code>normal</code>). Across 2,248 screened papers (matching Paper 2 Figure 1B, <em>Which Study Designs Are Safe vs. Exposed</em>), that single threshold divides biomedical science cleanly in two:
    </p>
    <div class="grid-2">
      <div class="card c-green">
        <h3>Which Fields &amp; Designs Stay Safe</h3>
        <p class="card-sub"><strong>1,474 / 2,248</strong> screened papers were unaffected by study design or shrinkage method</p>
        <ul>
          <li><strong>Molecular &amp; cell biology bench studies (<code>1,055</code> small-<code>n</code> designs, <code>n = 3&ndash;6</code>, 46.9%):</strong> classic <code>n = 3</code> to <code>6</code> cell-line knockouts, CRISPR/siRNA perturbations, inbred lab mouse experiments, developmental biology, plant trials, and yeast or microbial bench assays never cross DESeq2&rsquo;s <code>n &ge; 7</code> replacement cutoff.</li>
          <li><strong><code>ashr</code> shrinkage workflows (<code>135</code> studies):</strong> <code>type = "ashr"</code> shrinks the already-replaced Wald MLEs directly rather than refitting unreplaced raw counts.</li>
          <li><strong>Continuous-covariate &amp; paired models (<code>53</code> continuous + <code>37</code> paired):</strong> age, dose-response, continuous clinical score, and paired-subject designs rarely place 7 samples on an identical design-matrix row (alongside <code>193</code> other immune/no-shrinkage workflows and <code>1</code> author-patched study, <code>PMC10560290</code>).</li>
        </ul>
      </div>
      <div class="card c-red">
        <h3>Which Scientific Fields Get Hit (<code>n &ge; 7</code> Cohorts)</h3>
        <p class="card-sub"><strong>175 exposed active cohorts across 94 publication venues</strong> (158 gene-level RNA-seq + 17 non-gene count matrices)</p>
        <ul>
          <li><strong>Clinical patient &amp; population cohorts in six major fields:</strong> <strong>oncology</strong> (solid tumours, leukaemia, TCGA/clinical biopsy cohorts), <strong>immunology</strong> (autoimmunity, sorted immune subsets, CAR T trials), <strong>neurology</strong> (neurodegeneration, glia, epilepsy, psychiatry), <strong>infectious disease</strong> (COVID-19, sepsis, viral/bacterial cohorts), <strong>hepatology</strong> (MASLD/HCC, liver injury), and <strong>cardiology</strong> (heart failure, atrial fibrillation, vascular disease) routinely enrol <code>n &ge; 7</code> patients per arm where real inter-individual count spikes trigger Cook&rsquo;s replacement.</li>
          <li><strong>Multi-donor single-cell pseudobulk:</strong> donor-level pseudobulk analyses crossing <code>n &ge; 7</code> human donors per group inherit patient-level biological dispersion.</li>
          <li><strong>Non-gene clinical &amp; microbiome count matrices:</strong> tumour-tissue ATAC-seq peaks (e.g. <a href="{paper_base}PMC9719521.html" style="color:var(--accent);font-weight:600"><code>PMC9719521</code></a>, <em>Nature Communications</em> 2022: 1,513 sig. &ge;2-fold shifts across 120,560 sig. peaks), circulating miRNA/small RNA, and 16S microbiomes (e.g. <a href="{paper_base}PMC9374303.html" style="color:var(--accent);font-weight:600"><code>PMC9374303</code></a>, <em>Frontiers in Immunology</em> 2022: 4 of 8 = 50.0% of sig. taxa shifted &ge;2-fold).</li>
        </ul>
      </div>
    </div>
  </section>

  <section class="sec" id="mosaic">
    <h2>Live Volcano Wall <small>Up to 64 real replayed studies morphing in sync from Original to Patched DESeq2</small></h2>
    <p class="sec-lead">
      Watch what actually happens inside up to 64 published cohorts across <em>Nature</em>, <em>Nature Communications</em>, <em>Cell Reports</em>, <em>Cell Reports Medicine</em>, <em>eLife</em>, <em>Glia</em>, <em>JCI Insight</em>, <em>Leukemia</em>, and <em>bioRxiv</em>. Switch between <strong>4&times;4 (16)</strong>, <strong>6&times;6 (36)</strong>, and <strong>8&times;8 (64)</strong> views, or scrub manually between Original and Patched <code>lfcShrink()</code>. Because outlier-replaced <em>p</em>-values stay locked on the vertical axis while shrunken fold changes move horizontally, hidden DEGs erupt outward from <code>0.0</code> across <code>|LFC| = 1</code> in real time. Click any tile to inspect its full gene table and pathway dossier.
    </p>
    <div class="mosaic-toolbar">
      <div class="mosaic-left">
        <div class="seg-tabs" role="group" aria-label="Volcano wall grid density">
          <button type="button" class="seg-tab" data-mdense="4">4&times;4 (16)</button>
          <button type="button" class="seg-tab active" data-mdense="6">6&times;6 (36)</button>
          <button type="button" class="seg-tab" data-mdense="8">8&times;8 (64)</button>
        </div>
        <button type="button" class="mosaic-play-btn" id="mosaic-play">Pause</button>
      </div>
      <div class="mosaic-scrub-wrap">
        <span class="mosaic-end-lbl" id="mosaic-end-orig" title="Jump to Original DESeq2">Original DESeq2</span>
        <input type="range" id="mosaic-slider" class="mosaic-slider" min="0" max="1000" value="0" aria-label="Scrub between Original DESeq2 and Patched DESeq2">
        <span class="mosaic-end-lbl" id="mosaic-end-pat" title="Jump to Patched DESeq2">Patched DESeq2</span>
      </div>
      <div id="mosaic-state" class="mosaic-state-pill st-orig"><span class="mosaic-state-dot"></span>Showing: Original DESeq2 (Default)</div>
    </div>
    <div class="mosaic-legend">
      <div class="mosaic-legend-items">
        <span class="mosaic-leg-item"><span class="mosaic-dot" style="background:#94A3B8"></span>Unchanged background</span>
        <span class="mosaic-leg-item"><span class="mosaic-dot" style="background:#0F766E"></span>Hidden DEGs erupting across |LFC| = 1</span>
        <span class="mosaic-leg-item"><span class="mosaic-dot" style="background:#D97706"></span>DEGs falling below |LFC| = 1</span>
        <span class="mosaic-leg-item"><span class="mosaic-dot" style="background:#B91C1C"></span>Zero-crossing sign flips</span>
      </div>
      <span class="mosaic-hint">Click any tile to open its full interactive dossier &rarr;</span>
    </div>
    <div id="mosaic-grid" class="mosaic-grid g6"></div>
  </section>

  <section class="sec" id="lookup">
    <h2>The 190-Study Compendium <small>Inspect the exact Original vs. Patched DESeq2 change in every paper</small></h2>
    <p class="sec-lead">
      Every eligible open-data study from the 2,248-paper PubMed Central screen was re-executed from raw counts through one standardized pipeline (158 gene-level RNA-seq studies plus 17 non-gene DESeq2 count matrices, alongside 15 unaffected workflow controls). Click any paper to open its interactive gene table, 6-database pathway breakdown, animated volcano plot, cross-package comparators, and downstream citation dossier.
    </p>

    <div class="mode-bar">
      <div class="seg-tabs" role="tablist">
        <button type="button" class="seg-tab active" data-mode="replayed">190 Live-Replayed Studies</button>
        <button type="button" class="seg-tab" data-mode="screened">All 2,248 Screened PMC Papers</button>
      </div>
      <div class="controls" id="replayed-extra" style="margin:0">
        <select id="comp-journal" aria-label="Filter by publication venue">{''.join(j_opts)}</select>
        <select id="comp-sort" aria-label="Sort studies">
          <option value="shifts" selected>Sort: Most &ge;2-Fold Shifts</option>
          <option value="pct">Sort: Highest % of Sig. Shifted</option>
          <option value="gained">Sort: Most Features Gained After Patching</option>
          <option value="cites">Sort: Most Cited (OpenAlex)</option>
          <option value="fgsea">Sort: Most Ranked GSEA Changed</option>
          <option value="ora">Sort: Most Deterministic ORA Changed</option>
          <option value="year">Sort: Newest Year</option>
        </select>
      </div>
    </div>

    <div class="controls">
      <input type="search" id="comp-search" placeholder="Filter by PMCID, title, journal, DOI, or assay type...">
      <div class="pill-bar" id="replayed-pills">
        <button type="button" class="pill active" data-rfilter="all">All Exposed Active (175)</button>
        <button type="button" class="pill" data-rfilter="ge10">&ge;10 Sig. Shifts (77)</button>
        <button type="button" class="pill" data-rfilter="gained">Mapped DEGs Gained (103)</button>
        <button type="button" class="pill" data-rfilter="pathways">Pathways Changed (121)</button>
        <button type="button" class="pill" data-rfilter="zflip">Zero-Flip Shifts (24)</button>
        <button type="button" class="pill" data-rfilter="nonsig">Non-Sig GSEA Only (8)</button>
        <button type="button" class="pill" data-rfilter="ctrl">Unaffected Controls (15)</button>
      </div>
      <div class="pill-bar" id="screened-pills" style="display:none">
        <button type="button" class="pill active" data-sfilter="all">All Screened ({len(screened):,})</button>
        <button type="button" class="pill" data-sfilter="replayed">Replayed Active ({sc_replayed_n:,})</button>
        <button type="button" class="pill" data-sfilter="control">Unaffected Controls ({sc_ctrl_n:,})</button>
        <button type="button" class="pill" data-sfilter="immune">Unaffected / Immune ({sc_immune_n:,})</button>
        <button type="button" class="pill" data-sfilter="blocked">Blocked Open Data ({sc_blocked_n:,})</button>
        <button type="button" class="pill" data-sfilter="excluded">Excluded / Benchmark ({sc_excl_n:,})</button>
      </div>
    </div>

    <div class="chips-row">
      <span>Jump straight to:</span>
      <a class="chip" href="{paper_base}PMC12704925.html">PMC12704925 &middot; Nature (356 cites, 13 gained DEGs)</a>
      <a class="chip" href="{paper_base}PMC9980163.html">PMC9980163 &middot; Nature (251 gained, 15.6% sig.)</a>
      <a class="chip" href="{paper_base}PMC8595642.html">PMC8595642 &middot; Cell Reports (217 gained vs 9 lost)</a>
      <a class="chip" href="{paper_base}PMC8977517.html">PMC8977517 &middot; Cell Reports (0 flips, 148 GSEA)</a>
      <a class="chip" href="{paper_base}PMC11157763.html">PMC11157763 &middot; 0 sig shifts, 198 GSEA</a>
      <a class="chip" href="{paper_base}PMC13419425.html">PMC13419425 &middot; bioRxiv (1,436 gained DEGs)</a>
    </div>

    <div class="status-bar">
      <span id="comp-status"></span>
    </div>
    <div id="ctrl-banner" class="ctrl-banner" role="note">
      <strong>Published outputs unaffected:</strong> these 15 studies cited <code>lfcShrink()</code> in Methods or code but exported unshrunk <code>results()</code> tables, an <code>ashr</code>-compatible table, or an immune contrast. Grey values show only the simulated effect if shrunken <code>lfcShrink()</code> estimates were used in the reported table under our standard test, not errors in the published papers.
    </div>
    <div class="tbl-wrap">
      <table class="comp-tbl" id="comp-table">
        <colgroup id="comp-colgroup"></colgroup>
        <thead id="comp-thead"></thead>
        <tbody id="comp-tbody"></tbody>
      </table>
    </div>
    <div class="pager" id="comp-pager">
      <span id="comp-pager-summary"></span>
      <div class="pager-btns">
        <button type="button" class="pager-btn" id="comp-prev">&larr; Previous</button>
        <span class="pager-info" id="comp-pager-info"></span>
        <button type="button" class="pager-btn" id="comp-next">Next &rarr;</button>
      </div>
    </div>
  </section>

  <section class="sec" id="rerun">
    <h2>Rerun Your Contrast in 5 Seconds <small>Check whether your gene list or pathway figure points in a different direction</small></h2>
    <p class="sec-lead">
      Impact is heavily right-tailed: 44.0% of exposed cohorts carry 10 or more large significant shifts, 37.1% carry 1 to 9, and 18.9% have none. You cannot tell from a finished DEG table whether your dataset sat in the quiet tail or quietly lost dozens of candidate hits below <code>|LFC| = 1</code>. Before investing bench time in any <code>n &ge; 7</code> DESeq2 contrast, compare <strong>Original</strong> and <strong>Patched</strong> <code>lfcShrink()</code> directly on your <code>dds</code> object:
    </p>
    <div class="code-card">
      <button type="button" class="btn-copy" id="copy-r-btn" data-copy-target="r-code-block">Copy R code</button>
      <pre id="r-code-block">{html.escape(r_snippet)}</pre>
    </div>
    <div class="note-box">
      <p style="margin:0 0 8px">
        <strong>Upstream status (verified live, December 2026):</strong> In Bioconductor 3.24 (<code>DESeq2 1.54.1</code>; <code>1.55.3</code> in <code>devel</code>), R DESeq2 added an opt-in <code>useReplaced = TRUE</code> argument to <code>lfcShrink()</code> (tracked in <a href="https://github.com/thelovelab/DESeq2/issues/136" target="_blank" rel="noopener"><code>thelovelab/DESeq2#136</code></a>). The default path (<code>useReplaced = FALSE</code>) was broken and <strong>remains broken by default today</strong>: standard callers still receive unreplaced shrinkage, accompanied only by an informational message when <code>quiet = FALSE</code> and a warning restricted to MLE-versus-MAP sign flips at <code>padj &lt; alpha</code> (default <code>alpha = 0.1</code>).
      </p>
      <p style="margin:0 0 8px">
        <strong>Why the warning misses most shifts:</strong> Evaluating that row predicate against archived replay outputs (not counts of historical runtime warnings), it triggers on <code>0 / 15,572</code> evaluable large same-sign shifts across all 190 cohorts, leaving 4 of 5 large active shifts (<strong>80.6%</strong>, 15,226 features) silent. Among the <strong>23,605</strong> non-significant (<code>padj &ge; 0.05</code> or NA) Cook-replaced shifts in active studies, all 23,605 sit outside the predicate at <code>alpha = 0.05</code>; at default <code>alpha = 0.1</code>, 21,129 are excluded by <code>padj</code> alone, 2,476 fall in <code>0.05 &le; padj &lt; 0.1</code>, 807 satisfy the full opposite-sign predicate, and 22,798 of the 23,605 do not. Yet <strong>16,509</strong> finite-<code>padj</code> deduplicated genes from that pool enter mapped ranked GSEA across 122 of 135 active cohorts.
      </p>
      <p style="margin:0">
        <strong>Python vs. R fix:</strong> Python&rsquo;s <strong>PyDESeq2</strong> (<a href="https://github.com/scverse/PyDESeq2/pull/565" target="_blank" rel="noopener"><code>scverse/PyDESeq2#565</code></a>, merged 4 December 2026) fixed this as the <strong>default behaviour on <code>main</code></strong>, choosing to always fit outlier-replaced counts so shrunken LFCs stay consistent with the Wald statistic and p-value in the same row (genes left all-zero after replacement retain an LFC of <code>0</code>). In R, pass <code>useReplaced = TRUE</code> on DESeq2 &ge; 1.54.1 or use the two-line <code>counts(dds_patched) &lt;- counts(dds, replaced = TRUE)</code> copy above (verified numerically identical on <code>PMC10298524</code> in <code>DESeq2 1.55.1</code>). Match <code>type = "apeglm"</code> or <code>"normal"</code> to your original call, or rank GSEA by the already-replaced Wald <code>stat</code>. Note also that <code>DESeq2::summary(res)</code> counts <code>baseMean &gt; 0 &amp; is.na(pvalue)</code> (<code>R/methods.R:813,827</code>), so refit Cook-replaced features with finite p-values contribute 0 to its printed outlier tally (masked unreplaced outliers with <code>NA</code> p-values still increment it, e.g. when <code>n &lt; 7</code>).
      </p>
    </div>
  </section>

  <section class="sec" id="evidence">
    <h2>Evidence at Scale <small>Summary of shift, hidden-DEG, six-database pathway, and cross-package concordance results</small></h2>
    <div class="ev-tabs">
      <button type="button" class="pill active" data-evtab="shifts">1. Heavy-Tailed Shifts &amp; Hidden DEGs</button>
      <button type="button" class="pill" data-evtab="pathways" id="pathways">2. Pathway Scale &amp; Non-Sig Moves (6 DBs)</button>
      <button type="button" class="pill" data-evtab="spectrum">3. All 175 Studies Ranked &amp; Cross-Package Checks</button>
    </div>

    <div class="ev-panel active" id="ev-shifts">
      <div class="grid-2">
        <div class="card">
          <h3>Heavy-Tailed Impact Across 175 Exposed Studies</h3>
          <p class="card-sub">Studies grouped by objective count bands of significant (<code>padj &lt; 0.05</code>) &ge;2-fold shifted features (80.6% of those shifted features stay same-sign)</p>
          <div class="bar-row">
            <div class="bar-head"><strong>&ge;10 Sig. Shifts</strong><span style="font-family:var(--mono)">44.0% (77 / 175) &middot; med 76 features</span></div>
            <div class="bar-track"><div class="bar-fill" style="width:44.0%;background:var(--red)"></div></div>
          </div>
          <div class="bar-row">
            <div class="bar-head"><strong>1&ndash;9 Sig. Shifts</strong><span style="font-family:var(--mono)">37.1% (65 / 175) &middot; med 2 features (med max 2.6 LFC)</span></div>
            <div class="bar-track"><div class="bar-fill" style="width:37.1%;background:#D97706"></div></div>
          </div>
          <div class="bar-row">
            <div class="bar-head"><strong>0 Large Sig. Shifts</strong><span style="font-family:var(--mono)">18.9% (33 / 175) &middot; 14/20 mapped studies shift GSEA</span></div>
            <div class="bar-track"><div class="bar-fill" style="width:18.9%;background:#94A3B8"></div></div>
          </div>
          <p style="font-size:.82rem;color:var(--soft);margin:14px 0 0">
            Across <strong>18,892</strong> significant &ge;2-fold shifted features in 175 active studies, <strong>15,226 (80.6%)</strong> remain on the same side of zero (76.3% at &ge;4-fold; 75.4% at &ge;16-fold). Per study, an average of <strong>2.01%</strong> of significant features shift &ge;2-fold (median 0.34% overall, 0.69% among shifted studies; <strong>5.58%</strong> mean for any significant shift; pooled 1.60% at &ge;2-fold and 4.75% for any shift across 1.18M significant features), reaching &ge;10% in 10 cohorts (29.9% in gene-level RNA-seq <code>PMC13723727</code> and 50.0% in 16S taxa <code>PMC9374303</code>), with a median worst significant shift of 3.45 log2FC (~11&times;).
          </p>
        </div>
        <div class="card">
          <h3>DEGs Gained vs. Lost After Patching (Standardized |LFC| &ge; 1, 135 Active Human &amp; Mouse Studies)</h3>
          <p class="card-sub">Patched DESeq2 gains hidden DEGs at a 1.60:1 ratio over losses (7,729 vs. 4,839, or 59.7% more; paired Wilcoxon <code>p = 1.39e-4</code> across 135 active cohorts, and 1.62:1 / <code>p = 4.18e-5</code> across all 144 mapped cohorts)</p>
          <div class="bar-row">
            <div class="bar-head"><strong>Gained after patching (hidden DEGs)</strong><span style="font-family:var(--mono);color:#0F766E;font-weight:700;white-space:nowrap">7,729 DEGs (103/135 studies)</span></div>
            <div class="bar-track"><div class="bar-fill" style="width:100%;background:#0D9488"></div></div>
          </div>
          <div class="bar-row">
            <div class="bar-head"><strong>Lost after patching (Original DESeq2)</strong><span style="font-family:var(--mono);color:#B45309;font-weight:700;white-space:nowrap">4,839 DEGs (87/135 studies)</span></div>
            <div class="bar-track"><div class="bar-fill" style="width:62.6%;background:#D97706"></div></div>
          </div>
          <div class="bar-row" style="margin-top:14px">
            <div class="bar-head"><strong>Pure sub-threshold downregulated (LFC &le; -1)</strong><span style="font-family:var(--mono)">3,815 gained vs. 1,900 lost (2.01:1)</span></div>
            <div class="bar-track"><div class="bar-fill" style="width:100%;background:#0F766E"></div></div>
          </div>
          <div class="bar-row">
            <div class="bar-head"><strong>Pure sub-threshold upregulated (LFC &ge; +1)</strong><span style="font-family:var(--mono)">3,914 gained vs. 2,939 lost (1.33:1)</span></div>
            <div class="bar-track"><div class="bar-fill" style="width:66.2%;background:#14B8A6"></div></div>
          </div>
          <p style="font-size:.82rem;color:var(--soft);margin:14px 0 0">
            Pure sub-threshold counts sum exactly to <strong>7,729 gained vs. 4,839 lost</strong> (3,815 + 3,914 vs. 1,900 + 2,939). Evaluated as direction-specific <code>|LFC| &ge; 1</code> sets (which also include <strong>762</strong> sign-inverting DEGs exceeding <code>|LFC| &ge; 1</code> in both arms), downregulated calls gain <strong>4,204 vs. 2,273 lost</strong> (1.85:1) and upregulated calls gain <strong>4,287 vs. 3,328 lost</strong> (1.29:1). At the study level, <strong>75 studies gained more DEGs after patching than they lost, versus 30 the other way</strong> (2.5:1); <strong>46.7%</strong> gained &ge;10 hidden DEGs and <strong>25.2%</strong> gained &ge;50.
          </p>
        </div>
      </div>
    </div>

    <div class="ev-panel" id="ev-pathways">
      <div class="mag-callout-grid">
        <div class="mag-pill">
          <div class="mp-lbl">Ranked GSEA (119 / 135)</div>
          <div class="mp-val">88.1% &middot; Med 77</div>
          <div class="mp-sub"><strong>15,551</strong> altered calls; mean <strong>130.7</strong> per affected study; <strong>54.8%</strong> alter &ge;50 pathways.</div>
        </div>
        <div class="mag-pill mp-teal">
          <div class="mp-lbl">DEG-Only ORA (88 / 135)</div>
          <div class="mp-val">65.2% &middot; Med 28.5</div>
          <div class="mp-sub"><strong>6,134</strong> altered deterministic ORA calls; mean <strong>69.7</strong> per affected study.</div>
        </div>
        <div class="mag-pill mp-amber">
          <div class="mp-lbl">Combined 6-DB Impact</div>
          <div class="mp-val">21,685 &middot; Med 114</div>
          <div class="mp-sub"><strong>121 / 135 (89.6%)</strong> affected; <strong>60.7%</strong> of all 135 mapped studies alter &ge;50 calls.</div>
        </div>
        <div class="mag-pill mp-red">
          <div class="mp-lbl">Non-Sig Moves (padj &ge; 0.05)</div>
          <div class="mp-val">159,893 (74.1%)</div>
          <div class="mp-sub"><strong>23,605</strong> &ge;2-fold shifts (55.5% of all &ge;2-fold moves; 89.7% of studies, med 25) &amp; <strong>18,913</strong> sign flips.</div>
        </div>
      </div>
      <div class="grid-2">
        <div class="card">
          <h3>How Often Each Pathway Database Changes (135 Active Human &amp; Mouse Studies)</h3>
          <p class="card-sub">Share of mapped Human and Mouse studies with at least one changed pathway call (<code>padj &lt; 0.05</code>) between Original and Patched DESeq2</p>
          <div class="legend-row">
            <span class="legend-item"><span class="legend-swatch" style="background:var(--accent)"></span>Ranked GSEA (all mapped genes)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--teal)"></span>Deterministic ORA (DEGs only, |LFC| &ge; 1)</span>
          </div>
          <div id="chart-6db"></div>
          <p style="font-size:.8rem;color:var(--soft);margin:12px 0 0">
            Even in the <strong>38</strong> mapped studies that had <strong>zero sign flips</strong> (meaning DESeq2&rsquo;s new sign-reversal warning never fires), <strong>71.1% (27 / 38)</strong> still alter ranked GSEA across these six databases.
          </p>
        </div>
        <div class="card">
          <h3>Per-Study Pathway Magnitude &amp; Invisible Non-Significant Gene Moves</h3>
          <p class="card-sub">Why patching alters a median of 114 pathway calls per affected study across GSEA (88.1%) and ORA (65.2%)</p>
          <p style="font-size:.85rem;color:var(--soft);margin:0 0 10px">
            <strong>1. Non-significant genes dominate the moved pool and contaminate GSEA invisibly:</strong> Across 175 active cohorts, <strong>159,893 (74.1%)</strong> of all 215,861 moved features are non-significant (<code>padj &ge; 0.05</code> or NA), including <strong>23,605</strong> &ge;2-fold shifts (<strong>55.5%</strong> of all &ge;2-fold shifts, present in <strong>157 / 175 = 89.7%</strong> of studies, median <strong>25</strong> per affected study) and <strong>18,913</strong> sign flips. Ranked GSEA ingests every finite-<code>padj</code> gene (16,509 mapped finite-<code>padj</code> &ge;2-fold non-significant genes across 122 of 135 mapped studies), so even among the 33 cohorts with zero large significant shifts, <strong>14 of 20 mapped studies</strong> still alter 6-database GSEA. In <a href="{paper_base}PMC11157763.html" style="color:var(--accent);font-weight:600"><code>PMC11157763</code></a> (<em>Cell Communication and Signaling</em>, 2024), 132 non-significant genes shifted &ge;2-fold (median <code>padj = 0.9999</code>), altering <strong>198 GSEA pathways</strong> (published results stayed safe because the authors excluded <code>GSE167490</code> downstream and ranked <code>PROGENy</code> by preserved Wald <code>stat</code>).
          </p>
          <p style="font-size:.85rem;color:var(--soft);margin:0 0 10px">
            <strong>2. Broad rank moves and DEG-cutoff crossings compound across pathways:</strong> Across 175 active cohorts, an average of <strong>5.6% of all tested features</strong> shift (5.54% pooled across 3.90M features; &ge;5% of all tested features in 56 studies and &ge;10% in 28; median <strong>199 shifted features/study</strong>). Coordinated rank moves across shared pathway members push GSEA <code>NES</code> and <code>padj</code> across <code>0.05</code> (as in <a href="{paper_base}PMC12541897.html" style="color:var(--accent);font-weight:600"><code>PMC12541897</code></a>, where 39 of 194 <code>HALLMARK_OXIDATIVE_PHOSPHORYLATION</code> genes moved), while shifts crossing <code>|LFC| = 1</code> alter 100% deterministic ORA calls in <strong>65.2% (88 / 135)</strong> of mapped studies (<strong>median 28.5</strong> per affected study).
          </p>
          <div class="note-box" style="margin:10px 0 0">
            <strong>Magnitude &amp; robustness check:</strong> <strong>60.7% (82 / 135)</strong> of mapped studies alter &ge;50 combined pathway calls (median <strong>114</strong> per affected study; max 957), <strong>54.8% (74 / 135)</strong> alter &ge;50 ranked GSEA pathways (median <strong>77</strong> per affected study, mean <strong>130.7</strong>), and <strong>61.5% (83 / 135)</strong> change a significant pathway call with <code>|&Delta;NES| &ge; 0.2</code> on that same pathway (4,480 of 15,551 calls; 85.9% reach study-level <code>max |&Delta;NES| &ge; 0.2</code>).
          </div>
        </div>
      </div>
    </div>

    <div class="ev-panel" id="ev-spectrum">
      <div class="grid-2">
        <div class="card">
          <h3>Impact Doesn&rsquo;t Stop at the Worst Outliers (All 175 Studies Ranked)</h3>
          <p class="card-sub">All 175 exposed studies ordered from #1 (most &ge;2-fold shifted features) down to #175 (zero large shifts). Teal = % of mapped Human/Mouse studies gaining hidden DEGs &middot; Blue = % with changed 6-database pathways</p>
          <div id="chart-tiers"></div>
          <p style="font-size:.8rem;color:var(--soft);margin:12px 0 0">
            You might expect pathway damage to live only in the worst 25 studies. Ranking all 175 studies from most shifted (#1) to least shifted (#175) shows the opposite: even studies with just <strong>1 to 8</strong> large significant gene shifts (#81 to #142) still alter pathways in <strong>80% to 88%</strong> of mapped Human/Mouse datasets, and even the quietest 33 studies with <strong>zero</strong> large significant shifts (#143 to #175) still shift ranked GSEA in <strong>70%</strong> (14 of 20) of mapped studies. Those quieter lower bands (#111 to #175) alone account for <strong>2,136</strong> downstream citations.
          </p>
        </div>
        <div class="card">
          <h3>Cross-Package Concordance vs. Unreplaced CPM Arithmetic Mean</h3>
          <p class="card-sub">Dark bar: ~19,300 &ge;2-fold shifts closer to Patched &middot; Light bar: 5,769 zero-crossing flips (voomQW: 5,763)</p>
          <div id="chart-comp"></div>
          <p style="font-size:.8rem;color:var(--soft);margin:12px 0 0">
            Independent robust estimators align strongly with <strong>Patched DESeq2</strong> (77.4% to 80.3% on large shifts; 86.1% to 96.0% on flips), whereas the <strong>unreplaced CPM arithmetic mean</strong> tracks Original DESeq2 (26.5% closer to Patched; replaced Spearman 0.872 vs. 0.563).
          </p>
          <p style="font-size:.78rem;color:var(--soft);margin:8px 0 0">
            <strong>114-cohort companion benchmark (<code>edgeR 4.4.0</code> / <code>limma 3.62.1</code>):</strong> Among significant (<code>BH &lt; 0.05</code>) directional flip confirmations, <code>limma-voom</code> agrees with Patched DESeq2 at <strong>2,332 vs. 33</strong> (70.7:1; 93.33% overall flip agreement, 3,430/3,675) and <code>limma-voomQW</code> at <strong>2,592 vs. 50</strong> (51.8:1; 93.88% overall, 3,450/3,675). By contrast, unweighted <code>edgeR::glmQLFit(robust = TRUE)</code> tracks the unreplaced negative-binomial mean (17.97% flip agreement, 660/3,673 across 113 completed bundles with 1 <code>SIGBUS</code> failure in <code>PMC13588362</code>; 32 vs. 1,021 at <code>BH &lt; 0.05</code>), because <code>robust = TRUE</code> moderates quasi-likelihood dispersion shrinkage without observation-level Huber weights (<code>edgeR::estimateGLMRobustDisp()</code>) to downweight individual count spikes in the mean model.
          </p>
        </div>
      </div>
    </div>
  </section>

  <section class="sec" id="claims">
    <h2>Hidden Supporting Biology &amp; Table-Level Shifts <small>Full-text 4-stage audit of all 175 / 175 active PMC articles</small></h2>
    <p class="sec-lead">
      A shifted gene or perturbed pathway in a standardized replay does not mean a paper&rsquo;s central conclusion broke, and <strong>none of the cases below reflect author error</strong>. To see how default <code>DESeq2::lfcShrink()</code> actually interacted with published biology, we audited the full PMC text, tables, figures, and supplements of all <strong>175 / 175</strong> exposed active studies across four independent verification stages: full-text JATS XML screening against every replay table, two independent read-only cross-audits of every candidate against primary prose, tables, and supplements, and targeted live R + Fisher GO:BP re-execution on the two borderline cohorts. Across the corpus, <strong>164 / 175 (93.7%)</strong> papers keep their overarching thesis intact and <strong>0</strong> suffer an unconditional invalidation. Among the <strong>11 / 175 (6.3%)</strong> confirmed direct cases, the majority (<strong>6 / 11</strong>, 3.4%) are <strong>hidden supporting biology recovered by patching</strong> that strengthens the authors&rsquo; own hypothesis (plus 1 conditional Figure 4d sensitivity), while a smaller set (<strong>5 / 11</strong>, 2.9%) show software-induced single-sample outlier inflation in specific printed table entries or cutoff gates while the broader thesis stands.
    </p>

    <div class="claim-strip">
      <div class="claim-stat cs-green">
        <div class="lbl">Overarching Claims Intact</div>
        <div class="val">164 / 175 (93.7%)</div>
        <div class="sub"><strong>0</strong> unconditional full-thesis invalidations (1 conditional Figure 4d sensitivity flagged in <code>PMC12541897</code> if an LFC cutoff was used).</div>
      </div>
      <div class="claim-stat cs-amber">
        <div class="lbl">Hidden Supporting Biology</div>
        <div class="val">6 / 175 (3.4%)</div>
        <div class="sub">Patching rescues suppressed biomarkers or pathways that strengthen the authors&rsquo; own hypothesis (plus conditional Fig. 4d sensitivity).</div>
      </div>
      <div class="claim-stat cs-red">
        <div class="lbl">Software-Inflated Values &amp; Cutoffs</div>
        <div class="val">5 / 175 (2.9%)</div>
        <div class="sub">Single-sample outliers inflating specific printed table LFCs 3.6&times; to 7.0&times; linearly or shifting cutoff gates (<strong>11 / 175 = 6.3%</strong> total).</div>
      </div>
    </div>

    <div class="why-survived">
      <h3>Why 164 of 175 Published Papers Survived Intact</h3>
      <p>
        Finding large computational shifts in 81% of cohorts alongside intact overarching conclusions in 93.7% is not a contradiction. Reading all 175 full texts revealed four consistent firebreaks that kept most biological stories standing:
      </p>
      <div class="why-grid">
        <div class="why-item">
          <strong>1. Orthogonal wet-lab &amp; TPM checks</strong>
          Mechanistic and clinical studies routinely confirmed headline genes via RT-qPCR, flow cytometry, Western blots, or TPM/<code>rlog</code> boxplots that never passed through <code>lfcShrink()</code>.
        </div>
        <div class="why-item">
          <strong>2. Unshrunk MLEs &amp; Wald <code>stat</code></strong>
          Many groups ran <code>apeglm</code> for supplementary plots but printed unshrunk <code>results()</code> LFCs in main tables or ranked GSEA by the already-replaced Wald <code>stat</code> column.
        </div>
        <div class="why-item">
          <strong>3. Hits landing on unmentioned genes</strong>
          In broad clinical cohorts with thousands of DEGs, Cook&rsquo;s replacement frequently struck high-variance peripheral transcripts rather than the 5 to 15 headline markers named in Results.
        </div>
        <div class="why-item">
          <strong>4. Suppression hides unseen biology</strong>
          Because default <code>apeglm</code> squashes real signals toward zero (1.60:1 hidden vs. lost DEGs), expected claims survived via main-text checks while unexpected or supporting discoveries vanished quietly from supplementary tables.
        </div>
      </div>
    </div>

    <h3 class="claims-subhead">Six Case-Study Spotlights <small>Leading with hidden supporting biology recovered by patching (4), followed by software-inflated printed values and cutoffs (2)</small></h3>
    <div class="spotlight-grid">
      <article class="spot-card sc-amber">
        <div class="spot-meta">
          <span class="spot-pmcid">PMC10721793 <span class="spot-pmid">&middot; PMID 38097562</span></span>
          <span class="tag t-tar">Hidden Biology Recovered</span>
        </div>
        <div class="spot-venue"><em>Nature Communications</em> (2023) &middot; 54 citations</div>
        <h4>Patching strengthens the title mechanism: <code>IFNGR1</code> &amp; Type II IFN unmasked</h4>
        <div class="spot-delta">IFNGR1: -0.079 &rarr; -1.093 &middot; GOBP_RESPONSE_TO_TYPE_II_INTERFERON: padj 0.0534 &rarr; 4.56e-6 (10 &rarr; 24/135)</div>
        <p>
          In sorted human blood ILC2s (19 IPF vs. 12 healthy controls; <code>GSE194244</code>), default <code>apeglm</code> flattened the study&rsquo;s central receptor <code>IFNGR1</code> (<code>padj = 0.0019</code>) to <code>-0.079</code>, whereas patching recovers <code>-1.093</code> (<code>voom = -1.52</code>, matching Fig. 8d&rsquo;s TPM test). Published Fig. 8b&rsquo;s upregulated GO arm (<code>LFC &gt; 5</code>) is invariant, whereas in an audit-defined downregulated GO:BP arm (<code>LFC &lt; -1</code>) of that 19 vs. 12 contrast, patching unmasks the paper&rsquo;s title pathway <code>GOBP_RESPONSE_TO_TYPE_II_INTERFERON</code> (<code>padj = 0.0534 &rarr; 4.56e-6</code>, <code>10 &rarr; 24/135</code> genes).
        </p>
        <div class="spot-foot">
          <span class="spot-foot-note">533 gained DEGs &middot; Fig. 8b UP invariant</span>
          <div class="spot-links">
            <a class="case-link" href="{paper_html_href}#case-PMC10721793">Forensic Case Study &rarr;</a>
            <a class="inspect-link" href="{paper_base}PMC10721793.html">Interactive Dossier &rarr;</a>
          </div>
        </div>
      </article>

      <article class="spot-card sc-amber">
        <div class="spot-meta">
          <span class="spot-pmcid">PMC7650662 <span class="spot-pmid">&middot; PMID 32992503</span></span>
          <span class="tag t-tar">Hidden Biology Recovered</span>
        </div>
        <div class="spot-venue"><em>Cancers</em> (2020) &middot; 9 citations</div>
        <h4>Headline AML antigen <code>SAGE1</code> rescued from flat 0.11 to +2.51 (5.7&times;)</h4>
        <div class="spot-delta">SAGE1: printed 0.11 (+0.12 orig) &rarr; +2.51 patched (5.7&times; vs. 1.1&times;)</div>
        <p>
          In TCGA-LAML Poor vs. Good risk adults (32 vs. 17; Table 1C), cancer-testis antigen <code>SAGE1</code> (<code>padj = 0.0047</code>) is printed verbatim at a nearly flat <code>log2FC = 0.11</code> (<code>+0.12</code> in Original replay). Patching rescues <code>SAGE1</code> to <strong>+2.51</strong> (<code>voom = +1.34</code>, <code>MLE = +3.87</code>), aligning adult TCGA-LAML with the authors&rsquo; paediatric TARGET cohort (<code>+4.80</code>); survival curves stayed intact via <code>rlog</code> quartiles and <code>padj &lt; 0.01</code>.
        </p>
        <div class="spot-foot">
          <span class="spot-foot-note">Aligns adult &amp; paediatric cohorts</span>
          <div class="spot-links">
            <a class="case-link" href="{paper_html_href}#case-PMC7650662">Forensic Case Study &rarr;</a>
            <a class="inspect-link" href="{paper_base}PMC7650662.html">Interactive Dossier &rarr;</a>
          </div>
        </div>
      </article>

      <article class="spot-card sc-amber">
        <div class="spot-meta">
          <span class="spot-pmcid">PMC11578155 <span class="spot-pmid">&middot; PMID 39546296</span></span>
          <span class="tag t-tar">Hidden Biology Recovered</span>
        </div>
        <div class="spot-venue"><em>IOVS</em> (2024) &middot; 12 citations</div>
        <h4>Patching rescues qPCR-validated <code>SIK1</code> from +0.0007 to +1.97 in supplements</h4>
        <div class="spot-delta">SIK1: +0.0007 &rarr; +1.97 &middot; NPIPB5: -0.0011 &rarr; -2.58</div>
        <p>
          In 60 wet AMD vs. 64 cataract sera, sparse serum counts shrank most DEGs even after patching (279/284), leading the authors to print unshrunk Wald LFCs in main Table 3 while publishing <code>apeglm</code> outputs in Supp. Figs. S1/S2. Specifically on their RT-qPCR-validated lead biomarker <code>SIK1</code> (<code>padj = 0.034</code>, <strong>2.6&times;</strong> up by qPCR) and <code>NPIPB5</code>, patching restores <code>SIK1</code> from <code>+0.0007</code> to <code>+1.97</code> and <code>NPIPB5</code> from <code>-0.0011</code> to <code>-2.58</code>, matching their bench validation.
        </p>
        <div class="spot-foot">
          <span class="spot-foot-note">Main Table 3 used MLEs &middot; 279/284 sparse</span>
          <div class="spot-links">
            <a class="case-link" href="{paper_html_href}#case-PMC11578155">Forensic Case Study &rarr;</a>
            <a class="inspect-link" href="{paper_base}PMC11578155.html">Interactive Dossier &rarr;</a>
          </div>
        </div>
      </article>

      <article class="spot-card sc-amber">
        <div class="spot-meta">
          <span class="spot-pmcid">PMC12541897 <span class="spot-pmid">&middot; PMID 40814757</span></span>
          <span class="tag t-tar">Two Outlier Mice &middot; Conditional</span>
        </div>
        <div class="spot-venue"><em>Glia</em> (2025) &middot; 12 citations &middot; Conditional Fig. 4d sensitivity</div>
        <h4>Two outlier mice mask 78/78 <code>KO-LPS</code> genes; conditional Fig. 4d check</h4>
        <div class="spot-delta">S23 (777 rep) &amp; S27 (501 rep) &middot; 0 diff at padj&lt;0.05 vs. 16 &rarr; 0 GO:BP at |LFC| &ge; 0.5</div>
        <p>
          Two outlier mice (<code>KO4339-6-3_S23</code> in <code>WT_LPS</code> and <code>KO4339-7-3_S27</code> in <code>KO_NS</code>) carry 8&times;&ndash;14&times; ribosomal spikes that flip <strong>78 / 78</strong> <code>KO-LPS</code> genes while the other 27 mice upregulate them identically in WT and KO. Pure <code>padj &lt; 0.05</code> leaves Fig. 4d&rsquo;s Venn invariant (<code>0</code> diff), whereas under any <code>|LFC| &ge; 0.5</code> cutoff all <strong>16 &rarr; 0</strong> translation and OXPHOS GO:BP terms collapse (<code>FDR &gt; 0.13</code> genome-wide) while Fig. 4e stays completely intact.
        </p>
        <div class="spot-foot">
          <span class="spot-foot-note">Exact two-arm R + ORA check &middot; Fig. 4e intact</span>
          <div class="spot-links">
            <a class="case-link" href="{paper_html_href}#case-PMC12541897">Forensic Case Study &rarr;</a>
            <a class="inspect-link" href="{paper_base}PMC12541897.html">Interactive Dossier &rarr;</a>
          </div>
        </div>
      </article>

      <article class="spot-card sc-red">
        <div class="spot-meta">
          <span class="spot-pmcid">PMC10676314 <span class="spot-pmid">&middot; PMID 37861717</span></span>
          <span class="tag t-sev">Software Inflation &middot; 4.1&times;</span>
        </div>
        <div class="spot-venue"><em>Human Genetics</em> (2023) &middot; 16 citations</div>
        <h4>Sole Cook&rsquo;s-replaced DEG <code>PDGFB</code> inflated 4.1&times; by one control sample</h4>
        <div class="spot-delta">PDGFB: printed -5.5 (-5.51 orig) &rarr; -3.48 patched &middot; rank #5 &rarr; #12</div>
        <p>
          Exact lossless recovery of the authors&rsquo; 7 KAT6A vs. 8 Control fibroblast matrix (<code>GSE237022</code>) reproduces all <strong>60 / 60</strong> <code>padj &lt; 0.05</code> DEGs. <code>PDGFB</code> is the only Cook&rsquo;s-replaced gene among them (<code>CTRL_10: 428 &rarr; 8.0</code>), inflating its printed fold change from 11.1&times; to 45.5&times; linearly (<code>MLE -3.72</code>, <code>voom -4.08</code>), while core posterior <code>HOXC</code> genes stay untouched. <em>Dossier note:</em> the linked standardized census dossier archives the 12-sample NCBI raw-count subset (<code>PDGFB -5.19 &rarr; -3.12</code>), whereas lossless integer recovery of the full 15-sample <code>GSE237022</code> normalized table reproduces <code>60/60</code> DEGs identically (<code>-5.51 &rarr; -3.48</code>).
        </p>
        <div class="spot-foot">
          <span class="spot-foot-note">Exact 60/60 DEG replay &middot; HOXC untouched</span>
          <div class="spot-links">
            <a class="case-link" href="{paper_html_href}#case-PMC10676314">Forensic Case Study &rarr;</a>
            <a class="inspect-link" href="{paper_base}PMC10676314.html">Interactive Dossier &rarr;</a>
          </div>
        </div>
      </article>

      <article class="spot-card sc-red">
        <div class="spot-meta">
          <span class="spot-pmcid">PMC13678053 <span class="spot-pmid">&middot; PMID 42860124</span></span>
          <span class="tag t-sev">Cutoff Drift</span>
        </div>
        <div class="spot-venue"><em>Translational Oncology</em> (2026) &middot; TCGA-KIRC (533 vs. 72)</div>
        <h4>6 of 67 prognostic screen genes fall below |LFC| &gt; 2; core thesis intact</h4>
        <div class="spot-delta">67 &rarr; 61 eligible genes &middot; CACNA1B 3.14 &rarr; 1.10 &middot; NR0B1 3.13 &rarr; 1.99</div>
        <p>
          Candidate genes for the study&rsquo;s 67-gene RSF renal-carcinoma risk signature were screened at <code>|log2FC| &gt; 2.0</code> and <code>padj &lt; 0.05</code>. Under Patched <code>apeglm</code>, five model genes (<code>CACNA1B</code>, <code>ABCB11</code>, <code>GCKR</code>, <code>RBPJL</code>, <code>TRPM8</code>) plus borderline <code>NR0B1</code> (<code>3.13 &rarr; 1.99</code>) drop below the <code>|log2FC| &gt; 2.0</code> threshold, while the core <code>FOXM1</code>/<code>COL6A1</code> thesis stays completely intact.
        </p>
        <div class="spot-foot">
          <span class="spot-foot-note">Exact TCGA-KIRC 01 vs. 11 &middot; FOXM1 intact</span>
          <div class="spot-links">
            <a class="case-link" href="{paper_html_href}#case-PMC13678053">Forensic Case Study &rarr;</a>
            <a class="inspect-link" href="{paper_base}PMC13678053.html">Interactive Dossier &rarr;</a>
          </div>
        </div>
      </article>
    </div>

    <h3 class="claims-subhead">All 11 Confirmed Cases (Matches Paper 2 Table 5) <small>6 hidden supporting-biology recoveries (5.2.1&ndash;5.2.6) followed by 5 software-inflated printed values &amp; cutoffs (5.2.7&ndash;5.2.11)</small></h3>
    <div class="tbl-wrap">
      <table class="claims-tbl">
        <colgroup>
          <col style="width:152px">
          <col style="width:126px">
          <col style="width:158px">
          <col style="width:132px">
          <col style="width:auto">
          <col style="width:166px">
        </colgroup>
        <thead>
          <tr>
            <th>Study &amp; Venue</th>
            <th>Category</th>
            <th>Affected Gene(s) / Pathway</th>
            <th>Original &rarr; Patched LFC</th>
            <th>Recovered Biology or Table-Level Shift</th>
            <th>Forensic Links</th>
          </tr>
        </thead>
        <tbody>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC10721793.html">PMC10721793</a><div class="pct-sub">PMID 38097562 &middot; 5.2.1</div><div style="font-size:.75rem;color:var(--soft)"><em>Nature Communications</em> (2023)</div></td>
            <td><span class="tag t-tar">Hidden Biology</span></td>
            <td><code>IFNGR1</code> &amp; <code>GOBP_RESPONSE_TO_TYPE_II_INTERFERON</code></td>
            <td><code>-0.079 &rarr; -1.093</code><br><span class="pct-sub">padj 0.0534 &rarr; 4.56e-6</span></td>
            <td>Strengthens title mechanism (54 cites): rescues <code>IFNGR1</code> and, in the audit-defined <code>LFC &lt; -1</code> downregulated arm (19 vs. 12; published Fig. 8b UP arm invariant &amp; Fig. 8d TPM preserved), unmasks Type II IFN (<code>10 &rarr; 24/135</code> genes).</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC10721793">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC10721793.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC7650662.html">PMC7650662</a><div class="pct-sub">PMID 32992503 &middot; 5.2.2</div><div style="font-size:.75rem;color:var(--soft)"><em>Cancers</em> (2020)</div></td>
            <td><span class="tag t-tar">Hidden Biology</span></td>
            <td><code>SAGE1</code> (Table 1C)</td>
            <td><code>+0.12 &rarr; +2.51</code><br><span class="pct-sub">printed 0.11</span></td>
            <td>Rescues headline AML antigen from flat ~1.1&times; to ~5.7&times;, aligning adult TCGA-LAML with the authors&rsquo; paediatric TARGET cohort (<code>+4.80</code>); <code>rlog</code> survival stays intact.</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC7650662">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC7650662.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC11578155.html">PMC11578155</a><div class="pct-sub">PMID 39546296 &middot; 5.2.3</div><div style="font-size:.75rem;color:var(--soft)"><em>IOVS</em> (2024)</div></td>
            <td><span class="tag t-tar">Hidden Biology</span></td>
            <td><code>SIK1</code>, <code>NPIPB5</code> (Supp. S1/S2)</td>
            <td><code>+0.0007 &rarr; +1.97</code>;<br><code>-0.0011 &rarr; -2.58</code></td>
            <td>Rescues RT-qPCR-validated lead biomarker <code>SIK1</code> (2.6&times; up by qPCR) and <code>NPIPB5</code> in published <code>apeglm</code> Supp. Figs. S1/S2; sparse serum shrank 279/284 DEGs even after patching, and main Table 3 MLEs stay intact.</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC11578155">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC11578155.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC13801073.html">PMC13801073</a><div class="pct-sub">PMID 43082751 &middot; 5.2.4</div><div style="font-size:.75rem;color:var(--soft)"><em>Cells</em> (2026)</div></td>
            <td><span class="tag t-tar">Hidden Biology</span></td>
            <td><code>hsa-miR-144-3p</code> (Sec. 3.2)</td>
            <td><code>-0.33 &rarr; -2.60</code><br><span class="pct-sub">printed -0.32</span></td>
            <td>Strengthens shrunken downregulation from 1.25&times; (<code>-0.32</code> printed caveat) to 6&times; down (<code>-2.60</code>), reinforcing the authors&rsquo; unshrunk Table 1 signal (main 8-miRNA score untouched).</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC13801073">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC13801073.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC12407147.html">PMC12407147</a><div class="pct-sub">PMID 40909996 &middot; 5.2.5</div><div style="font-size:.75rem;color:var(--soft)"><em>Frontiers in Anesthesiology</em> (2024)</div></td>
            <td><span class="tag t-tar">Hidden Biology</span></td>
            <td><code>GRIN2A</code>, <code>CHRNA2</code> (Fig. 2D)</td>
            <td><code>-1.42 &rarr; -2.56</code>;<br><code>-0.63 &rarr; -1.48</code></td>
            <td>Recovers stronger downregulation for named TCGA-LUAD receptor targets, lifting <code>CHRNA2</code> past Fig. 2D&rsquo;s <code>&plusmn;1</code> visual guide; all named directional claims hold.</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC12407147">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC12407147.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC12541897.html">PMC12541897</a><div class="pct-sub">PMID 40814757 &middot; 5.2.6</div><div style="font-size:.75rem;color:var(--soft)"><em>Glia</em> (2025)</div></td>
            <td><span class="tag t-tar">Conditional Sens.</span></td>
            <td>78 <code>KO-LPS</code> ribosomal / OXPHOS genes</td>
            <td><code>neg &rarr; pos</code><br><span class="pct-sub">78/78 flips</span></td>
            <td>Two outlier mice (<code>S23</code>/<code>S27</code>) mask shared KO induction; pure <code>padj &lt; 0.05</code> Fig. 4d Venn is invariant (<code>0</code> diff), vs. 16 &rarr; 0 GO:BP collapse under any <code>|LFC| &ge; 0.5</code> cutoff; Fig. 4e stays intact.</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC12541897">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC12541897.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC13678053.html">PMC13678053</a><div class="pct-sub">PMID 42860124 &middot; 5.2.7</div><div style="font-size:.75rem;color:var(--soft)"><em>Translational Oncology</em> (2026)</div></td>
            <td><span class="tag t-sev">Cutoff Drift</span></td>
            <td><code>CACNA1B</code>, <code>ABCB11</code>, <code>GCKR</code>, <code>RBPJL</code>, <code>TRPM8</code>, <code>NR0B1</code></td>
            <td><code>2.16&ndash;3.33 &rarr; 1.10&ndash;1.99</code></td>
            <td>Five robust + one borderline gene in the 67-gene TCGA-KIRC RSF screen drop below <code>|LFC| &gt; 2.0</code> (67 &rarr; 61); core <code>FOXM1</code>/<code>COL6A1</code> thesis stays intact.</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC13678053">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC13678053.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC12403600.html">PMC12403600</a><div class="pct-sub">PMID 40898284 &middot; 5.2.8</div><div style="font-size:.75rem;color:var(--soft)"><em>Mobile DNA</em> (2025)</div></td>
            <td><span class="tag t-sev">Printed Inflation</span></td>
            <td><code>FN1</code> (Cluster 2 vs. 1)</td>
            <td><code>+5.53 &rarr; +2.73</code><br><span class="pct-sub">printed 5.52</span></td>
            <td>Single-sample outlier inflated printed <code>FN1</code> 7.0&times; linearly (46.2&times; vs. 6.6&times;); 7 other printed anchors and the overarching mesenchymal/EMT thesis hold.</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC12403600">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC12403600.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC13510167.html">PMC13510167</a><div class="pct-sub">PMID 42649743 &middot; 5.2.9</div><div style="font-size:.75rem;color:var(--soft)"><em>Bioengineering</em> (2026)</div></td>
            <td><span class="tag t-sev">Printed / Rank</span></td>
            <td><code>TYR</code>, <code>FCGR3A</code> (Tables 5 &amp; 6)</td>
            <td><code>-6.28 &rarr; -4.30</code>;<br><code>-5.60 &rarr; -3.74</code></td>
            <td>Exact 1,677-DEG discovery replay; 3.6&times;&ndash;3.9&times; linear inflation shifts recomputed CPS below Table 6&rsquo;s rank-20 cutoff while unreplaced anchors hold.</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC13510167">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC13510167.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC8202013.html">PMC8202013</a><div class="pct-sub">PMID 34135895 &middot; 5.2.10</div><div style="font-size:.75rem;color:var(--soft)"><em>Frontiers in Immunology</em> (2021)</div></td>
            <td><span class="tag t-sev">Printed Inflation</span></td>
            <td><code>IGLV3-10</code> (Table 1)</td>
            <td><code>+4.50 &rarr; +2.43</code><br><span class="pct-sub">printed 4.50</span></td>
            <td>4.2&times; linear inflation in Table 1 (52 cites); top-10 rank (<code>padj</code>-product order) and broader immune thesis hold.</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC8202013">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC8202013.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
          <tr>
            <td><a class="claims-pm-link" href="{paper_base}PMC10676314.html">PMC10676314</a><div class="pct-sub">PMID 37861717 &middot; 5.2.11</div><div style="font-size:.75rem;color:var(--soft)"><em>Human Genetics</em> (2023)</div></td>
            <td><span class="tag t-sev">Printed Inflation</span></td>
            <td><code>PDGFB</code> (sole replaced DEG)</td>
            <td><code>-5.51 &rarr; -3.48</code><br><span class="pct-sub">printed -5.5</span></td>
            <td>Exact 60/60 DEG replay on 15-sample 7v8 <code>GSE237022</code> table (linked census dossier holds the 12-sample NCBI subset, <code>-5.19 &rarr; -3.12</code>); 4.1&times; inflation via <code>CTRL_10: 428 &rarr; 8.0</code> (rank #5 &rarr; #12); posterior <code>HOXC</code> cluster untouched.</td>
            <td><div class="claims-actions"><a class="case-link" href="{paper_html_href}#case-PMC10676314">Forensic Case Study &rarr;</a><a class="inspect-link" href="{paper_base}PMC10676314.html">Interactive Dossier &rarr;</a></div></td>
          </tr>
        </tbody>
      </table>
    </div>
  </section>

  <section class="sec" id="wild">
    <h2>Signs in the Wild <small>Published methods notes, diagnostic tools, and safe-export controls across 2,248 screened papers</small></h2>
    <p class="sec-lead">
      Reading author scripts, Methods sections, and published R packages across the 2,248 screened papers turned up three telling real-world traces:
    </p>
    <div class="grid-3">
      <div class="card c-blue">
        <h3>Local Author Patch</h3>
        <p class="card-sub"><a href="{paper_base}PMC10560290.html" style="color:var(--accent);font-weight:600"><code>PMC10560290</code></a> &middot; <em>Nature Communications</em> (2023) &middot; Immune</p>
        <p style="font-size:.84rem;color:var(--soft);margin:0">
          In their Methods section, the authors explicitly note modifying <code>lfcShrink(type = "apeglm")</code> <em>&ldquo;to use replaced counts when there were outliers (so that the results of lfcShrink and the results function become consistent)&rdquo;</em>. That local fix kept their published cohort immune (not flagged in their Discussion).
        </p>
      </div>
      <div class="card c-amber">
        <h3>Diagnostic Package for Clinical <code>lfcShrink()</code> Instability</h3>
        <p class="card-sub"><a href="{paper_base}PMC12089695.html" style="color:var(--accent);font-weight:600"><code>PMC12089695</code></a> (<code>mirrorCheck</code>) &middot; <em>Bioinformatics Advances</em> (2025)</p>
        <p style="font-size:.84rem;color:var(--soft);margin:0">
          Built an R diagnostic package after spotting reciprocal-ranking instability in <code>apeglm</code> and demonstrating <code>GSEAPreranked</code> shifts on a severe-versus-control COVID-19 contrast. Replaying our <strong>4 filtered COVID plus 5 filtered TCGA-BRCA contrasts</strong> yields <strong>843</strong> significant flips and <strong>2,433</strong> &ge;2-fold shifts (reciprocal asymmetry itself persisted after patching in paired checks). Excluded from all biological incidence rates.
        </p>
      </div>
      <div class="card c-green">
        <h3>Saved-by-Unshrunk Workflow Controls</h3>
        <p class="card-sub"><a href="{paper_base}PMC9305039.html" style="color:var(--accent);font-weight:600"><code>PMC9305039</code></a> &middot; <em>Nature Communications</em> (2022) &middot; Published Safe</p>
        <p style="font-size:.84rem;color:var(--soft);margin:0">
          Across 190 live-replayed cohorts, <strong>14</strong> cited <code>lfcShrink()</code> in Methods or code yet exported unshrunk <code>results()</code> tables (plus 1 control with an <code>ashr</code>-compatible table). In <code>PMC9305039</code> (34 vs. 83 thymoma replay), the author script ran <code>res1 &lt;- lfcShrink(...)</code> but exported unshrunk <code>res</code>: <strong>published output safe</strong>. Using the shrunken estimates in the reported table would have caused 162 large significant shifts, 42 flips, and 163 gained vs. 78 lost DEGs under our standard test (23 large shifts and 2 flips under the authors&rsquo; <code>lfcThreshold = 1</code>).
        </p>
      </div>
    </div>
  </section>

  <section class="sec" id="provenance">
    <h2>Reanalysis Protocol &amp; Open Archive <small>One continuous screening and re-execution pipeline from raw counts to SHA-256 checksums</small></h2>
    <p class="sec-lead" style="margin-bottom:10px">
      Every paper in the master ledger (<strong>2,248</strong> screened PubMed Central records from 2017 to 2026) ran through one standardized screening and raw-count re-execution pipeline with a verified disposition: <strong>1,474</strong> unaffected or immune by design (<code>1,055</code> small-<code>n</code> designs with <code>n &lt; 7</code>, <code>135</code> <code>ashr</code> workflows, <code>53</code> continuous-covariate, <code>37</code> paired, <code>193</code> other non-exposed workflows, and <code>1</code> author-patched cohort <code>PMC10560290</code>), <strong>321</strong> lacking open raw count matrices (<code>246</code>) or comprising <code>75</code> publisher-restricted articles outside the PMC Open Access full-text XML subset, <strong>263</strong> excluded (reviews, diagnostic benchmarks such as <code>PMC12089695</code>, duplicates, and non-DE screening records), and <strong>190</strong> live-replayed open-data biological studies.
    </p>
    <p class="sec-lead" style="margin-bottom:10px">
      Those 190 live replays comprise <strong>175 exposed active cohorts</strong> (2020 to 2026 across <strong>94 publication venues</strong> including <em>bioRxiv</em>: <code>158</code> gene-level RNA-seq studies and <code>17</code> non-gene DESeq2 count matrices) plus <strong>15 unaffected workflow controls</strong> kept strictly separate from all active incidence rates. Portable R replay scripts ship for <code>176</code> cohorts (<code>130</code> flagged for auto-download support, <code>86</code> with direct file URLs) in the public GitHub replay repository with locked <code>SHA256SUMS.txt</code> checksums. We do not claim every shifted paper&rsquo;s headline conclusion reverses: every dossier publishes exact gene, pathway, comparator, and OpenAlex citation provenance so authors and reviewers can inspect their own contrasts directly.
    </p>
    <p class="sec-lead">
      <strong>Human-AI Research Team &amp; Authorship Transparency:</strong> Human-directed, agent-executed science: Ben Kamholtz conceived the investigation, steered every question, pressed on hypotheses and edge cases, and made every editorial call; the large-scale R/Python re-execution across 190 studies and blind multi-model cross-checks were run by an AI agent team under his direct oversight, with every result locked to reproducible code and SHA-256 checksums. Logbook telemetry for the human-AI division of labour (2 to 8 December 2026): squeezed into evenings and late nights between full-time secondary teaching and end-of-year student reports (81.7% of human input after 5 pm), Ben Kamholtz contributed 321 steering turns (~13,400 words of hypothesis prodding, scepticism, and editorial red ink) and audited ~150,000 words of agent reports and manuscript drafts across ~20 to 29 hours of hands-on oversight, while the agent fleet logged ~190 parallel compute-hours (~46 wall-clock hours, including ~21 unattended overnight hours) spanning &gt;12,600 model turns, ~3.0 billion tokens, 48 blind multi-model QA and claim-audit passes, and 61 compiled manuscript builds before SHA-256 locking.
    </p>
    <div class="code-card">
      <button type="button" class="btn-copy" id="copy-repro-btn" data-copy-target="repro-code-block">Copy commands</button>
      <pre id="repro-code-block"># Step 1: Clone the open replay repository (locked SHA-256 checksums)
git clone https://github.com/bennybuoy/deseq2-alltime-meta-analysis.git
cd deseq2-alltime-meta-analysis

# Step 2: Verify SHA-256 integrity of all archived tables and scripts
sha256sum -c SHA256SUMS.txt

# Step 3: Re-execute any paper from live public raw counts (example: PMC10676314)
python3 reviewer_replays/fetch_and_run.py --pmcid PMC10676314 --run --standardized</pre>
    </div>
    <div style="display:flex;gap:10px;flex-wrap:wrap;margin-top:12px">
      <a class="btn-primary" href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub (Replays) &nearr;</a>
      <a class="btn-ghost" href="{paper_html_href}">Read Full Article (HTML)</a>
      <a class="btn-ghost" href="{pdf_href}">Download Paper 2 PDF</a>
      <a class="btn-ghost" href="https://doi.org/10.5281/zenodo.24976063" target="_blank" rel="noopener">Paper 2 Archive (Zenodo) &nearr;</a>
      <a class="btn-ghost" href="{part1_href}"{part1_attrs}>Part 1 Interactive Report</a>
      <a class="btn-ghost" href="https://doi.org/10.5281/zenodo.24589134" target="_blank" rel="noopener">Part 1 Archive (Zenodo) &nearr;</a>
      <a class="btn-ghost" href="https://github.com/thelovelab/DESeq2/issues/136" target="_blank" rel="noopener">Upstream Issue DESeq2#136 &nearr;</a>
    </div>
  </section>

  <footer>
    <span>Ben Kamholtz &middot; Independent researcher &amp; chief AI wrangler (Whetstone, Newcastle, NSW, Australia) &middot; B Biomedical Science (Advanced Medical Research); Master of Teaching (Secondary)</span>
    <span><a href="https://github.com/bennybuoy/deseq2-alltime-meta-analysis" target="_blank" rel="noopener">GitHub (Replays) &nearr;</a> &middot; OpenAlex citation snapshot: 6 December 2026 &middot; All 190 replay bundles SHA-256 verified</span>
  </footer>
</div>

<script type="application/json" id="audit-data">{safe_json}</script>
<script>{js}</script>
</body>
</html>
"""


def main() -> int:
    ap = argparse.ArgumentParser(description="Build clean-slate Whetstone Compendium & offline Paper Checker")
    ap.add_argument(
        "--whetstone-out",
        type=Path,
        default=None,
        help="Output path for Whetstone /deseq2/compendium.html (defaults to OUT_SITE when its parent dir exists)",
    )
    args = ap.parse_args()

    replayed, screened, summary, mosaic = load_all_data()
    mosaic_kb = len(json.dumps(mosaic, separators=(",", ":")).encode("utf-8")) / 1024.0
    OUT_PORTABLE.write_text(build_html(replayed, screened, summary, mosaic, is_whetstone=False), encoding="utf-8")
    print(f"Built {OUT_PORTABLE} ({OUT_PORTABLE.stat().st_size / 1024:.1f} KB, mosaic={mosaic_kb:.1f} KB, {len(screened)} screened, {len(replayed)} replayed)")
    whetstone_out = args.whetstone_out if args.whetstone_out is not None else (OUT_SITE if OUT_SITE.parent.exists() else None)
    if whetstone_out:
        whetstone_out.parent.mkdir(parents=True, exist_ok=True)
        whetstone_out.write_text(build_html(replayed, screened, summary, mosaic, is_whetstone=True), encoding="utf-8")
        print(f"Built Whetstone Compendium {whetstone_out} ({whetstone_out.stat().st_size / 1024:.1f} KB)")
    print(f"Summary counts: active={summary['n_active']}, d1={summary['n_d1']}, sev={summary['n_sev']}, hidden_deg={summary['n_hd']}, fgsea={summary['n_fg']}, ora={summary['n_ora']}, zflip_d1={summary['n_zflip_act']}, nonsig_only={summary['n_nonsig_only']}, cites_d1={summary['cites_d1']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
