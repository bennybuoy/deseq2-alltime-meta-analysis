#!/usr/bin/env python3
"""
build_case_study_figures.py
===========================
Generate 11 dedicated, publication-grade 300-DPI forensic figures (one per
confirmed Section 5.2 case study) from primary release data:
  - data/published_claim_audit_175.json
  - data/paper_details/<PMCID>.json
  - corrected_tables/<PMCID>_deseq2_corrected.tsv.gz
  - exact audited primary constants (exact_recheck_2papers.md,
    verbatim_pathway_audit.md, opus_per_paper/<PMCID>.md)

Outputs are saved to:
  1. <release>/figures/cases/fig_case_01_PMC13678053.png ... fig_case_11_PMC11578155.png
  2. /home/ben/Projects/whetstone-site/public/deseq2/figures/cases/ (byte-identical mirror)

Zero em-dashes anywhere in figure text (verified programmatically on every figure).
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch
import numpy as np

REL = Path(__file__).resolve().parent.parent
DATA = REL / "data"
CORR = REL / "corrected_tables"
OUT_DIR = REL / "figures" / "cases"
MIRROR_DIR = Path("/home/ben/Projects/whetstone-site/public/deseq2/figures/cases")

OUT_DIR.mkdir(parents=True, exist_ok=True)
MIRROR_DIR.mkdir(parents=True, exist_ok=True)

# Consistent Nature Methods / Whetstone palette
C_TITLE = "#0f172a"
C_INK = "#1e293b"
C_SLATE = "#475569"
C_MUTED = "#64748b"
C_BORDER = "#cbd5e1"
C_GRID = "#e2e8f0"
C_BG_SOFT = "#f8fafc"

C_ORIG = "#dc2626"       # Original DESeq2 (coral-red)
C_ORIG_LT = "#fee2e2"
C_AMBER = "#d97706"      # Warning / printed / borderline accent
C_AMBER_LT = "#fef3c7"
C_PATCH = "#0d9488"      # Patched DESeq2 (deep teal)
C_PATCH_LT = "#ccfbf1"
C_VOOM = "#3b82f6"       # limma-voom (slate-blue diamond)
C_MLE = "#475569"        # Unshrunk MLE (charcoal hollow square)
C_UNCH = "#94a3b8"       # Unchanged / anchor genes
C_GOLD = "#b45309"       # qPCR / external validation star

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.6,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.titlecolor": C_TITLE,
    "axes.labelsize": 8.5,
    "axes.labelcolor": C_INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": C_BORDER,
    "axes.linewidth": 0.85,
    "xtick.color": "#334155",
    "ytick.color": C_INK,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.2,
    "text.color": C_INK,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


# ---------------------------------------------------------------------------
# Data loading & verification helpers
# ---------------------------------------------------------------------------
def load_audit() -> tuple[dict, dict]:
    raw = json.loads((DATA / "published_claim_audit_175.json").read_text())
    by_id = {s["pmcid"]: s for s in raw["studies"]}
    return raw, by_id


def load_paper_details(pmcid: str) -> tuple[dict, dict]:
    pd = json.loads((DATA / "paper_details" / f"{pmcid}.json").read_text())
    by_sym = {}
    for g in pd["gene_data"]["genes"]:
        sym = g[10] if len(g) > 10 and g[10] else g[0]
        rec = {
            "feature_id": g[0],
            "baseMean": g[1],
            "padj": g[2],
            "orig": g[3],
            "patch": g[4],
            "delta": g[5],
            "mle": g[6],
            "voom": g[7],
            "auc": g[8],
            "flags": g[9],
            "symbol": sym,
        }
        by_sym[sym] = rec
        by_sym[g[0]] = rec
    return pd, by_sym


def load_tsv(pmcid: str, strip_version: bool = False) -> dict[str, dict]:
    tsv = CORR / f"{pmcid}_deseq2_corrected.tsv.gz"
    out = {}
    with gzip.open(tsv, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = r["gene"].split(".")[0] if strip_version else r["gene"]
            out[key] = {
                "gene": r["gene"],
                "baseMean": float(r["baseMean"]) if r["baseMean"] not in ("NA", "") else np.nan,
                "padj": float(r["padj"]) if r["padj"] not in ("NA", "") else np.nan,
                "replaced": r["replaced"] == "TRUE",
                "orig": float(r["buggy_lfc"]) if r["buggy_lfc"] not in ("NA", "") else np.nan,
                "patch": float(r["fixed_lfc"]) if r["fixed_lfc"] not in ("NA", "") else np.nan,
                "mle": float(r["mle_lfc"]) if r["mle_lfc"] not in ("NA", "") else np.nan,
                "voom": float(r["voom_lfc"]) if r["voom_lfc"] not in ("NA", "") else np.nan,
                "auc": float(r["auc"]) if r["auc"] not in ("NA", "") else np.nan,
            }
    return out


# ---------------------------------------------------------------------------
# Shared visual primitives
# ---------------------------------------------------------------------------
def style_ax(ax, grid_axis: str = "x"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(C_BORDER)
    ax.spines["bottom"].set_color(C_BORDER)
    ax.tick_params(length=3.0, width=0.8, color=C_BORDER)
    if grid_axis in ("x", "y", "both"):
        ax.grid(axis=grid_axis, color=C_GRID, linestyle="-", linewidth=0.6, alpha=0.85)
        ax.set_axisbelow(True)


def set_suptitle(fig, case_num: int, pmcid: str, journal_year_pmid: str, headline: str, tier_badge: str, tier_color: str, tier_bg: str):
    fig.text(
        0.025, 0.955,
        f"Case {case_num:02d}  |  {pmcid}  |  {journal_year_pmid}",
        fontsize=8.3, fontweight="bold", color=C_MUTED, ha="left", va="top",
    )
    fig.text(
        0.025, 0.912,
        headline,
        fontsize=11.0, fontweight="bold", color=C_TITLE, ha="left", va="top",
    )
    fig.text(
        0.975, 0.945,
        tier_badge,
        fontsize=7.6, fontweight="bold", color=tier_color, ha="right", va="top",
        bbox=dict(boxstyle="round,pad=0.32", facecolor=tier_bg, edgecolor=tier_color, lw=0.9),
    )


def panel_header(ax, letter: str, title: str, subtitle: str | None = None):
    ax.set_title(
        f"{letter}.  {title}",
        loc="left",
        pad=17 if subtitle else 8,
        fontsize=9.5,
        fontweight="bold",
        color=C_TITLE,
    )
    if subtitle:
        ax.text(
            0.0, 1.015, subtitle,
            transform=ax.transAxes, ha="left", va="bottom",
            fontsize=7.7, color=C_MUTED,
        )


def draw_dumbbell_row(
    ax, y: float, orig: float, patch: float,
    voom: float | None = None, mle: float | None = None,
    unchanged: bool = False, printed: float | None = None,
    arrow_lw: float = 1.6, ms: float = 6.2,
):
    if unchanged:
        ax.scatter([orig], [y], s=ms**2 * 0.95, color=C_UNCH, edgecolor="#475569", lw=0.7, zorder=4)
        if voom is not None and not np.isnan(voom):
            ax.scatter([voom], [y], s=ms**2 * 0.65, marker="D", color=C_VOOM, alpha=0.65, edgecolor="white", lw=0.5, zorder=3)
        if printed is not None:
            ax.scatter([printed], [y], s=ms**2 * 1.15, marker="|", color=C_AMBER, lw=1.6, zorder=5)
        return

    # Connecting arrow from Original -> Patched
    dx = patch - orig
    if abs(dx) > 0.08:
        ax.annotate(
            "", xy=(patch, y), xytext=(orig, y),
            arrowprops=dict(
                arrowstyle="-|>",
                color="#64748b",
                lw=arrow_lw,
                shrinkA=4.2,
                shrinkB=4.5,
                mutation_scale=9.5,
            ),
            zorder=3,
        )
    else:
        ax.plot([orig, patch], [y, y], color="#94a3b8", lw=1.2, zorder=3)

    if mle is not None and not np.isnan(mle):
        ax.scatter([mle], [y], s=ms**2 * 0.72, marker="s", facecolors="white", edgecolors=C_MLE, lw=1.1, zorder=4)
    if voom is not None and not np.isnan(voom):
        ax.scatter([voom], [y], s=ms**2 * 0.78, marker="D", color=C_VOOM, edgecolor="white", lw=0.6, zorder=5)
    ax.scatter([orig], [y], s=ms**2 * 1.1, color=C_ORIG, edgecolor="white", lw=0.7, zorder=6)
    ax.scatter([patch], [y], s=ms**2 * 1.1, color=C_PATCH, edgecolor="white", lw=0.7, zorder=6)
    if printed is not None:
        ax.scatter([printed], [y], s=ms**2 * 1.35, marker="|", color=C_AMBER, lw=1.8, zorder=7)


def legend_handles(include_mle=True, include_voom=True, include_unch=False, include_printed=False, include_qpcr=False):
    h = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=C_ORIG, markeredgecolor="white", markersize=6.8, label="Original DESeq2"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=C_PATCH, markeredgecolor="white", markersize=6.8, label="Patched DESeq2"),
    ]
    if include_voom:
        h.append(Line2D([0], [0], marker="D", color="none", markerfacecolor=C_VOOM, markeredgecolor="white", markersize=5.8, label="limma-voom"))
    if include_mle:
        h.append(Line2D([0], [0], marker="s", color="none", markerfacecolor="white", markeredgecolor=C_MLE, markeredgewidth=1.1, markersize=5.6, label="Unshrunk MLE"))
    if include_printed:
        h.append(Line2D([0], [0], marker="|", color="none", markeredgecolor=C_AMBER, markeredgewidth=1.8, markersize=8.0, label="Printed in paper"))
    if include_unch:
        h.append(Line2D([0], [0], marker="o", color="none", markerfacecolor=C_UNCH, markeredgecolor="#475569", markersize=6.0, label="Unreplaced (unchanged)"))
    if include_qpcr:
        h.append(Line2D([0], [0], marker="*", color="none", markerfacecolor=C_GOLD, markeredgecolor="white", markersize=9.5, label="RT-qPCR (2.6x = +1.38)"))
    return h


def assert_no_emdash(fig, filename: str):
    for t in fig.findobj(match=matplotlib.text.Text):
        s = t.get_text()
        if "\u2014" in s:
            raise AssertionError(f"Em-dash found in {filename}: {s!r}")


def save_and_mirror(fig, filename: str):
    assert_no_emdash(fig, filename)
    out = OUT_DIR / filename
    fig.savefig(out, dpi=300)
    plt.close(fig)
    dst = MIRROR_DIR / filename
    shutil.copy2(out, dst)
    h1 = hashlib.sha256(out.read_bytes()).hexdigest()
    h2 = hashlib.sha256(dst.read_bytes()).hexdigest()
    assert h1 == h2, f"Mirror checksum mismatch for {filename}"
    print(f"Wrote & mirrored {filename} ({h1[:12]})")


# ---------------------------------------------------------------------------
# CASE 01: PMC13678053 (Translational Oncology, 2026, PMID: 42860124)
# ---------------------------------------------------------------------------
def build_case_01(by_id):
    hits = by_id["PMC13678053"]["named_gene_hits"]
    # 6 genes dropping below |LFC| > 2.0 (5 robust + 1 borderline NR0B1)
    fail_order = ["CACNA1B", "ABCB11", "GCKR", "RBPJL", "TRPM8", "NR0B1"]
    hit_map = {h["gene"]: h for h in hits}
    fail_rows = [hit_map[g] for g in fail_order]
    stay_rows = [h for h in hits if h["gene"] not in fail_order]
    stay_rows.sort(key=lambda h: -abs(h["delta_lfc"]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.45), dpi=300,
                                   gridspec_kw={"width_ratios": [1.22, 1.0], "wspace": 0.30})
    set_suptitle(
        fig, 1, "PMC13678053", "Translational Oncology (2026, PMID: 42860124)",
        "Published 67-Gene RSF Panel: 5 Genes Drop Below |log2FC| > 2.0 Cutoff (+1 Borderline)",
        "Printed / Cutoff Distortion", C_ORIG, C_ORIG_LT,
    )

    # Panel A: 6 genes dropping below 2.0
    style_ax(ax1, "x")
    panel_header(
        ax1, "A", "Panel Genes Failing Authors' |log2FC| > 2.0 Gate",
        "TCGA-KIRC Tumor (n = 533) vs. Normal (n = 72); DESeq2 + apeglm",
    )
    ax1.axvspan(-0.7, 2.0, color=C_ORIG_LT, alpha=0.32, zorder=0)
    ax1.axvline(2.0, color=C_ORIG, ls="--", lw=1.15, zorder=2)
    ax1.axvline(0.0, color=C_SLATE, ls=":", lw=0.8, zorder=1)
    ax1.text(1.94, 5.56, "|LFC| > 2.0\ncutoff", ha="right", va="top",
             fontsize=7.3, fontweight="bold", color=C_ORIG)

    ys = np.arange(len(fail_rows))[::-1]
    for y, h in zip(ys, fail_rows):
        draw_dumbbell_row(ax1, y, h["lfc_original"], h["lfc_patched"],
                          voom=h["lfc_voom"], mle=h["lfc_mle"])
        tag = "borderline" if h["gene"] == "NR0B1" else f"{h['lfc_original']:.2f} -> {h['lfc_patched']:.2f}"
        if h["gene"] == "NR0B1":
            tag = f"{h['lfc_original']:.2f} -> {h['lfc_patched']:.2f} (borderline)"
        x_txt = max(h["lfc_original"], h["lfc_patched"]) + 0.13
        ax1.text(x_txt, y, tag, va="center", ha="left", fontsize=7.4,
                 color=C_AMBER if h["gene"] == "NR0B1" else C_INK,
                 fontweight="bold" if h["gene"] in ("CACNA1B", "ABCB11") else "normal")
        if h["auc"] < 0.50:
            ax1.text(h["lfc_voom"] - 0.02, y - 0.24, f"AUC={h['auc']:.2f}",
                     va="top", ha="center", fontsize=6.6, color=C_VOOM)

    ax1.set_yticks(ys)
    ax1.set_yticklabels([f"{h['gene']}" for h in fail_rows], fontweight="bold")
    ax1.set_xlim(-0.7, 5.15)
    ax1.set_ylim(-0.75, 5.75)
    ax1.set_xlabel("log2 Fold Change (Tumor vs. Normal)")

    # Panel B: Eligibility bar + |dLFC| across all 13 shifted panel genes
    style_ax(ax2, "x")
    panel_header(
        ax2, "B", "All 13 Shifted Panel Genes",
        "67/67 pass -> 61/67 after patch (5 robust + 1 borderline)",
    )
    all13 = sorted(hits, key=lambda h: abs(h["delta_lfc"]))
    y2 = np.arange(len(all13))
    deltas = [abs(h["delta_lfc"]) for h in all13]
    cols = [
        C_AMBER if h["gene"] == "NR0B1"
        else (C_ORIG if h["gene"] in fail_order else C_PATCH)
        for h in all13
    ]
    ax2.barh(y2, deltas, height=0.68, color=cols, alpha=0.88, zorder=3)
    ax2.axvline(1.0, color=C_MUTED, ls="--", lw=0.9, zorder=2)
    for yi, h, d in zip(y2, all13, deltas):
        status = "drops out" if h["gene"] in fail_order and h["gene"] != "NR0B1" else ("borderline" if h["gene"] == "NR0B1" else "stays > 2")
        ax2.text(d + 0.06, yi, f"{d:.2f} ({status})", va="center", ha="left",
                 fontsize=7.0, color=C_INK)

    ax2.set_yticks(y2)
    ax2.set_yticklabels([h["gene"] for h in all13], fontsize=7.5)
    ax2.set_xlim(0, 3.35)
    ax2.set_ylim(-0.7, len(all13) - 0.1)
    ax2.set_xlabel("|Delta log2FC| (|Patched - Original|)")

    # Panel eligibility summary pill inside top-right of Panel B
    ax2.text(
        0.98, 0.06,
        "Panel gate: 67/67 -> 61/67\nFOXM1/COL6A1 thesis intact",
        transform=ax2.transAxes, ha="right", va="bottom",
        fontsize=7.1, color=C_INK,
        bbox=dict(boxstyle="round,pad=0.3", fc=C_BG_SOFT, ec=C_BORDER, lw=0.85),
    )

    fig.legend(handles=legend_handles(include_mle=True, include_voom=True),
               loc="lower center", bbox_to_anchor=(0.30, 0.015), ncol=4,
               frameon=False, fontsize=7.6, handletextpad=0.35, columnspacing=0.9)
    fig.subplots_adjust(left=0.09, right=0.975, top=0.77, bottom=0.17)
    save_and_mirror(fig, "fig_case_01_PMC13678053.png")


# ---------------------------------------------------------------------------
# CASE 02: PMC12403600 (Mobile DNA, 2025, PMID: 40898284)
# ---------------------------------------------------------------------------
def build_case_02(by_id):
    tsv = load_tsv("PMC12403600", strip_version=True)
    # Exact printed genes reproduced in opus_per_paper/PMC12403600.md
    genes = [
        ("FN1", "ENSG00000115414", 5.52, True),
        ("COL6A1", "ENSG00000142156", 2.71, False),
        ("SERPINE1", "ENSG00000106366", 2.53, False),
        ("GFPT2", "ENSG00000131459", 1.93, False),
        ("P4HA2", "ENSG00000072682", 1.86, False),
        ("NCEH1", "ENSG00000144959", 1.49, False),
        ("PYGB", "ENSG00000100994", 1.20, False),
        ("PTN", "ENSG00000105894", -1.61, False),
    ]
    rows = []
    for sym, ens, printed, is_hit in genes:
        r = tsv[ens]
        rows.append((sym, printed, r["orig"], r["patch"], r["mle"], r["voom"], is_hit))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=300,
                                   gridspec_kw={"width_ratios": [1.32, 0.92], "wspace": 0.28})
    set_suptitle(
        fig, 2, "PMC12403600", "Mobile DNA (2025, PMID: 40898284)",
        "Glioblastoma Stem Cells: Verbatim-Printed Mesenchymal Marker FN1 Inflated 6.97x",
        "Printed / Cutoff Distortion", C_ORIG, C_ORIG_LT,
    )

    # Panel A: FN1 vs 7 unreplaced printed genes
    style_ax(ax1, "x")
    panel_header(
        ax1, "A", "Reproduced Printed Genes (Cluster 2 vs. Cluster 1)",
        "Only Cook-replaced FN1 shifts; 7 unreplaced printed anchors stay exact",
    )
    ax1.axvline(-1.0, color=C_MUTED, ls="--", lw=0.9, zorder=1)
    ax1.axvline(1.0, color=C_MUTED, ls="--", lw=0.9, zorder=1)
    ax1.axvline(0.0, color=C_SLATE, ls=":", lw=0.75, zorder=1)
    ax1.axhspan(6.55, 7.45, color=C_ORIG_LT, alpha=0.35, zorder=0)

    ys = np.arange(len(rows))[::-1]
    for y, (sym, pr, orig, patch, mle, voom, is_hit) in zip(ys, rows):
        draw_dumbbell_row(ax1, y, orig, patch, voom=voom, mle=mle,
                          unchanged=(not is_hit), printed=pr)
        if is_hit:
            ax1.text(5.72, y, "5.53 -> 2.73\n(6.97x linear)", va="center", ha="left",
                     fontsize=7.3, fontweight="bold", color=C_ORIG)
        else:
            x_end = max(orig, voom, pr) + 0.18
            ax1.text(x_end, y, f"paper {pr:+.2f}", va="center", ha="left",
                     fontsize=7.0, color=C_SLATE)

    ax1.set_yticks(ys)
    ax1.set_yticklabels([f"{r[0]} *" if r[6] else r[0] for r in rows])
    ax1.get_yticklabels()[0].set_fontweight("bold")
    ax1.get_yticklabels()[0].set_color(C_ORIG)
    ax1.set_xlim(-3.2, 7.65)
    ax1.set_ylim(-0.65, 7.65)
    ax1.set_xlabel("log2 Fold Change (Cluster 2 [n = 16] vs. Cluster 1 [n = 26])")

    # Panel B: Linear fold-change bar comparison for FN1
    style_ax(ax2, "y")
    panel_header(
        ax2, "B", "FN1 Linear Fold-Change Anatomy",
        "Unpatched apeglm (5.53) exceeds unshrunk MLE (2.93)",
    )
    fn1 = rows[0]
    cats = ["Printed\n(5.52)", "Original\napeglm\n(5.53)", "Patched\napeglm\n(2.73)", "Unshrunk\nMLE\n(2.93)", "limma-\nvoom\n(3.30)"]
    lfc_vals = [fn1[1], fn1[2], fn1[3], fn1[4], fn1[5]]
    lin_vals = [2**v for v in lfc_vals]
    bcols = [C_AMBER, C_ORIG, C_PATCH, C_MLE, C_VOOM]
    x2 = np.arange(len(cats))
    ax2.bar(x2, lin_vals, width=0.58, color=bcols, alpha=0.90, zorder=3)
    for xi, lv in zip(x2, lin_vals):
        ax2.text(xi, lv + 1.4, f"{lv:.1f}x", ha="center", va="bottom",
                 fontsize=7.8, fontweight="bold", color=C_INK)
    ax2.annotate(
        "6.97x inflation\n(46.2x vs. 6.6x)",
        xy=(2.0, lin_vals[2] + 6.5), xytext=(2.85, 34.0),
        ha="center", va="center", fontsize=7.4, fontweight="bold", color=C_ORIG,
        bbox=dict(boxstyle="round,pad=0.28", fc=C_ORIG_LT, ec=C_ORIG, lw=0.85),
        arrowprops=dict(arrowstyle="-|>", color=C_ORIG, lw=1.1, connectionstyle="arc3,rad=0.18"),
    )
    ax2.set_xticks(x2)
    ax2.set_xticklabels(cats, fontsize=7.4)
    ax2.set_ylim(0, 56)
    ax2.set_ylabel("Linear Fold Change (2^log2FC)")
    ax2.text(
        0.5, 0.96, "padj = 2.07e-6 (unchanged); rlog GSEA unaffected",
        transform=ax2.transAxes, ha="center", va="top", fontsize=7.0,
        style="italic", color=C_SLATE,
    )

    fig.legend(handles=legend_handles(include_mle=True, include_voom=True, include_unch=True, include_printed=True),
               loc="lower center", bbox_to_anchor=(0.50, 0.014), ncol=6,
               frameon=False, fontsize=7.1, handletextpad=0.25, columnspacing=0.75)
    fig.subplots_adjust(left=0.10, right=0.975, top=0.77, bottom=0.215)
    save_and_mirror(fig, "fig_case_02_PMC12403600.png")


# ---------------------------------------------------------------------------
# CASE 03: PMC13510167 (Bioengineering, 2026, PMID: 42649743)
# ---------------------------------------------------------------------------
def build_case_03(by_id):
    tsv = load_tsv("PMC13510167", strip_version=True)
    # 2 distorted Table 5/6 genes + 6 unreplaced Table 6 anchors
    genes = [
        ("TYR", "ENSG00000077498", -6.28, True, "Table 6 (#12)"),
        ("FCGR3A", "ENSG00000203747", -5.60, True, "Table 5/6 (#18)"),
        ("INHBA", "ENSG00000122641", -6.63, False, "Table 6 anchor"),
        ("MMP1", "ENSG00000196611", -6.56, False, "Table 6 anchor"),
        ("COL1A1", "ENSG00000108821", -6.39, False, "Table 6 anchor"),
        ("LRRC32", "ENSG00000137507", -6.28, False, "Table 6 anchor"),
        ("TMEM119", "ENSG00000183160", -5.76, False, "Table 6 anchor"),
        ("FN1", "ENSG00000115414", -4.43, False, "Table 6 anchor"),
    ]
    rows = []
    for sym, ens, pr, is_hit, note in genes:
        r = tsv[ens]
        rows.append((sym, pr, r["orig"], r["patch"], r["mle"], r["voom"], is_hit, note))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=300,
                                   gridspec_kw={"width_ratios": [1.30, 0.94], "wspace": 0.28})
    set_suptitle(
        fig, 3, "PMC13510167", "Bioengineering (2026, PMID: 42649743)",
        "Keratoconus Exosome Cargo Screen: TYR & FCGR3A Inflated 3.6x-3.9x, Dropping Out of Top-20 CPS",
        "Printed / Cutoff Distortion", C_ORIG, C_ORIG_LT,
    )

    # Panel A: TYR & FCGR3A vs 6 exact-match Table 6 anchors
    style_ax(ax1, "x")
    panel_header(
        ax1, "A", "Table 5/6 Genes (8 vs. 8 Discovery; 1,677/1,677 DEGs)",
        "TYR & FCGR3A drop ~1.9 log2 units; unreplaced anchors match paper to 0.01",
    )
    ax1.axvline(-1.0, color=C_MUTED, ls="--", lw=0.9, zorder=1)
    ax1.axhspan(5.55, 7.50, color=C_ORIG_LT, alpha=0.33, zorder=0)

    ys = np.arange(len(rows))[::-1]
    for y, (sym, pr, orig, patch, mle, voom, is_hit, note) in zip(ys, rows):
        draw_dumbbell_row(ax1, y, orig, patch, voom=voom, mle=mle,
                          unchanged=(not is_hit), printed=pr)
        if is_hit:
            fold = 2 ** abs(patch - orig)
            ax1.text(patch + 0.14, y, f"{orig:.2f} -> {patch:.2f} ({fold:.1f}x)",
                     va="center", ha="left", fontsize=7.3, fontweight="bold", color=C_ORIG)
        else:
            ax1.text(voom + 0.14, y, f"paper {pr:.2f} (unchanged)",
                     va="center", ha="left", fontsize=6.9, color=C_SLATE)

    ax1.set_yticks(ys)
    ax1.set_yticklabels([f"{r[0]} *" if r[6] else r[0] for r in rows])
    for idx in (0, 1):
        ax1.get_yticklabels()[idx].set_fontweight("bold")
        ax1.get_yticklabels()[idx].set_color(C_ORIG)
    ax1.set_xlim(-7.15, -0.5)
    ax1.set_ylim(-0.65, 7.65)
    ax1.set_xlabel("log2 Fold Change (Keratoconus vs. Control Corneas)")

    # Panel B: Cargo Prioritization Score (CPS) recomputation
    style_ax(ax2, "y")
    panel_header(
        ax2, "B", "Recomputed Cargo Prioritization Score (CPS)",
        "Exact paper CPS formula (30% weight on scaled |log2FC|)",
    )
    ax2.axhspan(0.30, 0.485, color=C_ORIG_LT, alpha=0.28, zorder=0)
    ax2.axhline(0.485, color=C_ORIG, ls="--", lw=1.15, zorder=2)
    ax2.text(0.35, 0.479, "Rank-20 cutoff (0.485)", ha="center", va="top",
             fontsize=6.9, fontweight="bold", color=C_ORIG, zorder=6,
             bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88))

    labels_b = ["TYR\n(Table 6 #12,\ndegree = 3)", "FCGR3A\n(Table 5/6 #18,\nPPI hub deg = 24)"]
    cps_orig = [0.502, 0.489]
    cps_patch = [0.414, 0.406]
    xb = np.arange(2)
    w = 0.30
    ax2.bar(xb - w/2, cps_orig, width=w, color=C_ORIG, alpha=0.88, label="Published / Original", zorder=3)
    ax2.bar(xb + w/2, cps_patch, width=w, color=C_PATCH, alpha=0.90, label="Patched LFC", zorder=3)
    for xi, o, p in zip(xb, cps_orig, cps_patch):
        ax2.text(xi - w/2, o + 0.005, f"{o:.3f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=C_ORIG)
        ax2.text(xi + w/2, p + 0.005, f"{p:.3f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=C_PATCH)

    ax2.set_xticks(xb)
    ax2.set_xticklabels(labels_b, fontsize=7.6)
    ax2.set_xlim(-0.55, 1.55)
    ax2.set_ylim(0.32, 0.56)
    ax2.set_ylabel("Cargo Prioritization Score (CPS)")
    ax2.text(
        0.5, 0.05,
        "Direction, padj, 17v17 replication & FCGR3A hub degree intact",
        transform=ax2.transAxes, ha="center", va="bottom", fontsize=6.8,
        style="italic", color=C_SLATE,
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_BORDER, lw=0.7),
    )

    fig.legend(handles=legend_handles(include_mle=True, include_voom=True, include_unch=True, include_printed=True),
               loc="lower center", bbox_to_anchor=(0.50, 0.014), ncol=6,
               frameon=False, fontsize=7.1, handletextpad=0.25, columnspacing=0.75)
    fig.subplots_adjust(left=0.095, right=0.975, top=0.77, bottom=0.225)
    save_and_mirror(fig, "fig_case_03_PMC13510167.png")


# ---------------------------------------------------------------------------
# CASE 04: PMC8202013 (Frontiers in Immunology, 2021, PMID: 34135895)
# ---------------------------------------------------------------------------
def build_case_04(by_id):
    _, by_sym = load_paper_details("PMC8202013")
    # Highlight Table 1 IGLV3-10 + 7 top shifted significant (padj < 0.01) IG/immune genes
    gene_order = ["IGLV3-10", "IGLV3-9", "IGHV3-13", "IGKV3D-20", "IGHV2-5", "IGLV2-11", "TEAD2", "DEFB1"]
    rows = [by_sym[g] for g in gene_order]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=300,
                                   gridspec_kw={"width_ratios": [1.30, 0.92], "wspace": 0.28})
    set_suptitle(
        fig, 4, "PMC8202013", "Frontiers in Immunology (2021, PMID: 34135895)",
        "COVID-19 Whole Blood (Table 1): Printed IGLV3-10 Overstated 4.20x (+4.50 vs. +2.43)",
        "Printed / Cutoff Distortion", C_ORIG, C_ORIG_LT,
    )

    # Panel A: IGLV3-10 + top shifted IG/immune genes in OXY0 vs HLTY
    style_ax(ax1, "x")
    panel_header(
        ax1, "A", "Table 1 IGLV3-10 & Top Shifted OXY0 vs. HLTY Genes",
        "Non-oxygen COVID-19 (n = 23) vs. Healthy (n = 27); padj < 0.01",
    )
    ax1.axvline(0.0, color=C_SLATE, ls=":", lw=0.8, zorder=1)
    ax1.axvline(1.0, color=C_MUTED, ls="--", lw=0.8, zorder=1)
    ax1.axvline(-1.0, color=C_MUTED, ls="--", lw=0.8, zorder=1)
    ax1.axhspan(6.55, 7.45, color=C_ORIG_LT, alpha=0.36, zorder=0)

    ys = np.arange(len(rows))[::-1]
    for y, r in zip(ys, rows):
        pr = 4.50 if r["symbol"] == "IGLV3-10" else None
        draw_dumbbell_row(ax1, y, r["orig"], r["patch"], voom=r["voom"], mle=r["mle"], printed=pr)
        if r["symbol"] == "IGLV3-10":
            ax1.text(4.72, y, "4.50 -> 2.43 (Table 1)", va="center", ha="left",
                     fontsize=7.3, fontweight="bold", color=C_ORIG)
        elif r["symbol"] in ("IGHV2-5", "IGLV2-11"):
            ax1.text(max(r["orig"], r["patch"], r["mle"]) + 0.34, y, "sign flip", va="center", ha="left",
                     fontsize=7.0, style="italic", color=C_PATCH)
        elif r["symbol"] == "DEFB1":
            ax1.text(r["orig"] - 0.15, y - 0.34, "10.81 -> 7.80", va="top", ha="right",
                     fontsize=6.9, color=C_SLATE)

    ax1.set_yticks(ys)
    ax1.set_yticklabels([f"{r['symbol']} *" if r["symbol"] == "IGLV3-10" else r["symbol"] for r in rows])
    ax1.get_yticklabels()[0].set_fontweight("bold")
    ax1.get_yticklabels()[0].set_color(C_ORIG)
    ax1.set_xlim(-4.7, 11.4)
    ax1.set_ylim(-0.65, 7.65)
    ax1.set_xlabel("log2 Fold Change (OXY0 vs. HLTY)")

    # Panel B: Estimator comparison for Table 1 IGLV3-10
    style_ax(ax2, "y")
    panel_header(
        ax2, "B", "Table 1 IGLV3-10 Across Estimators",
        "Printed 4.50 matches Original apeglm (4.5005) to 2 decimals",
    )
    ig = by_sym["IGLV3-10"]
    cats = ["Table 1\nPrinted", "Original\napeglm", "Patched\napeglm", "Unshrunk\nMLE", "limma-\nvoom"]
    vals = [4.50, ig["orig"], ig["patch"], ig["mle"], ig["voom"]]
    bcols = [C_AMBER, C_ORIG, C_PATCH, C_MLE, C_VOOM]
    xb = np.arange(len(cats))
    ax2.bar(xb, vals, width=0.58, color=bcols, alpha=0.90, zorder=3)
    for xi, v in zip(xb, vals):
        ax2.text(xi, v + 0.12, f"+{v:.2f}\n({2**v:.1f}x)", ha="center", va="bottom",
                 fontsize=7.2, fontweight="bold", color=C_INK)

    ax2.annotate(
        "4.20x linear gap\n(22.6x vs. 5.4x)",
        xy=(2.0, ig["patch"] + 0.85), xytext=(3.15, 4.85),
        ha="center", va="center", fontsize=7.3, fontweight="bold", color=C_ORIG,
        bbox=dict(boxstyle="round,pad=0.26", fc=C_ORIG_LT, ec=C_ORIG, lw=0.85),
        arrowprops=dict(arrowstyle="-|>", color=C_ORIG, lw=1.1, connectionstyle="arc3,rad=0.16"),
    )
    ax2.set_xticks(xb)
    ax2.set_xticklabels(cats, fontsize=7.4)
    ax2.set_ylim(0, 6.1)
    ax2.set_ylabel("log2 Fold Change (OXY0 vs. HLTY)")
    ax2.text(
        0.5, 0.96, "Top-10 rank intact (ordered by 6-contrast padj product)",
        transform=ax2.transAxes, ha="center", va="top", fontsize=6.9,
        style="italic", color=C_SLATE,
    )

    fig.legend(handles=legend_handles(include_mle=True, include_voom=True, include_printed=True),
               loc="lower center", bbox_to_anchor=(0.50, 0.015), ncol=5,
               frameon=False, fontsize=7.3, handletextpad=0.28, columnspacing=0.9)
    fig.subplots_adjust(left=0.105, right=0.975, top=0.77, bottom=0.20)
    save_and_mirror(fig, "fig_case_04_PMC8202013.png")


# ---------------------------------------------------------------------------
# CASE 05: PMC10676314 (Human Genetics, 2023, PMID: 37861717)
# ---------------------------------------------------------------------------
def build_case_05(raw_audit):
    rec = raw_audit["exact_r_rechecks"]["PMC10676314"]
    p = rec["PDGFB"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.45), dpi=300,
                                   gridspec_kw={"width_ratios": [1.22, 1.0], "wspace": 0.30})
    set_suptitle(
        fig, 5, "PMC10676314", "Human Genetics (2023, PMID: 37861717)",
        "Exact 7 vs. 8 KAT6A Recovery: Single Outlier CTRL_10 Inflated Sole Replaced DEG PDGFB 4.09x",
        "Printed / Cutoff Distortion", C_ORIG, C_ORIG_LT,
    )

    # Panel A: PDGFB vs 5 untouched core posterior HOXC genes (all exact 7v8 values from exact_recheck_2papers.md)
    style_ax(ax1, "x")
    panel_header(
        ax1, "A", "PDGFB vs. Untouched Posterior HOXC Cluster (60/60 DEGs)",
        "Exact 15-sample recovery (max err 8.85e-9); Fig. 2C |FC| >= 1.5 intact (38 vs. 38)",
    )
    ax1.axvline(0.0, color=C_SLATE, ls=":", lw=0.8, zorder=1)
    ax1.axvline(-0.585, color=C_MUTED, ls="--", lw=0.75, alpha=0.7, zorder=1)
    ax1.axvline(0.585, color=C_MUTED, ls="--", lw=0.75, alpha=0.7, zorder=1)
    ax1.axhspan(4.55, 5.45, color=C_ORIG_LT, alpha=0.36, zorder=0)

    # Rows: PDGFB (shifted) + 5 untouched HOXC genes from exact_recheck_2papers.md
    rows_a = [
        ("PDGFB *", p["original_apeglm"], p["patched_apeglm"], p["mle_lfc"], p["voom_lfc"], p["pub_lfc"], True),
        ("HOTAIR", 9.46, 9.46, None, None, 9.46, False),
        ("HOXC11", 7.91, 7.91, None, None, 7.91, False),
        ("HOXC-AS3", 7.63, 7.63, None, None, 7.63, False),
        ("HOXC10", 5.20, 5.20, None, None, 5.20, False),
        ("HOXC-AS2", 3.29, 3.29, None, None, 3.29, False),
    ]
    ys = np.arange(len(rows_a))[::-1]
    for y, (nm, orig, patch, mle, voom, pr, is_hit) in zip(ys, rows_a):
        draw_dumbbell_row(ax1, y, orig, patch, voom=voom, mle=mle,
                          unchanged=(not is_hit), printed=pr)
        if is_hit:
            ax1.text(patch + 0.35, y + 0.14, "-5.51 -> -3.48 (4.09x)", va="center", ha="left",
                     fontsize=7.3, fontweight="bold", color=C_ORIG)
            ax1.text(patch + 0.35, y - 0.24, "rank #5 -> #12; padj 5.8e-5", va="center", ha="left",
                     fontsize=6.9, color=C_SLATE)
        else:
            ax1.text(orig + 0.25, y, f"+{orig:.2f} (replaced = FALSE)", va="center", ha="left",
                     fontsize=7.0, color=C_SLATE)

    ax1.set_yticks(ys)
    ax1.set_yticklabels([r[0] for r in rows_a])
    ax1.get_yticklabels()[0].set_fontweight("bold")
    ax1.get_yticklabels()[0].set_color(C_ORIG)
    ax1.set_xlim(-6.5, 14.2)
    ax1.set_ylim(-0.65, 5.65)
    ax1.set_xlabel("log2 Fold Change (KAT6A [n = 7] vs. Control [n = 8])")

    # Panel B: Exact single-sample count anatomy for PDGFB (from exact_recheck_2papers.md)
    style_ax(ax2, "y")
    panel_header(
        ax2, "B", "Single-Sample Outlier Anatomy (PDGFB)",
        "Cook's replacement sets CTRL_10: 428 -> 8.0",
    )
    ctrl_regular = [7, 8, 26, 31, 33, 35, 40]
    ctrl_outlier_raw = 428
    ctrl_outlier_rep = 8.0
    kat6a_counts = [0, 0, 2, 2, 4, 5, 7]

    rng = np.random.default_rng(42)
    x_ctrl = np.zeros(len(ctrl_regular)) + rng.uniform(-0.14, 0.14, len(ctrl_regular))
    x_kat = np.ones(len(kat6a_counts)) + rng.uniform(-0.14, 0.14, len(kat6a_counts))

    # Plot on symlog/log1p scale so both 0-40 and 428 are crystal clear!
    ax2.scatter(x_ctrl, ctrl_regular, s=38, color="#334155", alpha=0.85, edgecolor="white", lw=0.6, zorder=4, label="Other samples")
    ax2.scatter(x_kat, kat6a_counts, s=38, color=C_PATCH, alpha=0.90, edgecolor="white", lw=0.6, zorder=4)
    # Outlier CTRL_10 raw vs Cook-replaced
    ax2.scatter([0.08], [ctrl_outlier_raw], s=68, color=C_ORIG, edgecolor="white", lw=0.8, zorder=6)
    ax2.scatter([0.08], [ctrl_outlier_rep], s=62, color=C_PATCH, marker="o", edgecolor=C_TITLE, lw=0.9, zorder=6)
    ax2.annotate(
        "", xy=(0.08, ctrl_outlier_rep + 1.2), xytext=(0.08, ctrl_outlier_raw - 40),
        arrowprops=dict(arrowstyle="-|>", color=C_ORIG, lw=1.6, ls="--", mutation_scale=11),
        zorder=5,
    )
    ax2.text(0.16, ctrl_outlier_raw, "CTRL_10 raw = 428\n(drives LFC = -5.51)",
             va="center", ha="left", fontsize=7.3, fontweight="bold", color=C_ORIG)
    ax2.text(0.18, 65, "Cook's\nreplacement\n428 -> 8.0",
             va="center", ha="left", fontsize=7.1, fontweight="bold", color=C_PATCH,
             bbox=dict(boxstyle="round,pad=0.22", fc=C_PATCH_LT, ec=C_PATCH, lw=0.8))

    # Median lines
    ax2.hlines(np.median(ctrl_regular + [ctrl_outlier_raw]), -0.25, 0.25, color=C_SLATE, lw=1.4, zorder=3)
    ax2.hlines(np.median(kat6a_counts), 0.75, 1.25, color=C_PATCH, lw=1.4, zorder=3)

    ax2.set_yscale("symlog", linthresh=10)
    ax2.set_yticks([0, 2, 5, 10, 30, 100, 428])
    ax2.set_yticklabels(["0", "2", "5", "10", "30", "100", "428"])
    ax2.set_xticks([0, 1])
    ax2.set_xticklabels(["Control\n(n = 8)", "KAT6A ARTHS\n(n = 7)"], fontsize=8.3, fontweight="bold")
    ax2.set_xlim(-0.42, 1.45)
    ax2.set_ylim(-0.6, 700)
    ax2.set_ylabel("Recovered Raw Read Count (PDGFB)")

    fig.legend(handles=legend_handles(include_mle=True, include_voom=True, include_unch=True, include_printed=True),
               loc="lower center", bbox_to_anchor=(0.50, 0.014), ncol=6,
               frameon=False, fontsize=7.1, handletextpad=0.25, columnspacing=0.75)
    fig.subplots_adjust(left=0.095, right=0.975, top=0.77, bottom=0.195)
    save_and_mirror(fig, "fig_case_05_PMC10676314.png")


# ---------------------------------------------------------------------------
# CASE 06: PMC10721793 (Nature Communications, 2023, PMID: 38097562)
# ---------------------------------------------------------------------------
def build_case_06(by_id):
    tsv = load_tsv("PMC10721793")
    # All 14 driving IFN-gamma genes from verbatim_pathway_audit.md
    ifng_genes = [
        "RAF1", "CASP1", "VAMP4", "PSMB4", "PSMB10", "CD58", "CD74",
        "IFITM2", "CDC37", "IFNGR1", "PSMA4", "CD47", "PSMA3", "ACTR3",
    ]
    rows = [(g, tsv[g]) for g in ifng_genes]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.75), dpi=300,
                                   gridspec_kw={"width_ratios": [1.22, 1.02], "wspace": 0.34})
    set_suptitle(
        fig, 6, "PMC10721793", "Nature Communications (2023, PMID: 38097562)",
        "Human IPF Blood ILC2s: Default lfcShrink Masked IFNGR1 & Type II IFN Suppression",
        "Central-Biology Suppression", C_PATCH, C_PATCH_LT,
    )

    # Panel A: 14 driving IFN-gamma genes
    style_ax(ax1, "x")
    panel_header(
        ax1, "A", "14 Driving Type II IFN Genes Masked Above LFC = -1",
        "19 IPF patients vs. 12 healthy controls (GSE194244); all confirmed by voom",
    )
    ax1.axvspan(-3.0, -1.0, color=C_PATCH_LT, alpha=0.28, zorder=0)
    ax1.axvline(-1.0, color=C_PATCH, ls="--", lw=1.15, zorder=2)
    ax1.axvline(0.0, color=C_SLATE, ls=":", lw=0.8, zorder=1)
    ax1.text(-1.06, 14.35, "DOWN cutoff (LFC < -1)", ha="right", va="top",
             fontsize=6.9, fontweight="bold", color=C_PATCH)

    ys = np.arange(len(rows))[::-1]
    for y, (g, r) in zip(ys, rows):
        if g == "IFNGR1":
            ax1.axhspan(y - 0.44, y + 0.44, color=C_AMBER_LT, alpha=0.55, zorder=0)
        draw_dumbbell_row(ax1, y, r["orig"], r["patch"], voom=r["voom"], mle=None,
                          arrow_lw=1.35, ms=5.3)
        if g == "IFNGR1":
            ax1.text(r["orig"] + 0.08, y, "-0.08 -> -1.09 (title target)",
                     va="center", ha="left", fontsize=7.0, fontweight="bold", color=C_AMBER)
        elif g == "RAF1":
            ax1.text(r["orig"] + 0.07, y, "+1.66 -> -1.63",
                     va="center", ha="left", fontsize=6.9, fontweight="bold", color=C_ORIG)

    ax1.set_yticks(ys)
    ax1.set_yticklabels([f"{g} *" if g == "IFNGR1" else g for g, _ in rows], fontsize=7.6)
    for lbl in ax1.get_yticklabels():
        if lbl.get_text().startswith("IFNGR1"):
            lbl.set_fontweight("bold")
            lbl.set_color(C_AMBER)
    ax1.set_xlim(-2.95, 2.75)
    ax1.set_ylim(-0.65, 14.65)
    ax1.set_xlabel("log2 Fold Change (IPF vs. Healthy Control ILC2s)")

    # Panel B: GO:BP DOWN-arm ORA unmasking (-log10 padj)
    style_ax(ax2, "x")
    panel_header(
        ax2, "B", "Audit DOWN Arm (LFC < -1) GO:BP ORA",
        "DOWN DEGs nearly double (660 -> 1,274); enriched terms 118 -> 413",
    )
    pw_rows = [
        ("Response to Type II IFN\n(10 -> 24 / 135 genes)", 0.05337, 4.565e-6),
        ("Reg. of innate immune\nresponse", 0.269, 1.0e-4),
        ("Type II IFN\nproduction", 0.0547, 2.0e-4),
        ("T-helper 1 type\nimmune response", 0.100, 6.0e-4),
    ]
    y2 = np.arange(len(pw_rows))[::-1]
    h = 0.34
    neglog_orig = [-math.log10(r[1]) for r in pw_rows]
    neglog_patch = [-math.log10(r[2]) for r in pw_rows]
    ax2.barh(y2 + h/2, neglog_orig, height=h, color=C_ORIG, alpha=0.85, label="Original apeglm", zorder=3)
    ax2.barh(y2 - h/2, neglog_patch, height=h, color=C_PATCH, alpha=0.90, label="Patched apeglm", zorder=3)
    thr = -math.log10(0.05)
    ax2.axvline(thr, color=C_MUTED, ls="--", lw=1.05, zorder=2)
    ax2.text(thr + 0.08, 3.56, "padj = 0.05", ha="left", va="top", fontsize=7.0, color=C_MUTED)

    for yi, (lbl, po, pp), lo, lp in zip(y2, pw_rows, neglog_orig, neglog_patch):
        ax2.text(lo + 0.08, yi + h/2, f"padj={po:.3f} (NS)", va="center", ha="left", fontsize=6.9, color=C_ORIG)
        p_str = "4.56e-6" if pp < 1e-5 else f"{pp:.1e}"
        ax2.text(lp + 0.08, yi - h/2, f"padj={p_str}", va="center", ha="left", fontsize=7.0, fontweight="bold", color=C_PATCH)

    ax2.set_yticks(y2)
    ax2.set_yticklabels([r[0] for r in pw_rows], fontsize=7.5)
    ax2.set_xlim(0, 7.1)
    ax2.set_ylim(-1.15, 3.68)
    ax2.set_xlabel("-log10(GO:BP adjusted P-value)")

    # Explicit invariant caveat box at bottom of Panel B
    ax2.text(
        0.50, 0.03,
        "Published Fig. 8b UP arm (LFC > 5): 558 -> 558 DEGs (100% invariant).\n"
        "Fig. 8d TPM check (161.1 -> 53.1 TPM) preserved IFNGR1 in the paper.",
        transform=ax2.transAxes, ha="center", va="bottom", fontsize=6.8, color=C_INK,
        bbox=dict(boxstyle="round,pad=0.28", fc=C_BG_SOFT, ec=C_BORDER, lw=0.85),
    )

    fig.legend(handles=legend_handles(include_mle=False, include_voom=True),
               loc="lower center", bbox_to_anchor=(0.30, 0.012), ncol=3,
               frameon=False, fontsize=7.5, handletextpad=0.3, columnspacing=1.0)
    fig.subplots_adjust(left=0.085, right=0.975, top=0.79, bottom=0.15)
    save_and_mirror(fig, "fig_case_06_PMC10721793.png")


# ---------------------------------------------------------------------------
# CASE 07: PMC12407147 (Frontiers in Anesthesiology, 2024, PMID: 40909996)
# ---------------------------------------------------------------------------
def build_case_07(by_id):
    _, by_sym = load_paper_details("PMC12407147")
    tsv = load_tsv("PMC12407147")

    # Named LUAD-FGA receptors + figure-level unmentioned receptor flips/shifts
    named = ["GRIN2A", "CHRNA2", "GABRP"]
    fig_only = ["HTR3C", "GLRA4", "CHRNB2", "CHRND", "HTR3B"]
    all_genes = named + fig_only
    rows = [by_sym[g] for g in all_genes]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.45), dpi=300,
                                   gridspec_kw={"width_ratios": [1.24, 1.0], "wspace": 0.28})
    set_suptitle(
        fig, 7, "PMC12407147", "Frontiers in Anesthesiology (2024, PMID: 40909996)",
        "TCGA-LUAD High vs. Low FGA (Fig. 2D): Named Receptors Compressed & Plotted Receptors Flip",
        "Central-Biology Suppression", C_PATCH, C_PATCH_LT,
    )

    # Panel A: Dumbbell plot of named vs figure-only receptors
    style_ax(ax1, "x")
    panel_header(
        ax1, "A", "Named LUAD Receptors vs. Plotted Receptor Flips",
        "High FGA (n = 70) vs. Low FGA (n = 317); Fig. 2D +/-1 visual guide",
    )
    ax1.axvline(-1.0, color=C_MUTED, ls="--", lw=0.95, zorder=1)
    ax1.axvline(1.0, color=C_MUTED, ls="--", lw=0.95, zorder=1)
    ax1.axvline(0.0, color=C_SLATE, ls=":", lw=0.75, zorder=1)

    y_pos = [7.6, 6.6, 5.6, 4.2, 3.2, 2.2, 1.2, 0.2]
    ax1.axhspan(5.05, 8.2, color=C_PATCH_LT, alpha=0.25, zorder=0)
    ax1.axhline(4.92, color=C_BORDER, ls="-", lw=0.9, zorder=1)
    ax1.text(5.35, 8.05, "Named in LUAD text", ha="right", va="top", fontsize=6.9, fontweight="bold", color=C_PATCH)
    ax1.text(5.35, 4.78, "Plotted in Fig. 2D (unmentioned)", ha="right", va="top", fontsize=6.9, fontweight="bold", color=C_SLATE)

    for y, r in zip(y_pos, rows):
        draw_dumbbell_row(ax1, y, r["orig"], r["patch"], voom=r["voom"], mle=None, ms=5.8)
        if r["symbol"] == "GRIN2A":
            ax1.text(r["orig"] + 0.14, y, "-1.42 -> -2.56", va="center", ha="left", fontsize=7.1, fontweight="bold", color=C_PATCH)
        elif r["symbol"] == "CHRNA2":
            ax1.text(r["orig"] + 0.14, y, "-0.63 -> -1.48 (crosses -1)", va="center", ha="left", fontsize=7.0, fontweight="bold", color=C_PATCH)
        elif r["symbol"] in ("HTR3C", "GLRA4"):
            ax1.text(max(r["orig"], r["patch"]) + 0.14, y, "sign flip", va="center", ha="left", fontsize=6.9, fontweight="bold", color=C_ORIG)

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([r["symbol"] for r in rows], fontsize=7.9)
    for idx in (0, 1):
        ax1.get_yticklabels()[idx].set_fontweight("bold")
        ax1.get_yticklabels()[idx].set_color(C_PATCH)
    ax1.set_xlim(-3.2, 5.55)
    ax1.set_ylim(-0.45, 8.35)
    ax1.set_xlabel("log2 Fold Change (TCGA-LUAD High vs. Low FGA)")

    # Panel B: Cohort Fig. 2D volcano highlight (subsampled background + paired arrows)
    style_ax(ax2, "both")
    panel_header(
        ax2, "B", "Fig. 2D Volcano Receptor Displacement",
        "padj & text directions intact; plotted magnitudes shift across +/-1",
    )
    rng = np.random.default_rng(7)
    bg_x, bg_y = [], []
    for r in tsv.values():
        if np.isnan(r["padj"]) or np.isnan(r["patch"]):
            continue
        p = max(r["padj"], 1e-22)
        bg_x.append(np.clip(r["patch"], -5.5, 5.5))
        bg_y.append(min(-math.log10(p), 20.0))
    idx_sub = rng.choice(len(bg_x), size=min(2800, len(bg_x)), replace=False)
    ax2.scatter(np.array(bg_x)[idx_sub], np.array(bg_y)[idx_sub],
                s=4.5, color="#cbd5e1", alpha=0.45, rasterized=True, zorder=1)
    ax2.axvline(-1.0, color=C_MUTED, ls="--", lw=0.85, zorder=2)
    ax2.axvline(1.0, color=C_MUTED, ls="--", lw=0.85, zorder=2)
    ax2.axhline(-math.log10(0.05), color=C_MUTED, ls=":", lw=0.85, zorder=2)

    hl_specs = [
        ("GRIN2A", (-0.15, 0.85), "right", "bottom"),
        ("CHRNA2", (-0.30, -0.75), "right", "top"),
        ("HTR3C", (0.25, 0.70), "left", "bottom"),
        ("GLRA4", (0.0, 1.15), "center", "bottom"),
    ]
    for g, (dx_l, dy_l), ha, va in hl_specs:
        r = by_sym[g]
        yv = min(-math.log10(max(r["padj"], 1e-22)), 20.0)
        ax2.annotate(
            "", xy=(r["patch"], yv), xytext=(r["orig"], yv),
            arrowprops=dict(arrowstyle="-|>", color=C_INK, lw=1.25, shrinkA=3.5, shrinkB=4.0, mutation_scale=9),
            zorder=4,
        )
        ax2.scatter([r["orig"]], [yv], s=32, color=C_ORIG, edgecolor="white", lw=0.6, zorder=5)
        ax2.scatter([r["patch"]], [yv], s=34, color=C_PATCH, edgecolor="white", lw=0.6, zorder=5)
        ax2.text(r["patch"] + dx_l, yv + dy_l, g, ha=ha, va=va,
                 fontsize=7.3, fontweight="bold", color=C_TITLE,
                 bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.82), zorder=6)

    ax2.set_xlim(-4.6, 5.4)
    ax2.set_ylim(-0.3, 19.2)
    ax2.set_xlabel("log2 Fold Change (Fig. 2D x-axis)")
    ax2.set_ylabel("-log10(adjusted P-value)")

    fig.legend(handles=legend_handles(include_mle=False, include_voom=True),
               loc="lower center", bbox_to_anchor=(0.30, 0.012), ncol=3,
               frameon=False, fontsize=7.5, handletextpad=0.3, columnspacing=1.0)
    fig.subplots_adjust(left=0.095, right=0.975, top=0.77, bottom=0.18)
    save_and_mirror(fig, "fig_case_07_PMC12407147.png")


# ---------------------------------------------------------------------------
# CASE 08: PMC7650662 (Cancers, 2020, PMID: 32992503)
# ---------------------------------------------------------------------------
def build_case_08(by_id):
    _, by_sym = load_paper_details("PMC7650662")
    # Table 1C Cook-replaced genes with their verbatim printed values from opus_per_paper/PMC7650662.md
    t1c = [
        ("SAGE1", 0.11, True),
        ("HOXA11", 3.09, False),
        ("HOXB6", 3.50, False),
        ("HOXB-AS3", 4.06, False),
        ("TRIM29", 3.77, False),
        ("SLC34A2", 2.89, False),
        ("SOX5", 2.50, False),
    ]
    rows = [(g, pr, by_sym[g], is_hl) for g, pr, is_hl in t1c]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=300,
                                   gridspec_kw={"width_ratios": [1.26, 0.96], "wspace": 0.28})
    set_suptitle(
        fig, 8, "PMC7650662", "Cancers (2020, PMID: 32992503)",
        "Adult TCGA-LAML Table 1C: Headline Biomarker SAGE1 Muted >5-Fold (+0.11 vs. +2.51)",
        "Central-Biology Suppression", C_PATCH, C_PATCH_LT,
    )

    # Panel A: Table 1C Cook-replaced genes
    style_ax(ax1, "x")
    panel_header(
        ax1, "A", "Adult AML Table 1C Shifted Genes (32 Poor vs. 17 Good)",
        "SAGE1 suppressed to +0.12 (paper: 0.11); 6 other Table 1C genes shift 0.8-1.3",
    )
    ax1.axvline(0.0, color=C_SLATE, ls=":", lw=0.8, zorder=1)
    ax1.axvline(1.0, color=C_MUTED, ls="--", lw=0.85, zorder=1)
    ax1.axhspan(5.55, 6.45, color=C_PATCH_LT, alpha=0.38, zorder=0)

    ys = np.arange(len(rows))[::-1]
    for y, (g, pr, r, is_hl) in zip(ys, rows):
        draw_dumbbell_row(ax1, y, r["orig"], r["patch"], voom=r["voom"], mle=r["mle"], printed=pr)
        if is_hl:
            ax1.text(r["mle"] + 0.14, y, "0.12 -> 2.51 (paper 0.11)", va="center", ha="left",
                     fontsize=7.2, fontweight="bold", color=C_PATCH)
        else:
            x_r = max(r["orig"], r["patch"], r["mle"]) + 0.14
            ax1.text(x_r, y, f"paper {pr:.2f}", va="center", ha="left", fontsize=6.9, color=C_SLATE)

    ax1.set_yticks(ys)
    ax1.set_yticklabels([f"{r[0]} *" if r[3] else r[0] for r in rows])
    ax1.get_yticklabels()[0].set_fontweight("bold")
    ax1.get_yticklabels()[0].set_color(C_PATCH)
    ax1.set_xlim(-0.3, 6.85)
    ax1.set_ylim(-0.65, 6.65)
    ax1.set_xlabel("log2 Fold Change (Poor-Risk vs. Good-Risk Adult AML)")

    # Panel B: Linear fold-change restoration for SAGE1 + paediatric TARGET context
    style_ax(ax2, "y")
    panel_header(
        ax2, "B", "SAGE1 Restoration & Paediatric Link",
        "padj < 0.01 call & rlog EFS survival (P = 0.0394) stayed intact",
    )
    sg = by_sym["SAGE1"]
    cats = ["Table 1C\nPrinted\n(0.11)", "Original\nReplay\n(0.12)", "Patched\nReplay\n(2.51)", "limma-\nvoom\n(1.34)", "Paediatric\nTARGET*\n(4.80)"]
    vals = [2**0.11, 2**sg["orig"], 2**sg["patch"], 2**sg["voom"], 2**4.80]
    bcols = [C_AMBER, C_ORIG, C_PATCH, C_VOOM, "#6366f1"]
    xb = np.arange(len(cats))
    ax2.bar(xb, vals, width=0.58, color=bcols, alpha=0.90, zorder=3)
    for xi, v in zip(xb, vals):
        ax2.text(xi, v * 1.13, f"{v:.2f}x" if v < 2 else f"{v:.1f}x", ha="center", va="bottom",
                 fontsize=7.4, fontweight="bold", color=C_INK)

    ax2.set_yscale("log")
    ax2.set_yticks([1, 2, 5, 10, 30])
    ax2.set_yticklabels(["1x", "2x", "5x", "10x", "30x"])
    ax2.set_ylim(0.85, 58)
    ax2.set_xticks(xb)
    ax2.set_xticklabels(cats, fontsize=7.1)
    ax2.set_ylabel("Linear Fold Change (log scale)")
    ax2.text(
        0.04, 0.96, "*Table 1A paediatric cohort reference",
        transform=ax2.transAxes, ha="left", va="top", fontsize=6.8,
        style="italic", color=C_SLATE,
    )

    fig.legend(handles=legend_handles(include_mle=True, include_voom=True, include_printed=True),
               loc="lower center", bbox_to_anchor=(0.50, 0.014), ncol=5,
               frameon=False, fontsize=7.3, handletextpad=0.28, columnspacing=0.9)
    fig.subplots_adjust(left=0.105, right=0.975, top=0.77, bottom=0.21)
    save_and_mirror(fig, "fig_case_08_PMC7650662.png")


# ---------------------------------------------------------------------------
# CASE 09: PMC13801073 (Cells, 2026, PMID: 43082751)
# ---------------------------------------------------------------------------
def build_case_09(by_id):
    tsv = load_tsv("PMC13801073")
    # Printed caveat miR-144-3p + other expanded-cohort shifted urinary miRNAs (excluding artifact 122b-3p)
    mir_order = [
        ("hsa-miR-144-3p", True, -0.32),
        ("hsa-miR-486-5p", False, None),
        ("hsa-miR-15b-5p", False, None),
        ("hsa-miR-17-5p", False, None),
        ("hsa-miR-142-5p", False, None),
        ("hsa-miR-664a-5p", False, None),
        ("hsa-miR-27b-3p", False, None),
    ]
    rows = [(m, is_pr, pr_val, tsv[m]) for m, is_pr, pr_val in mir_order]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=300,
                                   gridspec_kw={"width_ratios": [1.26, 0.96], "wspace": 0.30})
    set_suptitle(
        fig, 9, "PMC13801073", "Cells (2026, PMID: 43082751)",
        "Prostate Cancer Urinary miRNAs: Unpatched apeglm Fabricated the Cited -0.32 miR-144-3p Caveat",
        "Central-Biology Suppression", C_PATCH, C_PATCH_LT,
    )

    # Panel A: miR-144-3p + other shifted urinary miRNAs
    style_ax(ax1, "x")
    panel_header(
        ax1, "A", "Expanded Cohort Shifted Urinary miRNAs (13 PCa vs. 12 BPH)",
        "Only miR-144-3p apeglm (-0.32) is cited in prose; others are Supp. Table S4",
    )
    ax1.axvline(-1.0, color=C_MUTED, ls="--", lw=0.85, zorder=1)
    ax1.axvline(0.0, color=C_SLATE, ls=":", lw=0.8, zorder=1)
    ax1.axhspan(5.55, 6.45, color=C_PATCH_LT, alpha=0.38, zorder=0)

    ys = np.arange(len(rows))[::-1]
    for y, (m, is_pr, pr_val, r) in zip(ys, rows):
        draw_dumbbell_row(ax1, y, r["orig"], r["patch"], voom=r["voom"], mle=r["mle"], printed=pr_val)
        if is_pr:
            ax1.text(0.14, y, "-0.33 -> -2.60 (Sec. 3.2)", va="center", ha="left",
                     fontsize=7.1, fontweight="bold", color=C_PATCH)
        elif m in ("hsa-miR-664a-5p", "hsa-miR-27b-3p"):
            x_r = max(r["orig"], r["patch"], r["mle"], r["voom"]) + 0.16
            ax1.text(x_r, y, "sign flip (unmentioned)", va="center", ha="left",
                     fontsize=6.7, style="italic", color=C_SLATE)

    ax1.set_yticks(ys)
    ax1.set_yticklabels([f"{r[0]} *" if r[1] else r[0] for r in rows], fontsize=7.6)
    ax1.get_yticklabels()[0].set_fontweight("bold")
    ax1.get_yticklabels()[0].set_color(C_PATCH)
    ax1.set_xlim(-5.65, 3.35)
    ax1.set_ylim(-0.65, 6.65)
    ax1.set_xlabel("log2 Fold Change (PCa vs. BPH Urine)")

    # Panel B: Estimator anatomy of hsa-miR-144-3p
    style_ax(ax2, "x")
    panel_header(
        ax2, "B", "hsa-miR-144-3p Across Estimators",
        "Primary unshrunk Table 1 & 8-miRNA score stay intact",
    )
    r144 = tsv["hsa-miR-144-3p"]
    est_rows = [
        ("Unshrunk MLE\n(paper: -3.04)", r144["mle"], C_MLE),
        ("Patched apeglm\n(repaired)", r144["patch"], C_PATCH),
        ("limma-voom\n(independent)", r144["voom"], C_VOOM),
        ("Original apeglm\n(Supp Data S1)", r144["orig"], C_ORIG),
        ("Printed Sec. 3.2\n(Table S4 caveat)", -0.32, C_AMBER),
    ]
    y2 = np.arange(len(est_rows))[::-1]
    ax2.axvline(-1.0, color=C_MUTED, ls="--", lw=0.95, zorder=2)
    ax2.axvline(0.0, color=C_SLATE, ls="-", lw=0.8, zorder=2)
    for yi, (lbl, val, col) in zip(y2, est_rows):
        ax2.barh(yi, val, height=0.58, color=col, alpha=0.90, zorder=3)
        ax2.text(val - 0.08, yi, f"{val:.2f}", va="center", ha="right",
                 fontsize=7.6, fontweight="bold", color=C_INK)

    ax2.set_yticks(y2)
    ax2.set_yticklabels([r[0] for r in est_rows], fontsize=7.4)
    ax2.set_xlim(-3.75, 0.25)
    ax2.set_ylim(-0.65, 4.65)
    ax2.set_xlabel("hsa-miR-144-3p log2 Fold Change")
    ax2.text(
        0.04, 0.05,
        "Note: Dispersion (2.07) & BPH5 outlier\ncautions still stand independently.",
        transform=ax2.transAxes, ha="left", va="bottom", fontsize=6.7, color=C_SLATE,
        bbox=dict(boxstyle="round,pad=0.22", fc=C_BG_SOFT, ec=C_BORDER, lw=0.75),
    )

    fig.legend(handles=legend_handles(include_mle=True, include_voom=True, include_printed=True),
               loc="lower center", bbox_to_anchor=(0.50, 0.014), ncol=5,
               frameon=False, fontsize=7.2, handletextpad=0.28, columnspacing=0.85)
    fig.subplots_adjust(left=0.14, right=0.975, top=0.77, bottom=0.195)
    save_and_mirror(fig, "fig_case_09_PMC13801073.png")


# ---------------------------------------------------------------------------
# CASE 10: PMC12541897 (Glia, 2025, PMID: 40814757)
# ---------------------------------------------------------------------------
def build_case_10(raw_audit):
    rec = raw_audit["exact_r_rechecks"]["PMC12541897"]
    vo = rec["venn_and_ora_by_cutoff"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.55), dpi=300,
                                   gridspec_kw={"width_ratios": [1.08, 1.14], "wspace": 0.34})
    set_suptitle(
        fig, 10, "PMC12541897", "Glia (2025, PMID: 40814757)",
        "P2ry12 Microglia: Two Outlier Mice (S23 & S27) Drive Conditional Fig. 4d Pathway Collapse",
        "Central-Biology Suppression (Conditional Fig. 4d)", C_AMBER, C_AMBER_LT,
    )

    # Panel A: Conditional Figure 4d WT_excl sensitivity across 4 cutoffs
    style_ax(ax1, "y")
    panel_header(
        ax1, "A", "Conditional Fig. 4d WT-Exclusive DEG Sensitivity",
        "2-arm exact replay (n = 29 mice); 78/78 KO_LPS genes flip neg -> pos",
    )
    cutoffs = [
        ("padj < 0.05\n(no LFC)", vo["padj_0.05_no_lfc"]["wt_excl_bug"], vo["padj_0.05_no_lfc"]["wt_excl_fix"], "0 diff\n(invariant)"),
        ("|LFC| >= 0.5", vo["padj_0.05_abs_lfc_ge_0.5"]["wt_excl_bug"], vo["padj_0.05_abs_lfc_ge_0.5"]["wt_excl_fix"], "-83 lost"),
        ("|FC| >= 1.5\n(|LFC|>=0.585)", vo["padj_0.05_abs_fc_ge_1.5"]["wt_excl_bug"], vo["padj_0.05_abs_fc_ge_1.5"]["wt_excl_fix"], "-93 lost"),
        ("|LFC| >= 1.0", vo["padj_0.05_abs_lfc_ge_1.0"]["wt_excl_bug"], vo["padj_0.05_abs_lfc_ge_1.0"]["wt_excl_fix"], "-135 lost"),
    ]
    x1 = np.arange(len(cutoffs))
    w = 0.34
    b_orig = [c[1] for c in cutoffs]
    b_patch = [c[2] for c in cutoffs]
    ax1.bar(x1 - w/2, b_orig, width=w, color=C_ORIG, alpha=0.88, label="Original apeglm", zorder=3)
    ax1.bar(x1 + w/2, b_patch, width=w, color=C_PATCH, alpha=0.90, label="Patched apeglm", zorder=3)

    for xi, (_, bo, bp, tag) in zip(x1, cutoffs):
        ax1.text(xi - w/2, bo + 25, f"{bo:,}", ha="center", va="bottom", fontsize=6.9, color=C_ORIG, fontweight="bold")
        ax1.text(xi + w/2, bp + 25, f"{bp:,}", ha="center", va="bottom", fontsize=6.9, color=C_PATCH, fontweight="bold")
        tc = C_SLATE if xi == 0 else C_ORIG
        bg = C_BG_SOFT if xi == 0 else C_ORIG_LT
        ax1.text(xi, max(bo, bp) + 175, tag, ha="center", va="bottom", fontsize=6.9, fontweight="bold", color=tc,
                 bbox=dict(boxstyle="round,pad=0.18", fc=bg, ec=tc, lw=0.7))

    ax1.set_xticks(x1)
    ax1.set_xticklabels([c[0] for c in cutoffs], fontsize=7.3)
    ax1.set_ylim(0, 2120)
    ax1.set_ylabel("WT-Exclusive DEGs (Fig. 4c/d Input)")
    ax1.text(
        0.5, 0.96, "Outliers: S23 (WT_LPS, 777 genes) & S27 (KO_NS, 501 genes); Fig. 4e intact",
        transform=ax1.transAxes, ha="center", va="top", fontsize=6.6, style="italic", color=C_SLATE,
    )

    # Panel B: Collapse of 16 -> 0 GO:BP translation & OXPHOS terms at |LFC| >= 0.5
    style_ax(ax2, "x")
    panel_header(
        ax2, "B", "Fig. 4d GO:BP Collapse (|LFC| >= 0.5: 16 -> 0)",
        "Expressed background (14,124 genes); unshrunk MLE also yields 0 terms",
    )
    # Exact values from exact_recheck_2papers.md section 1.3
    terms = [
        ("Cytoplasmic translation\n(41 -> 20 genes)", 2.08e-5, 1.00),
        ("Ribosome biogenesis\n(68 -> 55 genes)", 2.16e-5, 0.308),
        ("ATP synth. / electron\ntransport (24 -> 13)", 2.23e-4, 1.00),
        ("Oxidative\nphosphorylation (29 -> 15)", 8.94e-3, 1.00),
    ]
    y2 = np.arange(len(terms))[::-1]
    h = 0.34
    nl_orig = [-math.log10(t[1]) for t in terms]
    nl_patch = [max(-math.log10(t[2]), 0.05) for t in terms]  # tiny visible sliver for FDR=1.00

    ax2.barh(y2 + h/2, nl_orig, height=h, color=C_ORIG, alpha=0.88, zorder=3)
    ax2.barh(y2 - h/2, nl_patch, height=h, color=C_PATCH, alpha=0.90, zorder=3)
    thr = -math.log10(0.05)
    ax2.axvline(thr, color=C_MUTED, ls="--", lw=1.05, zorder=2)
    ax2.text(thr + 0.07, 3.55, "FDR = 0.05", ha="left", va="top", fontsize=7.0, color=C_MUTED)

    for yi, (_, po, pp), lo, lp in zip(y2, terms, nl_orig, nl_patch):
        ax2.text(lo + 0.08, yi + h/2, f"FDR={po:.2e}", va="center", ha="left", fontsize=6.9, fontweight="bold", color=C_ORIG)
        p_txt = "FDR=1.00 (NS)" if pp >= 0.99 else f"FDR={pp:.3f} (NS)"
        ax2.text(lp + 0.08, yi - h/2, p_txt, va="center", ha="left", fontsize=6.9, color=C_PATCH)

    ax2.set_yticks(y2)
    ax2.set_yticklabels([t[0] for t in terms], fontsize=7.3)
    ax2.set_xlim(0, 6.4)
    ax2.set_ylim(-1.12, 3.68)
    ax2.set_xlabel("-log10(GO:BP Fisher ORA FDR)")

    ax2.text(
        0.50, 0.03,
        "Conservative Tier 3: XML states no Fig. 4 LFC cutoff (pure padj < 0.05\n"
        "gives 0 Venn diff). Under |LFC| >= 0.5/0.585/1.0, Fig. 4d collapses.",
        transform=ax2.transAxes, ha="center", va="bottom", fontsize=6.7, color=C_INK,
        bbox=dict(boxstyle="round,pad=0.26", fc=C_AMBER_LT, ec=C_AMBER, lw=0.85),
    )

    h_leg = [
        Patch(facecolor=C_ORIG, alpha=0.88, label="Original apeglm (outlier-driven)"),
        Patch(facecolor=C_PATCH, alpha=0.90, label="Patched apeglm (Cook-repaired)"),
    ]
    fig.legend(handles=h_leg, loc="lower center", bbox_to_anchor=(0.50, 0.012), ncol=2,
               frameon=False, fontsize=7.6)
    fig.subplots_adjust(left=0.075, right=0.975, top=0.78, bottom=0.17)
    save_and_mirror(fig, "fig_case_10_PMC12541897.png")


# ---------------------------------------------------------------------------
# CASE 11: PMC11578155 (IOVS, 2024, PMID: 39546296)
# ---------------------------------------------------------------------------
def build_case_11(by_id):
    _, by_sym = load_paper_details("PMC11578155")
    tsv = load_tsv("PMC11578155")

    # Compute exact sparse-serum distribution across all 284 significant DEGs (padj < 0.05)
    degs = [r for r in tsv.values() if not np.isnan(r["padj"]) and r["padj"] < 0.05]
    assert len(degs) == 284, f"Expected 284 DEGs, got {len(degs)}"

    def bucket_counts(key: str):
        c_lt001 = sum(abs(r[key]) < 0.01 for r in degs)
        c_mid = sum(0.01 <= abs(r[key]) < 1.0 for r in degs)
        c_ge1 = sum(abs(r[key]) >= 1.0 for r in degs)
        return c_lt001, c_mid, c_ge1

    orig_b = bucket_counts("orig")   # (281, 3, 0)
    patch_b = bucket_counts("patch") # (279, 2, 3)

    genes = ["SIK1", "NPIPB5", "H4C12", "OLR1", "F3"]
    rows = [by_sym[g] for g in genes]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.45), dpi=300,
                                   gridspec_kw={"width_ratios": [1.30, 0.94], "wspace": 0.28})
    set_suptitle(
        fig, 11, "PMC11578155", "Invest. Ophthalmol. Vis. Sci. (2024, PMID: 39546296)",
        "Wet AMD Serum mRNA: qPCR-Validated SIK1 (+1.97) & NPIPB5 (-2.58) Erased to ~0 in apeglm",
        "Central-Biology Suppression", C_PATCH, C_PATCH_LT,
    )

    # Panel A: SIK1, NPIPB5, H4C12 vs unshifted OLR1 & F3
    style_ax(ax1, "x")
    panel_header(
        ax1, "A", "Selective Erasure of SIK1 & NPIPB5 in apeglm Outputs",
        "60 wAMD vs. 64 cataract sera; main Table 3 used unshrunk MLE",
    )
    ax1.axvline(-1.0, color=C_MUTED, ls="--", lw=0.9, zorder=1)
    ax1.axvline(1.0, color=C_MUTED, ls="--", lw=0.9, zorder=1)
    ax1.axvline(0.0, color=C_SLATE, ls=":", lw=0.8, zorder=1)
    ax1.axhspan(2.55, 4.45, color=C_PATCH_LT, alpha=0.32, zorder=0)

    ys = np.arange(len(rows))[::-1]
    for y, r in zip(ys, rows):
        g = r["symbol"]
        # Cap extreme sparse-serum MLEs for OLR1 (+24.6) and F3 (+9.6) outside axis
        mle_plot = r["mle"] if abs(r["mle"]) <= 3.5 else None
        is_unch = g in ("OLR1", "F3")
        draw_dumbbell_row(ax1, y, r["orig"], r["patch"], voom=r["voom"], mle=mle_plot,
                          unchanged=is_unch)
        if g == "SIK1":
            # qPCR 2.6-fold = log2(2.6) = +1.3785
            ax1.scatter([math.log2(2.6)], [y], s=82, marker="*", color=C_GOLD, edgecolor="white", lw=0.5, zorder=7)
            ax1.text(r["mle"] + 0.14, y, "+0.0007 -> +1.97\n(qPCR 2.6x)", va="center", ha="left",
                     fontsize=7.0, fontweight="bold", color=C_PATCH)
        elif g == "NPIPB5":
            ax1.text(0.14, y, "-0.0011 -> -2.58", va="center", ha="left",
                     fontsize=7.1, fontweight="bold", color=C_PATCH)
        elif g == "H4C12":
            ax1.text(r["mle"] + 0.14, y, "+0.99 -> +1.35 (unmentioned)", va="center", ha="left",
                     fontsize=6.8, color=C_SLATE)
        elif g in ("OLR1", "F3"):
            ax1.text(r["voom"] + 0.24, y, f"stays ~0.0001 (MLE +{r['mle']:.1f})", va="center", ha="left",
                     fontsize=6.9, color=C_SLATE)

    ax1.set_yticks(ys)
    ax1.set_yticklabels(["SIK1 *\n(qPCR)", "NPIPB5 *", "H4C12", "OLR1", "F3"], fontsize=7.9)
    for idx in (0, 1):
        ax1.get_yticklabels()[idx].set_fontweight("bold")
        ax1.get_yticklabels()[idx].set_color(C_PATCH)
    ax1.set_xlim(-3.35, 4.45)
    ax1.set_ylim(-0.65, 4.65)
    ax1.set_xlabel("log2 Fold Change (wAMD vs. Cataract Control Serum)")

    # Panel B: Sparse serum shrinkage across all 284 DEGs (281 -> 279 stay < 0.01; 0 -> 3 reach >= 1)
    style_ax(ax2, "y")
    panel_header(
        ax2, "B", "Sparse Serum Shrinkage (284 DEGs)",
        "Global shrinkage persists; only 3 DEGs reach |LFC| >= 1",
    )
    cats = ["|LFC| < 0.01\n(near-zero)", "0.01 <= |LFC| < 1\n(modest)", "|LFC| >= 1.0\n(rescued DEGs)"]
    xb = np.arange(3)
    w = 0.34
    # Use log-ish / symlog y-axis so 0 vs 3 is clearly visible alongside 281 vs 279!
    ax2.bar(xb - w/2, orig_b, width=w, color=C_ORIG, alpha=0.88, zorder=3)
    ax2.bar(xb + w/2, patch_b, width=w, color=C_PATCH, alpha=0.90, zorder=3)

    for xi, (vo_c, vp_c) in enumerate(zip(orig_b, patch_b)):
        ax2.text(xi - w/2, vo_c + (22 if vo_c > 10 else 0.35), f"{vo_c}", ha="center", va="bottom",
                 fontsize=7.6, fontweight="bold", color=C_ORIG)
        ax2.text(xi + w/2, vp_c + (22 if vp_c > 10 else 0.35), f"{vp_c}", ha="center", va="bottom",
                 fontsize=7.6, fontweight="bold", color=C_PATCH)

    ax2.annotate(
        "SIK1, NPIPB5,\nH4C12 rescued",
        xy=(2 + w/2, 4.6), xytext=(1.55, 34),
        ha="center", va="center", fontsize=7.1, fontweight="bold", color=C_PATCH,
        bbox=dict(boxstyle="round,pad=0.25", fc=C_PATCH_LT, ec=C_PATCH, lw=0.85),
        arrowprops=dict(arrowstyle="-|>", color=C_PATCH, lw=1.1, connectionstyle="arc3,rad=-0.16"),
    )
    ax2.set_yscale("symlog", linthresh=5)
    ax2.set_yticks([0, 1, 3, 5, 20, 100, 284])
    ax2.set_yticklabels(["0", "1", "3", "5", "20", "100", "284"])
    ax2.set_xticks(xb)
    ax2.set_xticklabels(cats, fontsize=7.2)
    ax2.set_ylim(0, 880)
    ax2.set_ylabel("Number of Significant DEGs (n = 284)")
    ax2.text(
        0.98, 0.96, "Main Table 3 (MLE) & Fig. 5 (Wald stat) intact",
        transform=ax2.transAxes, ha="right", va="top", fontsize=6.7,
        style="italic", color=C_SLATE,
    )

    fig.legend(handles=legend_handles(include_mle=True, include_voom=True, include_unch=True, include_qpcr=True),
               loc="lower center", bbox_to_anchor=(0.50, 0.014), ncol=6,
               frameon=False, fontsize=7.0, handletextpad=0.22, columnspacing=0.68)
    fig.subplots_adjust(left=0.095, right=0.975, top=0.77, bottom=0.205)
    save_and_mirror(fig, "fig_case_11_PMC11578155.png")


def main():
    raw_audit, by_id = load_audit()
    build_case_01(by_id)
    build_case_02(by_id)
    build_case_03(by_id)
    build_case_04(by_id)
    build_case_05(raw_audit)
    build_case_06(by_id)
    build_case_07(by_id)
    build_case_08(by_id)
    build_case_09(by_id)
    build_case_10(raw_audit)
    build_case_11(by_id)
    print("All 11 case-study figures built, em-dash checked, and mirrored byte-identically.")


if __name__ == "__main__":
    main()
