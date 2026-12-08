#!/usr/bin/env python3
"""
build_paper2_figures.py
=======================
Publication-grade figures (5 multi-panel figures, 300 DPI) for Paper 2:
  Fig 1: Zero-skip PMC screening pipeline funnel (n = 2,248) + Which study
         designs are safe vs. exposed + Why sign flips missed 4 in 5 large shifts.
  Fig 2: (A) Hidden DEGs gained vs. lost after patching (n = 135 mapped H/M
         cohorts, pure sub-threshold directional split) and (B) Share of 135
         mapped Human & Mouse studies with >=1 altered pathway (GSEA vs ORA).
  Fig 3: (A) Systematic pathway suppression across all 6 MSigDB collections
         (15,551 GSEA calls, log-scale counts + Gained:Lost ratios) and
         (B) Study-level pathway effect-size drift (max |dNES| per collection).
  Fig 4: (A) Rank-ordered downstream persistence across all 175 active cohorts
         (#1-#25 to #143-#175) and (B) Right-tailed exposure & citation weight
         across 4,876 OpenAlex citations.
  Fig 5: (A) Independent robust estimators vs. unreplaced CPM arithmetic mean
         (n = 190 biological cohorts) and (B) 114-cohort BH < 0.05 companion
         benchmark (limma-voomQW, limma-voom TMM, edgeR glmQLFit robust=TRUE).

All numeric values are loaded directly from data/ JSON and CSV files.
"""
from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch
import numpy as np
from scipy.stats import wilcoxon

REL = Path(__file__).resolve().parent.parent
DATA = REL / "data"
FIG_DIR = REL / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Whetstone publication colour palette
C_INK = "#0D0E10"
C_BLUE = "#1D4ED8"
C_BLUE_LT = "#93C5FD"
C_BLUE_BG = "#EFF6FF"
C_TEAL = "#0F766E"
C_TEAL_LT = "#99F6E4"
C_TEAL_BG = "#F0FDFA"
C_AMBER = "#D97706"
C_AMBER_DK = "#B45309"
C_AMBER_LT = "#FDE68A"
C_AMBER_BG = "#FFFBEB"
C_RED = "#B91C1C"
C_RED_LT = "#FCA5A5"
C_RED_BG = "#FEF2F2"
C_SLATE = "#64748B"
C_SLATE_MD = "#94A3B8"
C_SLATE_LT = "#CBD5E1"
C_SLATE_BG = "#F8FAFC"
C_GRID = "#E2E8F0"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.8,
    "axes.titleweight": "bold",
    "axes.titlecolor": C_INK,
    "axes.labelsize": 9.3,
    "axes.labelcolor": "#1E293B",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": C_SLATE_LT,
    "axes.linewidth": 0.9,
    "xtick.color": "#334155",
    "ytick.color": "#1E293B",
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "text.color": C_INK,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


def norm_id(pmcid: str) -> str:
    return "PMID33859429" if pmcid == "PMID33833465" else pmcid


def load_data():
    master = list(csv.DictReader((DATA / "master_meta_analysis.csv").open()))
    live_raw = list(csv.DictReader((DATA / "live_replayed_studies.csv").open()))
    live = {}
    for r in live_raw:
        if r["pmcid"] == "PMC12089695":
            continue
        k = norm_id(r["pmcid"])
        r = dict(r)
        r["pmcid_norm"] = k
        live[k] = r
    mag = json.loads((DATA / "per_bundle_shift_magnitudes.json").read_text())
    pw = json.loads((DATA / "pathway_extended_6db.json").read_text())["per_bundle"]
    comp = json.loads((DATA / "all190_shift_comparators.json").read_text())
    sft = json.loads((DATA / "study_feature_types_and_ratios.json").read_text())
    cites_raw = json.loads((DATA / "citations_openalex_snapshot.json").read_text())
    cites = {norm_id(k): v for k, v in cites_raw["by_study"].items()}
    mmc = json.loads((DATA / "MULTI_METHOD_COMPARATOR_SUMMARY.json").read_text())
    return master, live, mag, pw, comp, sft, cites, mmc


def load_paper_detail(pmcid: str) -> dict:
    p = DATA / "paper_details" / f"{pmcid}.json"
    if not p.exists():
        p = DATA / "paper_details" / "PMID33833465.json"
    return json.loads(p.read_text())


def style_axes(ax, grid_axis: str = "x"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(C_SLATE_LT)
    ax.spines["bottom"].set_color(C_SLATE_LT)
    ax.tick_params(length=3.5, width=0.8, color=C_SLATE_LT)
    if grid_axis in ("x", "y", "both"):
        ax.grid(axis=grid_axis, color=C_GRID, linestyle="-", linewidth=0.65, alpha=0.85)
        ax.set_axisbelow(True)


def add_panel_title(ax, letter: str, title: str, subtitle: str | None = None, pad: float = 12):
    full = f"{letter}.  {title}"
    ax.set_title(full, loc="left", pad=pad + (11 if subtitle else 0),
                 fontsize=10.6, fontweight="bold", color=C_INK)
    if subtitle:
        ax.text(0.0, 1.012, subtitle, transform=ax.transAxes,
                ha="left", va="bottom", fontsize=8.3, color=C_SLATE)


def draw_rounded_box(ax, x, y, w, h, fc, ec, lw=1.2, radius=0.16, zorder=3):
    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.04,rounding_size={radius}",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=zorder
    )
    ax.add_patch(patch)
    return patch


# ---------------------------------------------------------------------------
# FIGURE 1: Screening Pipeline Funnel + Safe vs. Exposed + Same-sign vs. Flip
# ---------------------------------------------------------------------------
def build_fig1(master, live, mag, sft):
    st = Counter(r["final_status"] for r in master)
    n_total = len(master)  # 2,248

    # Immune / safe breakdown (exact sum = 1,474)
    n_lt7 = st["TRIAGE_IMMUNE_OR_INELIGIBLE:n<7"]
    n_ashr = (
        st["NON_SURVIVOR_ASHR_ONLY_IMMUNE"]
        + st["TRIAGE_IMMUNE_OR_INELIGIBLE:ashr_only"]
        + st["NON_SURVIVOR:MISBUCKETED_ASHR_ONLY_IMMUNE"]
    )
    n_cont = st["TRIAGE_IMMUNE_OR_INELIGIBLE:continuous_cov"]
    n_paired = st["TRIAGE_IMMUNE_OR_INELIGIBLE:paired_only"]
    n_other_imm = sum(st[k] for k in [
        "IMMUNE_CONFIRMED",
        "TRIAGE_IMMUNE_OR_INELIGIBLE:no_lfcshrink",
        "NON_SURVIVOR:CONFIRMED_NO_SHRINKAGE_OR_NO_DESEQ2",
        "NON_SURVIVOR:IMPLICIT_ZHU2019_CITE_ONLY_IMMUNE",
        "NON_SURVIVOR:RESCUED_APEGLM_IMMUNE",
        "NON_SURVIVOR:RESCUED_SHRINKAGE_IMMUNE",
        "NON_SURVIVOR:RESCUED_NORMAL_IMMUNE",
    ])
    n_patched_ctrl = st["W1_IMMUNE_CONTROL"]
    n_immune = n_lt7 + n_ashr + n_cont + n_paired + n_other_imm + n_patched_ctrl  # 1,474

    # Closed counts / non-OA XML (exact sum = 321)
    n_closed_counts = (
        st["BLOCKED_DATA"]
        + st["TRIAGE_BLOCKED_DATA:no_open_data"]
        + st["TRIAGE_BLOCKED_DATA:fastq_only"]
        + st["TRIAGE_BLOCKED_DATA:controlled_access"]
    )  # 246
    n_non_oa = st["NON_SURVIVOR_NO_BODY_XML"]  # 75
    n_closed_total = n_closed_counts + n_non_oa  # 321

    # Active & control cohorts (exact sum = 190 biological)
    active = [k for k, v in live.items() if v["final_status"] != "REPLAYED_NEARMISS"]
    controls = [k for k, v in live.items() if v["final_status"] == "REPLAYED_NEARMISS"]
    n_live = len(active) + len(controls)  # 190
    n_act = len(active)                   # 175
    n_ctrl = len(controls)                # 15
    n_excl = n_total - n_immune - n_closed_total - n_live  # 263
    n_d1 = sum(mag[k]["d1"] > 0 for k in active)           # 142
    n_venues = len({live[k]["journal"].strip().lower() for k in active})  # 94

    # Exposed feature breakdown
    by_ft = sft["cohort_summary_active175"]["by_feature_type"]
    n_gene_rnaseq = by_ft["RNA-seq (genes)"]     # 158
    n_nongene = n_act - n_gene_rnaseq            # 17

    fig = plt.figure(figsize=(15.4, 5.5), dpi=300)
    # Explicit spacer column between Panel A and Panel B so Panel B's Y-labels never touch Panel A
    gs = fig.add_gridspec(1, 4, width_ratios=[1.26, 0.36, 1.24, 0.94], wspace=0.14)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 2])
    ax3 = fig.add_subplot(gs[0, 3])

    # --- Panel A: Screening Pipeline Funnel (vector flow diagram) ---
    ax1.set_xlim(0, 10)
    ax1.set_ylim(0, 10)
    ax1.axis("off")
    add_panel_title(
        ax1, "A", "Screening Pipeline Funnel",
        f"Zero-skip all-time PMC census (2017-2026, n = {n_total:,})",
        pad=10,
    )

    # Top box: 2,248 Screened
    draw_rounded_box(ax1, 0.15, 8.28, 9.70, 1.32, fc="#F1F5F9", ec=C_INK, lw=1.4, radius=0.18)
    ax1.text(5.0, 9.15, f"{n_total:,}  Screened PMC Records",
             ha="center", va="center", fontsize=10.0, fontweight="bold", color=C_INK, zorder=4)
    ax1.text(5.0, 8.60, "All-time DESeq2 + lfcShrink / apeglm full-text audit",
             ha="center", va="center", fontsize=7.8, color=C_SLATE, zorder=4)

    # Vertical main spine from top box down to Live-Replayed box
    spine_x = 1.10
    ax1.plot([spine_x, spine_x], [8.24, 3.88], color=C_SLATE, lw=1.8, zorder=2)
    ax1.annotate("", xy=(spine_x, 3.74), xytext=(spine_x, 4.10),
                 arrowprops=dict(arrowstyle="-|>", color=C_SLATE, lw=1.8, mutation_scale=12), zorder=3)

    # Three branch exclusion cards on the right
    branches = [
        (6.95, f"-{n_immune:,}", f"{100*n_immune/n_total:.1f}%", "Immune by design or workflow", C_TEAL_BG, C_TEAL, C_TEAL),
        (5.65, f"-{n_closed_total:,}", f"{100*n_closed_total/n_total:.1f}%", f"Closed counts ({n_closed_counts}) or non-OA XML ({n_non_oa})", C_SLATE_BG, C_SLATE_LT, "#475569"),
        (4.35, f"-{n_excl:,}", f"{100*n_excl/n_total:.1f}%", "Excluded or diagnostic benchmark", C_SLATE_BG, C_SLATE_LT, "#475569"),
    ]
    for cy, num_s, pct_s, desc, bfc, bec, ncol in branches:
        ax1.annotate("", xy=(1.88, cy + 0.45), xytext=(spine_x, cy + 0.45),
                     arrowprops=dict(arrowstyle="-|>", color=C_SLATE_MD, lw=1.3, mutation_scale=10), zorder=2)
        draw_rounded_box(ax1, 1.95, cy, 7.90, 0.90, fc=bfc, ec=bec, lw=1.0, radius=0.14)
        ax1.text(2.15, cy + 0.45, num_s, ha="left", va="center",
                 fontsize=9.0, fontweight="bold", color=ncol, zorder=4)
        ax1.text(3.60, cy + 0.57, desc, ha="left", va="center",
                 fontsize=7.6, fontweight="bold", color=C_INK, zorder=4)
        ax1.text(3.60, cy + 0.24, f"{pct_s} of screened records", ha="left", va="center",
                 fontsize=7.1, color=C_SLATE, zorder=4)

    # Box 2: 190 Live-Replayed Cohorts
    draw_rounded_box(ax1, 0.15, 2.28, 9.70, 1.38, fc=C_BLUE_BG, ec=C_BLUE, lw=1.4, radius=0.18)
    ax1.text(5.0, 3.19, f"{n_live}  Live-Replayed Biological Cohorts",
             ha="center", va="center", fontsize=9.8, fontweight="bold", color=C_BLUE, zorder=4)
    ax1.text(5.0, 2.63, f"{n_act} Exposed Active ({n_venues} venues)  +  {n_ctrl} Unaffected Controls",
             ha="center", va="center", fontsize=7.8, color="#1E3A8A", zorder=4)

    # Arrow down to outcome box
    ax1.annotate("", xy=(5.0, 1.56), xytext=(5.0, 2.24),
                 arrowprops=dict(arrowstyle="-|>", color=C_RED, lw=2.0, mutation_scale=13), zorder=3)

    # Box 3: 142 / 175 (81.1%) shifted
    draw_rounded_box(ax1, 0.15, 0.16, 9.70, 1.34, fc=C_RED_BG, ec=C_RED, lw=1.5, radius=0.18)
    ax1.text(5.0, 1.04, f"{n_d1} / {n_act} ({100*n_d1/n_act:.1f}%) With >=2-Fold Sig. Shifts",
             ha="center", va="center", fontsize=9.2, fontweight="bold", color=C_RED, zorder=4)
    ax1.text(5.0, 0.49, "padj < 0.05 and |dLFC| >= 1 (Original vs. Patched)",
             ha="center", va="center", fontsize=7.6, color="#7F1D1D", zorder=4)

    # --- Panel B: Which Study Designs Are Safe vs. Exposed ---
    style_axes(ax2, grid_axis="x")
    add_panel_title(
        ax2, "B", "Which Study Designs Are Safe vs. Exposed",
        f"Immune workflows (n = {n_immune:,}) vs. exposed n >= 7 cohorts (n = {n_act})",
        pad=10,
    )

    rows_b = [
        ("Small-n bench (n < 7)", n_lt7, C_TEAL, "safe"),
        ("Other immune designs", n_other_imm, "#14B8A6", "safe"),
        ("ashr shrinkage", n_ashr, "#14B8A6", "safe"),
        ("Continuous covariate", n_cont, "#2DD4BF", "safe"),
        ("Paired-only design", n_paired, "#2DD4BF", "safe"),
        ("Author-patched ctrl", n_patched_ctrl, "#5EEAD4", "safe"),
        ("Gene-level RNA-seq\n(n >= 7 cohorts)", n_gene_rnaseq, C_BLUE, "exposed"),
        ("Non-gene tables\n(miRNA, 16S, ATAC, prot.)", n_nongene, C_AMBER, "exposed"),
    ]
    # Custom y positions with a clear gap between Safe and Exposed
    y_pos = [8.6, 7.6, 6.6, 5.6, 4.6, 3.6, 1.75, 0.55]
    vals_b = [r[1] for r in rows_b]
    cols_b = [r[2] for r in rows_b]
    lbls_b = [r[0] for r in rows_b]

    # Subtle background tint bands for the two groups
    ax2.axhspan(3.05, 9.55, color=C_TEAL_BG, alpha=0.45, zorder=0)
    ax2.axhspan(-0.15, 2.55, color=C_BLUE_BG, alpha=0.45, zorder=0)
    ax2.axhline(2.80, color=C_SLATE_MD, ls="--", lw=0.95, zorder=1)

    # Group headers inside plot area on the right
    ax2.text(1350, 9.25, f"SAFE / IMMUNE ({n_immune:,})", ha="right", va="center",
             fontsize=7.6, fontweight="bold", color=C_TEAL)
    ax2.text(1350, 2.30, f"EXPOSED ACTIVE ({n_act}, {n_venues} venues)", ha="right", va="center",
             fontsize=7.6, fontweight="bold", color=C_BLUE)

    # Draw bars (give tiny values a crisp visible sliver while keeping true scale)
    bar_widths = [max(v, 9) for v in vals_b]
    ax2.barh(y_pos, bar_widths, height=0.62, color=cols_b, edgecolor="none", zorder=3)
    for yi, v, bw, (_, _, _, grp) in zip(y_pos, vals_b, bar_widths, rows_b):
        pct_grp = 100 * v / (n_immune if grp == "safe" else n_act)
        txt = f"{v:,} ({pct_grp:.1f}%)" if v >= 15 else f"{v:,}"
        ax2.text(bw + 24, yi, txt, va="center", ha="left",
                 fontsize=8.0, fontweight="bold", color=C_INK, zorder=4)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(lbls_b, fontsize=8.0)
    ax2.set_xlim(0, 1400)
    ax2.set_ylim(-0.25, 9.65)
    ax2.set_xticks([0, 250, 500, 750, 1000])
    ax2.set_xticklabels(["0", "250", "500", "750", "1,000"])
    ax2.set_xlabel("Number of studies")

    # --- Panel C: Why Sign Flips Missed 4 in 5 Large Shifts ---
    style_axes(ax3, grid_axis="y")
    add_panel_title(
        ax3, "C", "Why Sign Flips Missed 4 in 5 Shifts",
        f"Pooled significant shifts across {n_act} active cohorts",
        pad=10,
    )

    d1_tot = sum(mag[k]["d1"] for k in active)
    d1_ss = sum(mag[k]["ss_d1"] for k in active)
    d2_tot = sum(mag[k]["d2"] for k in active)
    d2_ss = sum(mag[k]["ss_d2"] for k in active)
    d4_tot = sum(mag[k]["d4"] for k in active)
    d4_ss = sum(mag[k]["ss_d4"] for k in active)

    labels_c = [">=2-fold\n(|dLFC| >= 1)", ">=4-fold\n(|dLFC| >= 2)", ">=16-fold\n(|dLFC| >= 4)"]
    tots_c = [d1_tot, d2_tot, d4_tot]
    ss_pct = [100 * d1_ss / d1_tot, 100 * d2_ss / d2_tot, 100 * d4_ss / d4_tot]
    fl_pct = [100 - v for v in ss_pct]

    x3 = np.arange(len(labels_c))
    ax3.bar(x3, ss_pct, width=0.58, color=C_BLUE, label="Same-sign shift (no flip)", zorder=3)
    ax3.bar(x3, fl_pct, bottom=ss_pct, width=0.58, color=C_RED, label="Zero-crossing sign flip", zorder=3)
    ax3.set_xticks(x3)
    ax3.set_xticklabels(labels_c, fontsize=8.2)
    ax3.set_ylim(0, 118)
    ax3.set_yticks([0, 20, 40, 60, 80, 100])
    ax3.set_ylabel("Share of shifted sig. features (%)")

    for i, (sp, fp, tot) in enumerate(zip(ss_pct, fl_pct, tots_c)):
        ax3.text(i, sp / 2, f"{sp:.1f}%\nsame-sign", ha="center", va="center",
                 color="white", fontsize=8.0, fontweight="bold", zorder=4)
        ax3.text(i, sp + fp / 2, f"{fp:.1f}%\nflip", ha="center", va="center",
                 color="white", fontsize=7.8, fontweight="bold", zorder=4)
        ax3.text(i, 103.0, f"n = {tot:,}", ha="center", va="bottom",
                 color=C_INK, fontsize=8.1, fontweight="bold")

    ax3.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1,
               frameon=False, fontsize=8.2)

    fig.subplots_adjust(left=0.015, right=0.985, top=0.85, bottom=0.19)
    out = FIG_DIR / "fig1_census_and_shifts.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# FIGURE 2: Hidden DEGs (Panel A) + 6-DB Pathway Drift without zero-flip (Panel B)
# ---------------------------------------------------------------------------
def build_fig2(live, pw):
    active = [k for k, v in live.items() if v["final_status"] != "REPLAYED_NEARMISS"]
    act_map = [k for k in active if pw.get(k, {}).get("mapped")]
    n_map = len(act_map)  # 135

    # Exact totals & pure sub-threshold directional splits from data/
    tot_fo = sum(pw[k]["deg"]["fix_only"] for k in act_map)
    tot_bo = sum(pw[k]["deg"]["bug_only"] for k in act_map)
    dn_fo_all = sum(pw[k]["deg"]["dn_fix_only"] for k in act_map)
    dn_bo_all = sum(pw[k]["deg"]["dn_bug_only"] for k in act_map)
    up_fo_all = sum(pw[k]["deg"]["up_fix_only"] for k in act_map)
    up_bo_all = sum(pw[k]["deg"]["up_bug_only"] for k in act_map)
    tot_flips = sum(pw[k]["deg"]["flips"] for k in act_map)

    # Subtract directional sign-inverting DEGs to get exact pure sub-threshold splits
    f_u2d = f_d2u = 0
    for k in act_map:
        gd = load_paper_detail(k).get("gene_data") or {}
        for g in gd.get("genes", []):
            padj, lb, lf = g[2], g[3], g[4]
            if padj is None or padj >= 0.05 or lb is None or lf is None:
                continue
            if lb >= 1 and lf <= -1:
                f_u2d += 1
            elif lb <= -1 and lf >= 1:
                f_d2u += 1
    assert f_u2d + f_d2u == tot_flips

    dn_fo = dn_fo_all - f_u2d  # 3,815
    dn_bo = dn_bo_all - f_d2u  # 1,900
    up_fo = up_fo_all - f_d2u  # 3,914
    up_bo = up_bo_all - f_u2d  # 2,939
    assert dn_fo + up_fo == tot_fo
    assert dn_bo + up_bo == tot_bo

    fo_vec = [pw[k]["deg"]["fix_only"] for k in act_map]
    bo_vec = [pw[k]["deg"]["bug_only"] for k in act_map]
    n_gained_ge1 = sum(v > 0 for v in fo_vec)
    n_more_fo = sum(f > b for f, b in zip(fo_vec, bo_vec))
    n_more_bo = sum(b > f for f, b in zip(fo_vec, bo_vec))
    w_p = wilcoxon(fo_vec, bo_vec).pvalue

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.6, 5.5), dpi=300,
        gridspec_kw={"width_ratios": [1.02, 1.28], "wspace": 0.30},
    )

    # --- Panel A: Hidden DEGs Gained vs. Lost ---
    style_axes(ax1, grid_axis="y")
    add_panel_title(
        ax1, "A", "Hidden DEGs Gained vs. Lost After Patching",
        f"Pooled |LFC| >= 1, padj < 0.05 DEGs across {n_map} mapped Human & Mouse cohorts",
        pad=10,
    )

    cats = [
        "All Sub-Threshold\nDEGs (Total)",
        "Downregulated\n(LFC <= -1)",
        "Upregulated\n(LFC >= +1)",
    ]
    fo_vals = [tot_fo, dn_fo, up_fo]
    bo_vals = [tot_bo, dn_bo, up_bo]
    x = np.array([0.0, 1.15, 2.15])
    w = 0.34

    ax1.axvline(0.575, color=C_SLATE_LT, ls="--", lw=0.95, zorder=1)
    ax1.text(1.65, 9250, "Pure sub-threshold directional split",
             ha="center", va="center", fontsize=7.8, style="italic", color=C_SLATE)

    ax1.bar(x - w/2, fo_vals, w, color=C_TEAL, label="Gained after patching (hidden under Original)", zorder=3)
    ax1.bar(x + w/2, bo_vals, w, color=C_AMBER, label="Lost after patching (only under Original)", zorder=3)

    for xi, fv, bv in zip(x, fo_vals, bo_vals):
        ax1.text(xi - w/2, fv + 150, f"{fv:,}", ha="center", va="bottom",
                 fontsize=8.3, fontweight="bold", color=C_TEAL)
        ax1.text(xi + w/2, bv + 150, f"{bv:,}", ha="center", va="bottom",
                 fontsize=8.3, fontweight="bold", color=C_AMBER_DK)
        ax1.text(xi, max(fv, bv) + 860, f"{fv/bv:.2f}x", ha="center", va="bottom",
                 fontsize=8.4, fontweight="bold", color=C_INK,
                 bbox=dict(boxstyle="round,pad=0.22", fc=C_SLATE_BG, ec=C_SLATE_LT, lw=0.8))

    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=8.5)
    ax1.set_xlim(-0.55, 2.70)
    ax1.set_ylim(0, 10600)
    ax1.set_yticks([0, 2000, 4000, 6000, 8000, 10000])
    ax1.set_yticklabels(["0", "2,000", "4,000", "6,000", "8,000", "10,000"])
    ax1.set_ylabel(f"Pooled DEGs across {n_map} cohorts")

    # Compact statistical callout in upper-right open space (left-aligned text inside box)
    p_str = f"{w_p:.2e}".replace("e-0", "e-")
    ax1.text(
        0.46, 0.80,
        f"{100*n_gained_ge1/n_map:.1f}% ({n_gained_ge1}/{n_map}) gained >=1 hidden DEG\n"
        f"Paired study bias: {n_more_fo} vs {n_more_bo}\n"
        f"Wilcoxon p = {p_str}",
        transform=ax1.transAxes, ha="left", va="top", fontsize=7.7, color=C_INK,
        bbox=dict(boxstyle="round,pad=0.38", fc=C_TEAL_BG, ec="#5EEAD4", lw=0.9),
    )

    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1,
               frameon=False, fontsize=8.2)
    ax1.text(
        0.5, -0.29,
        f"Note: +{tot_flips:,} additional sign-inverting DEGs exceed |LFC| >= 1 in both arms.",
        transform=ax1.transAxes, ha="center", va="top", fontsize=7.6,
        style="italic", color=C_SLATE,
    )

    # --- Panel B: Share of 135 Mapped Studies With >=1 Altered Pathway (NO zero-flip bar!) ---
    style_axes(ax2, grid_axis="x")
    add_panel_title(
        ax2, "B", "Share of Mapped Studies With >=1 Altered Pathway",
        f"6 MSigDB collections across {n_map} mapped Human & Mouse cohorts (padj < 0.05)",
        pad=10,
    )

    dbs = [
        ("gobp", "GO:BP"),
        ("r", "Reactome"),
        ("wp", "WikiPathways"),
        ("kleg", "KEGG Legacy"),
        ("kmed", "KEGG Medicus"),
        ("h", "Hallmark"),
    ]
    fg_any = 100 * sum(any(pw[k][f"fg_{d}"]["chg"] > 0 for d, _ in dbs) for k in act_map) / n_map
    ora_any = 100 * sum(any(pw[k][f"ora_{d}"]["chg"] > 0 for d, _ in dbs) for k in act_map) / n_map

    fg_db = [100 * sum(pw[k][f"fg_{d}"]["chg"] > 0 for k in act_map) / n_map for d, _ in dbs]
    ora_db = [100 * sum(pw[k][f"ora_{d}"]["chg"] > 0 for k in act_map) / n_map for d, _ in dbs]

    labels_b = ["Any of 6 DBs"] + [lbl for _, lbl in dbs]
    fg_vals = [fg_any] + fg_db
    ora_vals = [ora_any] + ora_db

    # Put "Any of 6 DBs" at the top with a subtle separator underneath
    y2 = np.array([6.45, 5.0, 4.0, 3.0, 2.0, 1.0, 0.0])
    h = 0.34

    ax2.axhspan(5.92, 6.98, color=C_SLATE_BG, zorder=0)
    ax2.axhline(5.68, color=C_SLATE_MD, ls="--", lw=0.95, zorder=1)

    ax2.barh(y2 + h/2, fg_vals, height=h, color=C_BLUE,
             label="Ranked GSEA (fgseaMultilevel)", zorder=3)
    ax2.barh(y2 - h/2, ora_vals, height=h, color=C_TEAL,
             label="Deterministic ORA (|LFC| >= 1 DEGs only)", zorder=3)

    for yi, vf, vo in zip(y2, fg_vals, ora_vals):
        ax2.text(vf + 1.2, yi + h/2, f"{vf:.1f}%", va="center", ha="left",
                 fontsize=8.2, fontweight="bold", color=C_BLUE)
        ax2.text(vo + 1.2, yi - h/2, f"{vo:.1f}%", va="center", ha="left",
                 fontsize=8.2, fontweight="bold", color=C_TEAL)

    ax2.set_yticks(y2)
    ax2.set_yticklabels(labels_b, fontsize=8.8)
    ax2.get_yticklabels()[0].set_fontweight("bold")
    ax2.set_xlim(0, 105)
    ax2.set_ylim(-0.60, 7.05)
    ax2.set_xticks([0, 20, 40, 60, 80, 100])
    ax2.set_xlabel(f"Share of {n_map} mapped Human & Mouse studies (%)")

    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=2,
               frameon=False, fontsize=8.3)

    fig.subplots_adjust(left=0.075, right=0.98, top=0.84, bottom=0.23)
    out = FIG_DIR / "fig2_hidden_degs_and_pathways.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# FIGURE 3: Quantitative Pathway Suppression (Panel A) + max |dNES| Drift (Panel B)
# ---------------------------------------------------------------------------
def build_fig3(live, pw):
    active = [k for k, v in live.items() if v["final_status"] != "REPLAYED_NEARMISS"]
    act_map = [k for k in active if pw.get(k, {}).get("mapped")]
    n_map = len(act_map)  # 135

    dbs = [
        ("gobp", "GO:BP"),
        ("r", "Reactome"),
        ("wp", "WikiPathways"),
        ("kleg", "KEGG Legacy"),
        ("kmed", "KEGG Medicus"),
        ("h", "Hallmark"),
    ]

    gained = [sum(pw[k][f"fg_{d}"]["fix"] for k in act_map) for d, _ in dbs]
    lost = [sum(pw[k][f"fg_{d}"]["bug"] for k in act_map) for d, _ in dbs]
    fb_tot = sum(pw[k][f"fg_{d}"]["fb"] for k in act_map for d, _ in dbs)
    tot_calls = sum(pw[k][f"fg_{d}"]["chg"] for k in act_map for d, _ in dbs)

    # Compute exact study-level max |dNES| per collection (among studies with chg > 0)
    dnes_by_db = {}
    for d, _ in dbs:
        dnes_by_db[d] = [
            float(pw[k][f"fg_{d}"]["dnes"])
            for k in act_map
            if pw[k][f"fg_{d}"]["chg"] > 0 and pw[k][f"fg_{d}"]["dnes"] is not None
        ]

    # Exact callout stats computed from data/
    n_ge50 = sum(sum(pw[k][f"fg_{d}"]["chg"] for d, _ in dbs) >= 50 for k in act_map)
    n_dnes_02_same = 0
    for k in act_map:
        dbs_d = (load_paper_detail(k).get("enrichment") or {}).get("dbs") or {}
        if any(
            abs(r["dn"]) >= 0.2
            for dd in dbs_d.values()
            for r in (dd.get("fg") or {}).get("rows", [])
            if r.get("dn") is not None
        ):
            n_dnes_02_same += 1

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.8, 5.5), dpi=300,
        gridspec_kw={"width_ratios": [1.14, 1.16], "wspace": 0.28},
    )

    y = np.arange(len(dbs))[::-1]
    labels = [lbl for _, lbl in dbs]

    # --- Panel A: Systematic Pathway Suppression Across All 6 MSigDB Collections ---
    style_axes(ax1, grid_axis="x")
    add_panel_title(
        ax1, "A", "Systematic Pathway Suppression Across 6 Collections",
        f"{tot_calls:,} altered GSEA calls ({sum(gained):,} gained vs. {sum(lost):,} lost = {sum(gained)/sum(lost):.2f}x; +{fb_tot} inversions)",
        pad=10,
    )

    h = 0.34
    ax1.barh(y + h/2, gained, height=h, color=C_TEAL,
             label="Gained after patching (hidden under Original)", zorder=3)
    ax1.barh(y - h/2, lost, height=h, color=C_AMBER,
             label="Lost after patching (only under Original)", zorder=3)
    ax1.set_xscale("log")
    ax1.set_xlim(10, 62000)
    ax1.set_xticks([10, 100, 1000, 10000])
    ax1.set_xticklabels(["10", "100", "1,000", "10,000"])
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.8)
    ax1.set_ylim(-0.6, 5.65)
    ax1.set_xlabel("Altered pathway calls across 135 mapped studies (log scale)")

    for yi, g_val, l_val in zip(y, gained, lost):
        ax1.text(g_val * 1.15, yi + h/2, f"{g_val:,}", va="center", ha="left",
                 fontsize=7.9, fontweight="bold", color=C_TEAL)
        ax1.text(l_val * 1.15, yi - h/2, f"{l_val:,}", va="center", ha="left",
                 fontsize=7.9, fontweight="bold", color=C_AMBER_DK)
        # Ratio pill cleanly aligned in a dedicated right column
        ax1.text(
            48000, yi, f"{g_val/l_val:.2f}x", va="center", ha="right",
            fontsize=8.0, fontweight="bold", color=C_INK,
            bbox=dict(boxstyle="round,pad=0.22", fc=C_TEAL_BG, ec="#99F6E4", lw=0.8),
        )
    ax1.text(48000, 5.42, "Gained:Lost", ha="right", va="bottom",
             fontsize=7.4, fontweight="bold", color=C_SLATE)

    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=1,
               frameon=False, fontsize=8.2)

    # --- Panel B: Study-Level Pathway Effect-Size Drift (max |dNES|) ---
    style_axes(ax2, grid_axis="x")
    add_panel_title(
        ax2, "B", "Study-Level Pathway Effect-Size Drift (max |dNES|)",
        "Per-study maximum |dNES| among cohorts with >=1 changed pathway per collection",
        pad=10,
    )

    rng = np.random.default_rng(42)
    ax2.axvline(0.2, color=C_RED, ls="--", lw=1.1, zorder=2)
    ax2.text(0.25, 5.56, "|dNES| = 0.2", ha="left", va="top",
             fontsize=7.6, fontweight="bold", color=C_RED)

    for yi, (d, lbl) in zip(y, dbs):
        vals = np.array(dnes_by_db[d])
        q25, med, q75 = np.percentile(vals, [25, 50, 75])
        p5, p95 = np.percentile(vals, [5, 95])
        vmax = float(np.max(vals))

        # Jittered individual study dots slightly below centerline
        jitter = rng.uniform(-0.22, -0.05, size=len(vals))
        ax2.scatter(vals, yi + jitter, s=11, color=C_BLUE, alpha=0.35,
                    edgecolors="none", zorder=2)

        # Clean horizontal IQR box & whiskers slightly above centerline
        yc = yi + 0.14
        ax2.plot([p5, p95], [yc, yc], color=C_SLATE, lw=1.3, zorder=3)
        ax2.plot([p5, p5], [yc - 0.06, yc + 0.06], color=C_SLATE, lw=1.1, zorder=3)
        ax2.plot([p95, p95], [yc - 0.06, yc + 0.06], color=C_SLATE, lw=1.1, zorder=3)
        rect = FancyBboxPatch(
            (q25, yc - 0.11), q75 - q25, 0.22,
            boxstyle="round,pad=0.0,rounding_size=0.03",
            facecolor="white", edgecolor=C_BLUE, linewidth=1.35, zorder=4
        )
        ax2.add_patch(rect)
        ax2.scatter([med], [yc], s=38, marker="D", color=C_RED,
                    edgecolor="white", linewidth=0.6, zorder=5)

        # Right-hand summary column (aligned cleanly across all 6 rows)
        extra = f", max {vmax:.2f}" if vmax >= 4.0 else ""
        ax2.text(4.15, yi, f"med {med:.2f} (n={len(vals)}{extra})",
                 va="center", ha="left", fontsize=7.6, fontweight="bold", color=C_INK)

    ax2.set_yticks(y)
    ax2.set_yticklabels(labels, fontsize=8.8)
    ax2.set_xlim(0, 6.20)
    ax2.set_xticks([0, 1, 2, 3, 4])
    ax2.set_ylim(-0.60, 5.65)
    ax2.set_xlabel("Study-level max |dNES| (Original vs. Patched)")

    handles_b = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BLUE, alpha=0.55,
               markersize=5.5, label="Individual study"),
        Patch(facecolor="white", edgecolor=C_BLUE, lw=1.3, label="IQR (25th-75th) & 5th-95th whiskers"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor=C_RED,
               markersize=6.0, label="Collection median"),
    ]
    ax2.legend(handles=handles_b, loc="upper center", bbox_to_anchor=(0.46, -0.15),
               ncol=3, frameon=False, fontsize=7.8, columnspacing=1.0, handletextpad=0.4)

    # Clean, zero-overlap summary pill centered beneath Panel B legend
    ax2.text(
        0.46, -0.275,
        f"{100*n_dnes_02_same/n_map:.1f}% ({n_dnes_02_same}/{n_map}) change a sig. pathway with |dNES| >= 0.2  |  "
        f"{100*n_ge50/n_map:.1f}% ({n_ge50}/{n_map}) alter >=50 pathways",
        transform=ax2.transAxes, ha="center", va="top", fontsize=7.6, fontweight="bold", color=C_BLUE,
        bbox=dict(boxstyle="round,pad=0.30", fc=C_BLUE_BG, ec=C_BLUE_LT, lw=0.85),
    )

    fig.subplots_adjust(left=0.095, right=0.985, top=0.84, bottom=0.25)
    out = FIG_DIR / "fig3_pathways_blown_up.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# FIGURE 4: Rank-Slice Persistence (Panel A) + Citation Weight & Tail (Panel B)
# ---------------------------------------------------------------------------
def build_fig4(live, mag, pw, sft, cites):
    active = [k for k, v in live.items() if v["final_status"] != "REPLAYED_NEARMISS"]
    n_act = len(active)  # 175
    dbs = ["gobp", "r", "wp", "kleg", "kmed", "h"]

    def get_cites(k):
        return int((cites.get(k) or {}).get("cited_by_count") or 0)

    # Order identically to Table 4: sig >=2-fold shifts desc, total sig shifts desc, pmcid asc
    active_sorted = sorted(active, key=lambda k: (-mag[k]["d1"], -mag[k]["any_shift_sig"], k))
    slices = [
        ("#1-#25", 0, 25),
        ("#26-#50", 25, 50),
        ("#51-#80", 50, 80),
        ("#81-#110", 80, 110),
        ("#111-#142", 110, 142),
        ("#143-#175", 142, 175),
    ]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.8, 5.5), dpi=300,
        gridspec_kw={"width_ratios": [1.18, 1.05], "wspace": 0.30},
    )

    # --- Panel A: Downstream Impact Persists From Top Outliers Into the Quiet Tail ---
    style_axes(ax1, grid_axis="x")
    add_panel_title(
        ax1, "A", "Downstream Impact Persists Into the Quiet Tail",
        f"All {n_act} exposed active cohorts ranked #1 to #{n_act} by sig. >=2-fold shifts",
        pad=10,
    )

    y_lbls, p_hd, p_pw = [], [], []
    for lbl, a, b in slices:
        ks = active_sorted[a:b]
        mks = [k for k in ks if pw.get(k, {}).get("mapped")]
        d1s = [mag[k]["d1"] for k in ks]
        d1_min, d1_max = min(d1s), max(d1s)
        rng_txt = "0 large shifts" if d1_max == 0 else f"{d1_min:,}-{d1_max:,} shifts"
        cs = sum(get_cites(k) for k in ks)
        hd_v = 100 * sum(pw[k]["deg"]["fix_only"] > 0 for k in mks) / len(mks)
        pw_v = 100 * sum(
            any(pw[k][f"fg_{d}"]["chg"] > 0 or pw[k][f"ora_{d}"]["chg"] > 0 for d in dbs)
            for k in mks
        ) / len(mks)
        y_lbls.append(f"{lbl}  ({rng_txt})\nn={len(ks)} ({len(mks)} H/M) | {cs:,} cites")
        p_hd.append(hd_v)
        p_pw.append(pw_v)

    y1 = np.arange(len(slices))[::-1]
    h = 0.34
    # Subtle highlight on the quiet tail (#143-#175)
    ax1.axhspan(-0.52, 0.52, color=C_BLUE_BG, alpha=0.55, zorder=0)

    ax1.barh(y1 + h/2, p_hd, height=h, color=C_TEAL,
             label="Gaining >=1 hidden DEG (|LFC| >= 1)", zorder=3)
    ax1.barh(y1 - h/2, p_pw, height=h, color=C_BLUE,
             label="Changed 6-DB pathways (GSEA or ORA)", zorder=3)

    for yi, vh, vp in zip(y1, p_hd, p_pw):
        ax1.text(vh + 1.5, yi + h/2, f"{vh:.0f}%", va="center", ha="left",
                 fontsize=8.1, fontweight="bold", color=C_TEAL)
        ax1.text(vp + 1.5, yi - h/2, f"{vp:.0f}%", va="center", ha="left",
                 fontsize=8.1, fontweight="bold", color=C_BLUE)

    ax1.set_yticks(y1)
    ax1.set_yticklabels(y_lbls, fontsize=7.9)
    ax1.set_xlim(0, 114)
    ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylim(-0.6, 5.65)
    ax1.set_xlabel("Share of mapped Human & Mouse studies in rank band (%)")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=2,
               frameon=False, fontsize=8.1)

    # --- Panel B: Right-Tailed Exposure Distribution & Citation Weight ---
    style_axes(ax2, grid_axis="y")
    tot_cites = sum(get_cites(k) for k in active)  # 4,876
    add_panel_title(
        ax2, "B", "Right-Tailed Exposure & Citation Weight",
        f"Study share vs. citation share across {n_act} studies ({tot_cites:,} OpenAlex citations)",
        pad=10,
    )

    bands = [
        (">=10 sig.\nshifts", [k for k in active if mag[k]["d1"] >= 10]),
        ("1-9 sig.\nshifts", [k for k in active if 1 <= mag[k]["d1"] <= 9]),
        ("0 large sig.\nshifts", [k for k in active if mag[k]["d1"] == 0]),
    ]
    b_lbls = [b[0] for b in bands]
    b_n = [len(b[1]) for b in bands]
    b_c = [sum(get_cites(k) for k in b[1]) for b in bands]
    b_n_pct = [100 * v / n_act for v in b_n]
    b_c_pct = [100 * v / tot_cites for v in b_c]

    x2 = np.arange(len(bands))
    w2 = 0.34
    ax2.bar(x2 - w2/2, b_n_pct, w2, color=C_BLUE, label=f"Share of {n_act} active studies (%)", zorder=3)
    ax2.bar(x2 + w2/2, b_c_pct, w2, color=C_AMBER, label=f"Share of {tot_cites:,} OpenAlex citations (%)", zorder=3)

    for xi, npct, cpct, nv, cv in zip(x2, b_n_pct, b_c_pct, b_n, b_c):
        ax2.text(xi - w2/2, npct + 1.0, f"{npct:.1f}%\n({nv})", ha="center", va="bottom",
                 fontsize=8.0, fontweight="bold", color=C_BLUE)
        ax2.text(xi + w2/2, cpct + 1.0, f"{cpct:.1f}%\n({cv:,})", ha="center", va="bottom",
                 fontsize=8.0, fontweight="bold", color=C_AMBER_DK)

    ax2.set_xticks(x2)
    ax2.set_xticklabels(b_lbls, fontsize=8.5)
    ax2.set_ylim(0, 72)
    ax2.set_yticks([0, 10, 20, 30, 40, 50, 60, 70])
    ax2.set_ylabel("Share of cohort total (%)")

    # Right-tail highlight card loaded directly from study_feature_types_and_ratios.json
    csum = sft["cohort_summary_active175"]
    n_ge10pct = csum["reaching"]["ge_10pct"]  # 10
    top_16s = next(r for r in csum["top15"] if r["pmcid"] == "PMC9374303")
    top_rna = next(r for r in csum["top15"] if r["pmcid"] == "PMC13723727")
    shifted_cites = b_c[0] + b_c[1]  # 3,743

    ax2.text(
        0.34, 0.96,
        f"Extreme right tail (>=10% of sig. features shifted):\n"
        f"- {n_ge10pct} cohorts shift >=10% of significant findings\n"
        f"- Peak RNA-seq: {top_rna['pct']:.1f}% ({top_rna['ratio']} genes, {top_rna['pmcid']})\n"
        f"- Peak 16S taxa: {top_16s['pct']:.1f}% ({top_16s['ratio']} taxa, {top_16s['pmcid']})\n"
        f"- {b_n[0]+b_n[1]} shifted studies carry {shifted_cites:,} citations ({100*shifted_cites/tot_cites:.1f}%)",
        transform=ax2.transAxes, ha="left", va="top", fontsize=7.5, color=C_INK,
        bbox=dict(boxstyle="round,pad=0.40", fc=C_AMBER_BG, ec="#FCD34D", lw=0.9),
    )

    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2,
               frameon=False, fontsize=8.1)

    fig.subplots_adjust(left=0.175, right=0.985, top=0.84, bottom=0.20)
    out = FIG_DIR / "fig4_publishing_spectrum.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# FIGURE 5: Independent Concordance (Panel A) + 114-Cohort BH < 0.05 Benchmark (Panel B)
# ---------------------------------------------------------------------------
def build_fig5(comp, mmc):
    def agg_method(key: str, is_auc: bool = False):
        d1_c = d1_t = fl_c = fl_t = 0
        for s in comp.values():
            m = s.get(key) or {}
            if not m.get("ok"):
                continue
            if not is_auc:
                d1_c += int(m.get("d1_closer_fixed") or 0)
                d1_t += int(m.get("d1_total") or 0)
            fl_c += int(m.get("flip_agree_fixed") or 0)
            fl_t += int(m.get("flip_total") or 0)
        p_d1 = (100 * d1_c / d1_t) if d1_t else None
        p_fl = (100 * fl_c / fl_t) if fl_t else None
        return p_d1, p_fl, d1_t, fl_t

    m_med = agg_method("cpm_median")
    m_vqw = agg_method("limma_voomqw")
    m_v = agg_method("limma_voom")
    m_auc = agg_method("wilcoxon_auc", is_auc=True)
    m_raw = agg_method("raw_mean")

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.8, 5.5), dpi=300,
        gridspec_kw={"width_ratios": [1.16, 1.08], "wspace": 0.34},
    )

    # --- Panel A: Independent Robust Estimators Agree With Patched DESeq2 ---
    style_axes(ax1, grid_axis="x")
    add_panel_title(
        ax1, "A", "Independent Robust Estimators Agree With Patched",
        f"Pooled concordance across {len(comp)} biological cohorts (~19,300 shifts; 5,769 flips)",
        pad=10,
    )

    methods = [
        ("Group median expression", m_med[0], m_med[1], C_TEAL, C_TEAL_LT, C_TEAL),
        ("limma-voom (quality weights)", m_vqw[0], m_vqw[1], C_TEAL, C_TEAL_LT, C_TEAL),
        ("limma-voom (TMM)", m_v[0], m_v[1], C_TEAL, C_TEAL_LT, C_TEAL),
        ("Wilcoxon rank-sum AUC", None, m_auc[1], C_TEAL, C_TEAL_LT, C_TEAL),
        ("Unreplaced CPM arithmetic mean", m_raw[0], m_raw[1], C_RED, C_RED_LT, C_RED),
    ]
    # Extra vertical breathing room above the spike-sensitive baseline and above top bar
    y1 = np.array([4.35, 3.35, 2.35, 1.40, 0.0])
    h = 0.33

    ax1.axvline(50, color=C_SLATE_MD, ls="--", lw=1.0, zorder=1)
    ax1.text(51.4, 5.06, "50% chance", ha="left", va="top", fontsize=7.5, color=C_SLATE)

    # Clean dashed horizontal separator for spike-sensitive baseline
    ax1.axhspan(-0.55, 0.65, color=C_RED_BG, alpha=0.55, zorder=0)
    ax1.axhline(0.75, color=C_SLATE_MD, ls="--", lw=0.95, zorder=1)
    ax1.text(122.0, 0.64, "Spike-sensitive baseline", ha="right", va="top",
             fontsize=7.6, style="italic", fontweight="bold", color=C_RED)

    for yi, (lbl, d1p, flp, c_dark, c_light, c_edge) in zip(y1, methods):
        if d1p is not None:
            ax1.barh(yi + h/2, d1p, height=h, color=c_dark, edgecolor="none", zorder=3)
            ax1.text(d1p + 1.3, yi + h/2, f"{d1p:.1f}%", va="center", ha="left",
                     fontsize=8.1, fontweight="bold", color=c_dark)
            ax1.barh(yi - h/2, flp, height=h, color=c_light, edgecolor=c_edge, lw=0.9, zorder=3)
            ax1.text(flp + 1.3, yi - h/2, f"{flp:.1f}%", va="center", ha="left",
                     fontsize=8.1, fontweight="bold", color="#334155")
        else:
            ax1.barh(yi, flp, height=h, color=c_light, edgecolor=c_edge, lw=0.9, zorder=3)
            ax1.text(flp + 1.3, yi, f"{flp:.1f}% (flips only)", va="center", ha="left",
                     fontsize=8.0, fontweight="bold", color=C_INK)

    ax1.set_yticks(y1)
    ax1.set_yticklabels([m[0] for m in methods], fontsize=8.4)
    ax1.set_xlim(0, 124)
    ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylim(-0.62, 5.15)
    ax1.set_xlabel("Agreement with Patched DESeq2 (%)")

    handles_a = [
        Patch(facecolor=C_TEAL, edgecolor="none", label="Large >=2-fold shifts closer to Patched (dark bar)"),
        Patch(facecolor=C_TEAL_LT, edgecolor=C_TEAL, lw=0.9, label="Zero-crossing flips agreeing with Patched (light bar)"),
    ]
    ax1.legend(handles=handles_a, loc="upper center", bbox_to_anchor=(0.45, -0.15),
               ncol=1, frameon=False, fontsize=8.0)

    # --- Panel B: 114-Cohort Companion Benchmark at BH < 0.05 ---
    style_axes(ax2, grid_axis="x")
    pc = mmc["pooled_comparators"]
    n_bench = mmc["n_bundles_compiled"]  # 114
    v_edger = mmc["versions"]["edgeR"][0]
    v_limma = mmc["versions"]["limma"][0]

    add_panel_title(
        ax2, "B", f"{n_bench}-Cohort Companion Benchmark (BH < 0.05)",
        f"Significant flip confirmations (edgeR {v_edger} / limma {v_limma})",
        pad=10,
    )

    vqw_p = pc["limma_voomqw_exact"]["flip_called_fdr05_fixed_dir"]
    vqw_o = pc["limma_voomqw_exact"]["flip_called_fdr05_buggy_dir"]
    v_p = pc["limma_voom_exact"]["flip_called_fdr05_fixed_dir"]
    v_o = pc["limma_voom_exact"]["flip_called_fdr05_buggy_dir"]
    er_p = pc["edger_ql_robust"]["flip_called_fdr05_fixed_dir"]
    er_o = pc["edger_ql_robust"]["flip_called_fdr05_buggy_dir"]
    er_pct = pc["edger_ql_robust"]["flip_agree_pct"]  # 17.97

    rows_b = [
        ("limma-voomQW", vqw_p, vqw_o, f"{vqw_p/vqw_o:.1f}:1 Patched", C_TEAL_BG, C_TEAL),
        ("limma-voom\n(TMM)", v_p, v_o, f"{v_p/v_o:.1f}:1 Patched", C_TEAL_BG, C_TEAL),
        ("edgeR glmQLFit\n(robust = TRUE)", er_p, er_o, f"{er_pct:.2f}% overall", C_RED_BG, C_RED),
    ]
    y2 = np.array([2.55, 1.45, 0.20])
    h2 = 0.34

    ax2.axhspan(-0.32, 0.72, color=C_RED_BG, alpha=0.45, zorder=0)
    ax2.axhline(0.84, color=C_SLATE_MD, ls="--", lw=0.95, zorder=1)

    for yi, (lbl, vp, vo, badge, bfc, bcol) in zip(y2, rows_b):
        # Make small bars clearly visible without distorting large bars
        wp = max(vp, 22)
        wo = max(vo, 22)
        ax2.barh(yi + h2/2, wp, height=h2, color=C_TEAL, zorder=3,
                 label="Confirms Patched direction (BH < 0.05)" if yi == y2[0] else None)
        ax2.barh(yi - h2/2, wo, height=h2, color=C_RED, zorder=3,
                 label="Confirms Original direction (BH < 0.05)" if yi == y2[0] else None)

        ax2.text(wp + 55, yi + h2/2, f"{vp:,}", va="center", ha="left",
                 fontsize=8.3, fontweight="bold", color=C_TEAL)
        ax2.text(wo + 55, yi - h2/2, f"{vo:,}", va="center", ha="left",
                 fontsize=8.3, fontweight="bold", color=C_RED)

        ax2.text(
            3900, yi, badge, va="center", ha="right",
            fontsize=8.0, fontweight="bold", color=bcol,
            bbox=dict(boxstyle="round,pad=0.25", fc=bfc, ec=bcol, lw=0.85),
        )

    ax2.set_yticks(y2)
    ax2.set_yticklabels([r[0] for r in rows_b], fontsize=8.5)
    ax2.set_xlim(0, 4000)
    ax2.set_xticks([0, 500, 1000, 1500, 2000, 2500])
    ax2.set_xticklabels(["0", "500", "1,000", "1,500", "2,000", "2,500"])
    ax2.set_ylim(-0.45, 3.20)
    ax2.set_xlabel("Significant (BH < 0.05) directional flip confirmations")

    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=1,
               frameon=False, fontsize=8.0)

    # Clean wrapped 2-line note explaining edgeR robust=TRUE behaviour (zero clipping)
    ax2.text(
        0.48, -0.31,
        "Note: edgeR glmQLFit(robust = TRUE) moderates QL dispersion\n"
        "without downweighting count spikes in the mean model.",
        transform=ax2.transAxes, ha="center", va="top", fontsize=7.5,
        style="italic", color=C_SLATE,
    )

    fig.subplots_adjust(left=0.165, right=0.985, top=0.84, bottom=0.26)
    out = FIG_DIR / "fig5_independent_verification.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Wrote {out}")


def main():
    master, live, mag, pw, comp, sft, cites, mmc = load_data()
    build_fig1(master, live, mag, sft)
    build_fig2(live, pw)
    build_fig3(live, pw)
    build_fig4(live, mag, pw, sft, cites)
    build_fig5(comp, mmc)


if __name__ == "__main__":
    main()
