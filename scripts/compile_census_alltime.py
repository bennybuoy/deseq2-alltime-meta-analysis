#!/usr/bin/env python3
"""
Compile all 22 verified census_alltime/results/replay_alltime_A01..A22.json
+ non_survivor_audit_alltime.json + triage_results_01..10.json
+ untouched_alltime_ids.json + parsed_alltime.json + phase3_batches_manifest.json into:
  1) census_alltime/census_alltime_master_ledger.json (strict 811/811 Wave 5 ledger, 0 duplicates)
  2) census_alltime/ALLTIME_GRAND_CENSUS_ROLLUP.json (5-Wave ALL-TIME 2,156/2,156 Grand Rollup)
  3) census_alltime/CENSUS_ALLTIME_FINAL_REPORT.md (publication-ready Wave 5 + 5-Wave report)
  4) census_alltime/HUGE_MISSES_SHORTLIST.md (ranked high-impact showcase & forensic gems shortlist)

Usage:
  python3 compile_census_alltime.py                  # Strict 811/811 & 22/22 final compilation
  python3 compile_census_alltime.py --allow-partial  # Pre-staging dry-run before all 22 batches land
"""

import argparse
import glob
import json
import os
import re
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

SWEEP = str(Path(__file__).resolve().parent.parent)
C5 = f"{SWEEP}/census_alltime"
C3 = f"{SWEEP}/census_3yr"
C4 = f"{SWEEP}/census_447"
FU = f"{SWEEP}/followup_replays"

TIER1_JOURNALS = (
    "nature",
    "cell",
    "science",
    "new england journal of medicine",
    "the lancet",
    "lancet",
)
TIER2_JOURNAL_PATTERNS = (
    "nature ",
    "nat ",
    "cell ",
    "science ",
    "sci ",
    "cancer cell",
    "immunity",
    "neuron",
    "molecular cell",
    "developmental cell",
    "journal of experimental medicine",
    "j exp med",
    "genome medicine",
    "genome biology",
    "genome research",
    "acta neuropathol",
    "molecular systems biology",
    "mol syst biol",
    "ebioMedicine".lower(),
    "elife",
    "pnas",
    "proc natl acad sci",
    "plos biology",
    "nucleic acids res",
    "journal of clinical investigation",
    "j clin invest",
    "gut",
    "hepatology",
    "gastroenterology",
    "circulation",
    "blood",
    "cancer discovery",
    "cancer research",
    "clinical cancer research",
    "embo",
    "current biology",
)

LANDMARK_PMCIDS = {
    "PMC10560290": "Authors manually modified lfcShrink(type='apeglm') to use DESeq2 Cook's-replaced counts so shrunk and unshrunk results match.",
    "PMC10146144": "Authors explicitly observed a single outlier flipping the shrunk LFC sign in DESeq2.",
    "PMC9354612": "Explicitly lowered minReplicatesForReplace = 3 (with poscounts + apeglm) on 14 MB leprosy patients.",
    "PMC7928352": "Explicitly reported 691 Cook's-replaced genes in a PitNET DESeq2 + apeglm cohort.",
}

VALID_CLASSIFICATIONS = {
    "REPLAYED_SIG_FLIP",
    "REPLAYED_SHIFT_ONLY",
    "REPLAYED_ZERO_REPLACED",
    "REPLAYED_NEARMISS",
    "IMMUNE_CONFIRMED",
    "BLOCKED_DATA",
    "DUPLICATE_PREPRINT",
}


def sanitize_text(val):
    """Replace any LC_ALL=C UTF-8 byte-escaped emoji tokens with proper ❌ / ✅."""
    if isinstance(val, str):
        return (
            val.replace("<e2><9d><8c>", "❌")
            .replace("<e2><9c><85>", "✅")
            .replace("\\u003ce2\\u003e\\u003c9d\\u003e\\u003c8c\\u003e", "❌")
            .replace("\\u003ce2\\u003e\\u003c9c\\u003e\\u003c85\\u003e", "✅")
        )
    if isinstance(val, list):
        return [sanitize_text(x) for x in val]
    if isinstance(val, dict):
        return {k: sanitize_text(v) for k, v in val.items()}
    return val


def parse_frac(val):
    """Parse comparator agreement in int, dict, or 'X/Y' string form -> (fixed, total)."""
    if val is None:
        return None, None
    if isinstance(val, dict):
        fixed = None
        for fk in (
            "fixed_agrees", "fixed_agree", "fixed", "agree_fixed", "n_agree",
            "voom_fixed", "wilcox_fixed", "voom_agree_fixed", "auc_agree_fixed",
            "agree_fixed_n", "n_fixed",
        ):
            if fk in val and val[fk] is not None:
                fixed = int(val[fk])
                break
        total = None
        for tk in (
            "total_sig_flips", "total", "n_sig_flips", "n_flips_sig05",
            "denominator", "voom_total", "wilcox_total", "auc_total",
        ):
            if tk in val and val[tk] is not None:
                total = int(val[tk])
                break
        return fixed, total
    if isinstance(val, str):
        m = re.search(r"(\d+)\s*/\s*(\d+)", val)
        if m:
            return int(m.group(1)), int(m.group(2))
        return None, None
    if isinstance(val, (int, float)):
        return int(val), None
    return None, None


def get_first(d, keys, default=None):
    if not isinstance(d, dict):
        return default
    for k in keys:
        if k in d and d[k] is not None:
            return d[k]
    return default


def first_reason(rec, keys):
    """Extract first non-empty string or joined list of strings from rec."""
    if not isinstance(rec, dict):
        return None
    for k in keys:
        v = rec.get(k)
        if isinstance(v, str) and v.strip():
            return v.strip()
        if isinstance(v, list):
            parts = [str(x).strip() for x in v if x is not None and str(x).strip()]
            if parts:
                return " | ".join(parts)
    return None


def _has_sig_flip_key(d):
    return isinstance(d, dict) and any(
        k in d for k in ("n_sig_flips", "n_flips_sig05", "n_sig05_flips", "sig_flips")
    )


def locate_primary_dict(pmcid, p):
    """Find the primary contrast metrics dict & name across diverse worker schemas."""
    # 1. Exact Phase 3 mandated schema: p["sig_flip_summary"]
    sfs = p.get("sig_flip_summary")
    if _has_sig_flip_key(sfs):
        name = (
            sfs.get("primary_contrast")
            or sfs.get("contrast")
            or (p.get("primary_contrast") if isinstance(p.get("primary_contrast"), str) else None)
            or (p.get("flagship_contrast") if isinstance(p.get("flagship_contrast"), str) else None)
            or "primary"
        )
        return name, sfs

    # 2. primary_contrast / primary_contrast_metrics / flagship_contrast as dict
    for pk in ("primary_contrast_metrics", "primary_contrast", "flagship_contrast"):
        pf = p.get(pk)
        if _has_sig_flip_key(pf):
            name = pf.get("name") or pf.get("contrast") or pf.get("primary_contrast") or pf.get("cell_type") or "primary"
            return name, pf

    # 3. replay_metrics / metrics flat or nested
    rm = p.get("replay_metrics") or p.get("metrics") or {}
    prim_str = (
        (p.get("primary_contrast") if isinstance(p.get("primary_contrast"), str) else None)
        or (p.get("flagship_contrast") if isinstance(p.get("flagship_contrast"), str) else None)
    )
    if _has_sig_flip_key(rm):
        name = (
            prim_str
            or rm.get("primary_contrast")
            or rm.get("flagship_contrast")
            or rm.get("contrast")
            or rm.get("label")
            or "primary"
        )
        return name, rm

    if isinstance(rm, dict):
        for subk in ("primary", "flagship", "primary_contrast"):
            if _has_sig_flip_key(rm.get(subk)):
                return subk, rm[subk]
        cands = []
        for k, v in rm.items():
            kl = k.lower()
            if any(skip in kl for skip in ("pooled", "sensitivity", "counterfactual")):
                continue
            if _has_sig_flip_key(v):
                sf = int(get_first(v, ("n_sig_flips", "n_flips_sig05", "n_sig05_flips", "sig_flips"), 0))
                cands.append((sf, k, v))
        if cands:
            cands.sort(key=lambda x: -x[0])
            return cands[0][1], cands[0][2]

    # 4. Top-level flat metrics directly on p
    if _has_sig_flip_key(p):
        name = prim_str or p.get("contrast") or "primary"
        return name, p

    raise ValueError(f"Cannot locate primary metrics dict for {pmcid}")


def _extract_voom_wilcox(cd, n_sig_flips):
    v_fix, v_tot = None, None
    for vk in (
        "voom_fixed", "limma_voom_fixed", "limma_voom_agreement", "limma_voom_agreement_with_fixed",
        "limma_voom_agreement_on_sig_flips", "limma_voom_agreement_sig_flips", "limma_voom_agrees_fixed",
        "limma_voom_agree_sig_flips", "voom_agree_fixed_on_sig_flips", "voom_agree_str", "voom_agree",
        "voom_agree_fixed", "voom_agrees_fixed", "voom_agree_n", "limma_voom_agrees_fixed_n",
    ):
        if vk in cd and cd[vk] is not None:
            v_fix, v_tot = parse_frac(cd[vk])
            if v_fix is not None:
                break
    if v_tot is None:
        v_tot = int(get_first(cd, ("voom_total", "limma_voom_total"), n_sig_flips))

    w_fix, w_tot = None, None
    for wk in (
        "wilcox_fixed", "wilcoxon_auc_fixed", "wilcoxon_auc_agreement", "wilcoxon_auc_agreement_with_fixed",
        "wilcoxon_auc_agreement_on_sig_flips", "wilcoxon_auc_agreement_sig_flips", "wilcoxon_auc_agrees_fixed",
        "wilcoxon_auc_agree_sig_flips", "auc_agree_fixed_on_sig_flips", "wilcox_agree_str", "wilcox_auc_agree",
        "wilcox_agree", "wilcox_agree_fixed", "wilcox_agrees_fixed", "wilcox_auc_agree_n", "auc_agree_n",
        "auc_agree", "wilcoxon_auc_agrees_fixed_n",
    ):
        if wk in cd and cd[wk] is not None:
            w_fix, w_tot = parse_frac(cd[wk])
            if w_fix is not None:
                break
    if w_tot is None:
        w_tot = int(get_first(cd, ("wilcox_total", "auc_total", "wilcoxon_auc_total"), n_sig_flips))

    return v_fix, v_tot, w_fix, w_tot


def _is_sensitivity_or_pooled(k, v):
    parts = [str(k)]
    if isinstance(v, dict):
        for fk in ("contrast", "primary_contrast", "label", "name", "model_label"):
            if v.get(fk):
                parts.append(str(v.get(fk)))
    blob = " ".join(parts).lower()
    return any(skip in blob for skip in ("sensitivity", "counterfactual", "pooled"))


def _extract_contrast_row(d, pmcid="", cname="", strict_key=False):
    if not _has_sig_flip_key(d):
        if strict_key and isinstance(d, dict):
            raise ValueError(f"{pmcid} secondary contrast '{cname}': missing sig-flip count key in {list(d.keys())[:10]}")
        return None
    nsf = int(get_first(d, ("n_sig_flips", "n_flips_sig05", "n_sig05_flips", "sig_flips"), 0))
    nd1 = int(get_first(d, ("n_sig_delta_ge_1", "n_sig05_delta_ge_1", "n_shift1_sig05", "sig_delta_ge_1"), 0))
    md = float(get_first(d, ("max_abs_delta_sig", "max_abs_delta_sig05", "max_delta_sig"), 0.0))
    if nsf == 0:
        return {"n_sig_flips": 0, "n_sig_delta_ge_1": nd1, "max_abs_delta_sig": md, "voom_fixed": 0, "wilcox_fixed": 0}
    vf, vt, wf, wt = _extract_voom_wilcox(d, nsf)
    if vf is None or wf is None or not (0 <= vf <= vt <= nsf) or not (0 <= wf <= wt <= nsf):
        raise ValueError(f"{pmcid} secondary contrast '{cname}': unparseable comparator counts voom={vf}/{vt}, wilcox={wf}/{wt} for n_sig_flips={nsf}")
    return {
        "n_sig_flips": nsf,
        "n_sig_delta_ge_1": nd1,
        "max_abs_delta_sig": md,
        "voom_fixed": vf,
        "voom_total": vt,
        "wilcox_fixed": wf,
        "wilcox_total": wt,
    }


def extract_sig_flip_metrics(pmcid, p):
    """Extract standardized primary contrast + pooled multi-contrast metrics for a REPLAYED_SIG_FLIP paper."""
    prim_name, cd = locate_primary_dict(pmcid, p)

    n_tested = int(get_first(cd, ("n_genes_tested", "n_tested", "genes_tested", "n_features_tested"), 0))
    n_replaced = int(get_first(cd, ("n_replaced", "n_replaced_total", "replaced"), 0))
    n_total_flips = get_first(cd, ("n_total_flips", "n_flips_all", "total_flips", "flips_all"), None)
    n_total_flips = int(n_total_flips) if n_total_flips is not None else None
    n_sig_flips = int(get_first(cd, ("n_sig_flips", "n_flips_sig05", "n_sig05_flips", "sig_flips")))
    n_sig_d1 = int(get_first(cd, ("n_sig_delta_ge_1", "n_sig05_delta_ge_1", "n_shift1_sig05", "sig_delta_ge_1"), 0))
    max_d_sig = float(get_first(cd, ("max_abs_delta_sig", "max_abs_delta_sig05", "max_delta_sig"), 0.0))

    v_fix, v_tot, w_fix, w_tot = _extract_voom_wilcox(cd, n_sig_flips)
    assert v_fix is not None and v_tot == n_sig_flips, f"{pmcid}: voom parse mismatch {v_fix}/{v_tot} vs {n_sig_flips}"
    assert w_fix is not None and w_tot == n_sig_flips, f"{pmcid}: wilcox parse mismatch {w_fix}/{w_tot} vs {n_sig_flips}"

    pooled = {
        "n_contrasts": 1,
        "sum_sig_flips": n_sig_flips,
        "sum_sig_delta_ge_1": n_sig_d1,
        "max_abs_delta_sig": round(max_d_sig, 6),
        "voom_fixed": v_fix,
        "wilcox_fixed": w_fix,
    }

    # Check explicit pooled summary or multi-contrast containers
    rm = p.get("replay_metrics") or p.get("metrics") or {}
    sfs = p.get("sig_flip_summary") if isinstance(p.get("sig_flip_summary"), dict) else {}

    explicit_pool = (
        sfs.get("pooled_multi_contrast")
        or p.get("pooled_multi_contrast")
        or p.get("pooled_summary")
        or (rm.get("pooled_multi_contrast") if isinstance(rm, dict) else None)
        or (rm.get("pooled_summary") if isinstance(rm, dict) else None)
    )
    if isinstance(explicit_pool, dict) and any(
        k in explicit_pool for k in ("sum_sig_flips", "tot_flips_sig05", "n_sig_flips", "total_sig_flips")
    ):
        pf_flips = int(get_first(explicit_pool, ("sum_sig_flips", "tot_flips_sig05", "total_sig_flips", "n_sig_flips")))
        pvf, _, pwf, _ = _extract_voom_wilcox(explicit_pool, pf_flips)
        if pvf is not None and pwf is not None and pf_flips >= n_sig_flips:
            pooled = {
                "n_contrasts": int(get_first(explicit_pool, ("n_contrasts",), 1)),
                "sum_sig_flips": pf_flips,
                "sum_sig_delta_ge_1": int(get_first(explicit_pool, ("sum_sig_delta_ge_1", "tot_shift1_sig05", "n_sig_delta_ge_1"), n_sig_d1)),
                "max_abs_delta_sig": round(float(get_first(explicit_pool, ("max_abs_delta_sig", "max_abs_delta_sig05"), max_d_sig)), 6),
                "voom_fixed": pvf,
                "wilcox_fixed": pwf,
            }
    else:
        all_c = (
            sfs.get("all_contrasts")
            or p.get("all_contrasts")
            or (rm.get("all_contrasts") if isinstance(rm, dict) else None)
        )
        add_c = (
            sfs.get("additional_contrasts")
            or p.get("additional_contrasts")
            or p.get("secondary_contrasts")
            or (rm.get("additional_contrasts") if isinstance(rm, dict) else None)
            or (rm.get("secondary_contrasts") if isinstance(rm, dict) else None)
        )
        if isinstance(all_c, (dict, list)) and len(all_c) > 1:
            items = list(all_c.items()) if isinstance(all_c, dict) else [(str(i), x) for i, x in enumerate(all_c)]
            parsed = []
            for k, v in items:
                if _is_sensitivity_or_pooled(k, v):
                    continue
                row = _extract_contrast_row(v, pmcid, str(k), strict_key=True)
                if row is not None:
                    parsed.append(row)
            if len(parsed) > 1 and sum(x["n_sig_flips"] for x in parsed) >= n_sig_flips:
                pooled = {
                    "n_contrasts": len(parsed),
                    "sum_sig_flips": sum(x["n_sig_flips"] for x in parsed),
                    "sum_sig_delta_ge_1": sum(x["n_sig_delta_ge_1"] for x in parsed),
                    "max_abs_delta_sig": round(max(x["max_abs_delta_sig"] for x in parsed), 6),
                    "voom_fixed": sum(x["voom_fixed"] for x in parsed),
                    "voom_total": sum(x.get("voom_total", x["n_sig_flips"]) for x in parsed),
                    "wilcox_fixed": sum(x["wilcox_fixed"] for x in parsed),
                    "wilcox_total": sum(x.get("wilcox_total", x["n_sig_flips"]) for x in parsed),
                }
        elif isinstance(add_c, (dict, list)) and len(add_c) > 0:
            items = list(add_c.items()) if isinstance(add_c, dict) else [(str(i), x) for i, x in enumerate(add_c)]
            parsed = []
            for k, v in items:
                if _is_sensitivity_or_pooled(k, v):
                    continue
                row = _extract_contrast_row(v, pmcid, str(k), strict_key=True)
                if row is not None:
                    parsed.append(row)
            if parsed:
                pooled = {
                    "n_contrasts": 1 + len(parsed),
                    "sum_sig_flips": n_sig_flips + sum(x["n_sig_flips"] for x in parsed),
                    "sum_sig_delta_ge_1": n_sig_d1 + sum(x["n_sig_delta_ge_1"] for x in parsed),
                    "max_abs_delta_sig": round(max([max_d_sig] + [x["max_abs_delta_sig"] for x in parsed]), 6),
                    "voom_fixed": v_fix + sum(x["voom_fixed"] for x in parsed),
                    "voom_total": v_tot + sum(x.get("voom_total", x["n_sig_flips"]) for x in parsed),
                    "wilcox_fixed": w_fix + sum(x["wilcox_fixed"] for x in parsed),
                    "wilcox_total": w_tot + sum(x.get("wilcox_total", x["n_sig_flips"]) for x in parsed),
                }

    top_flips = get_first(cd, ("top_sig_flips", "top_flips"), None)
    if top_flips is None:
        top_flips = get_first(p, ("top_sig_flips", "top_flips"), [])
    if not isinstance(top_flips, list):
        top_flips = []

    pub_check = (
        p.get("published_table_crosscheck")
        or p.get("published_table_check")
        or p.get("published_crosscheck")
        or (cd.get("published_table_crosscheck") if isinstance(cd, dict) else None)
        or (cd.get("published_comparison") if isinstance(cd, dict) else None)
    )

    return {
        "primary_contrast": sanitize_text(str(prim_name)),
        "n_genes_tested": n_tested,
        "n_replaced": n_replaced,
        "n_total_flips": n_total_flips,
        "n_sig_flips": n_sig_flips,
        "n_sig_delta_ge_1": n_sig_d1,
        "max_abs_delta_sig": round(max_d_sig, 6),
        "voom_fixed": v_fix,
        "voom_total": v_tot,
        "wilcox_fixed": w_fix,
        "wilcox_total": w_tot,
        "pooled_multi_contrast": pooled,
        "top_sig_flips": top_flips[:5],
        "published_crosscheck": pub_check,
    }


def journal_tier(journal_name):
    """Classify journal tier for showcase ranking: 1 = CNS, 2 = flagship sister/high-impact, 3 = peer-reviewed."""
    jl = (journal_name or "").strip().lower()
    if not jl:
        return 3
    if jl in TIER1_JOURNALS:
        return 1
    if any(pat in jl for pat in TIER2_JOURNAL_PATTERNS):
        return 2
    return 3


def compute_showcase_score(row):
    """Transparent composite score for ranking 'Huge Misses' showcase candidates."""
    jt = journal_tier(row.get("journal"))
    tier_bonus = {1: 60.0, 2: 30.0, 3: 0.0}[jt]
    n_flips = int(row.get("n_sig_flips") or 0)
    max_d = float(row.get("max_abs_delta_sig") or 0.0)
    n_d1 = int(row.get("n_sig_delta_ge_1") or 0)
    vt = max(1, int(row.get("voom_total") or 1))
    wt = max(1, int(row.get("wilcox_total") or 1))
    consensus = 0.5 * (int(row.get("voom_fixed") or 0) / vt + int(row.get("wilcox_fixed") or 0) / wt)
    pub_bonus = 15.0 if row.get("published_crosscheck") else 0.0
    landmark_bonus = 25.0 if row.get("pmcid") in LANDMARK_PMCIDS else 0.0
    import math
    score = (
        tier_bonus
        + 18.0 * math.log10(1.0 + n_flips)
        + 2.5 * min(max_d, 15.0)
        + 6.0 * math.log10(1.0 + n_d1)
        + 15.0 * consensus
        + pub_bonus
        + landmark_bonus
    )
    return round(score, 2)


def _format_top_gene(top_flips):
    if not top_flips:
        return "—"
    g0 = top_flips[0]
    if isinstance(g0, str):
        return g0[:40]
    if isinstance(g0, dict):
        gname = g0.get("gene_name") or g0.get("symbol") or g0.get("gene") or g0.get("gene_id") or "?"
        lb = g0.get("lfc_buggy_default") if g0.get("lfc_buggy_default") is not None else g0.get("lfc_buggy")
        lf = g0.get("lfc_fixed_replaced") if g0.get("lfc_fixed_replaced") is not None else g0.get("lfc_fixed")
        if lb is not None and lf is not None:
            try:
                return f"`{gname}` ({float(lb):+.2f} ❌ → {float(lf):+.2f} ✅)"
            except (TypeError, ValueError):
                return f"`{gname}`"
        return f"`{gname}`"
    return "—"


def build_huge_misses_shortlist_md(c5_master, c3_master, c4_master, all_w5_entries):
    """Build HUGE_MISSES_SHORTLIST.md covering Wave 5 top hits, landmark gems, and cross-wave Top 30."""
    w5_sf = c5_master["replayed_sig_flip_comparator_summary"]["per_paper_table"]
    c3_sf = c3_master["replayed_sig_flip_comparator_summary"]["per_paper_table"]
    c4_sf = c4_master["replayed_sig_flip_comparator_summary"]["per_paper_table"]

    w5_scored = sorted(
        [{**x, "wave": "W5 (census_alltime)", "tier": journal_tier(x.get("journal")), "score": compute_showcase_score(x)} for x in w5_sf],
        key=lambda x: (-x["score"], -x["n_sig_flips"], x["pmcid"]),
    )

    combined_unbiased = []
    for wave_lbl, rows in [("W3 (census_447)", c4_sf), ("W4 (census_3yr)", c3_sf), ("W5 (census_alltime)", w5_sf)]:
        for x in rows:
            combined_unbiased.append({
                **x,
                "wave": wave_lbl,
                "tier": journal_tier(x.get("journal")),
                "score": compute_showcase_score(x),
            })
    combined_unbiased.sort(key=lambda x: (-x["score"], -x["n_sig_flips"], x["pmcid"]))

    lines = [
        "# Huge Misses & Flagship Showcase Shortlist — All-Time DESeq2 `lfcShrink` Split-Brain Census (`2017–2026`)",
        "",
        f"**Compiled (UTC):** `{c5_master['census_metadata']['compiled_utc']}`  ",
        "**Sign Convention:** **`❌`** = buggy default `lfcShrink(type = \"apeglm\" | \"normal\")`; **`✅`** = replacement-consistent `counts(dds_rep) <- counts(dds, replaced = TRUE); lfcShrink(dds_rep, ...)`.",
        "",
        "---",
        "",
        f"## 1. Wave 5 (`census_alltime`: 2018–2023 + Newly Indexed) Top Showcase `REPLAYED_SIG_FLIP` Hits (`{len(w5_scored)}` Total)",
        "",
        "| Rank | PMCID | Journal (Date) | Shrinkage | Primary Contrast | `padj<0.05` Flips (`❌→✅`) | `sig |Δ|>=1` | `max|Δ|_sig` | `voom` `✅` | `AUC` `✅` | Top Flipped Gene |",
        "|---:|---|---|---|---|---:|---:|---:|---:|---:|---|",
    ]
    for i, x in enumerate(w5_scored[:25], 1):
        jstr = f"{x['journal']} ({(x['pub_date'] or '')[:7]})"
        pc = x["primary_contrast"]
        if len(pc) > 42:
            pc = pc[:39] + "..."
        lines.append(
            f"| {i} | **{x['pmcid']}** | {jstr} | `{x.get('shrinkage_type')}` | `{pc}` | "
            f"**{x['n_sig_flips']:,}** | {x['n_sig_delta_ge_1']:,} | {x['max_abs_delta_sig']:.2f} | "
            f"{x['voom_fixed']}/{x['voom_total']} | {x['wilcox_fixed']}/{x['wilcox_total']} | {_format_top_gene(x.get('top_sig_flips'))} |"
        )
    if not w5_scored:
        lines.append("| — | *(Pending Wave 5 replay batches)* | — | — | — | — | — | — | — | — | — |")

    lines.extend([
        "",
        "---",
        "",
        "## 2. Landmark Mechanistic & Forensic Case Studies (Wave 5)",
        "",
    ])
    w5_by_id = {e["pmcid"]: e for e in all_w5_entries}
    for pid, desc in LANDMARK_PMCIDS.items():
        ent = w5_by_id.get(pid, {})
        jstr = f"{ent.get('journal', '?')} ({(ent.get('pub_date') or '')[:7]})"
        stat = ent.get("final_status", "PENDING_REPLAY")
        reason = sanitize_text(str(ent.get("reason") or ent.get("design_formula") or ""))
        if len(reason) > 220:
            reason = reason[:217] + "..."
        lines.append(f"- **`{pid}`** (*{jstr}*) — **`{stat}`**: {desc}")
        if reason:
            lines.append(f"  - *Audit detail:* {reason}")

    lines.extend([
        "",
        "---",
        "",
        f"## 3. Cross-Wave Top 30 Flagship Showcase Hits Across All Exhaustive Unbiased Census Waves (`W3 + W4 + W5`: `{len(combined_unbiased)}` `REPLAYED_SIG_FLIP` Papers)",
        "",
        "| Rank | Wave | PMCID | Journal (Date) | Primary Contrast | `padj<0.05` Flips (`❌→✅`) | `sig |Δ|>=1` | `max|Δ|_sig` | `voom` `✅` | `AUC` `✅` |",
        "|---:|---|---|---|---|---:|---:|---:|---:|---:|",
    ])
    for i, x in enumerate(combined_unbiased[:30], 1):
        jstr = f"{x['journal']} ({(x['pub_date'] or '')[:7]})"
        pc = x["primary_contrast"]
        if len(pc) > 44:
            pc = pc[:41] + "..."
        lines.append(
            f"| {i} | `{x['wave']}` | **{x['pmcid']}** | {jstr} | `{pc}` | "
            f"**{x['n_sig_flips']:,}** | {x['n_sig_delta_ge_1']:,} | {x['max_abs_delta_sig']:.2f} | "
            f"{x['voom_fixed']}/{x['voom_total']} | {x['wilcox_fixed']}/{x['wilcox_total']} |"
        )

    # Section 4: High-impact REPLAYED_NEARMISS and BLOCKED_DATA in Wave 5
    w5_nm = [e for e in all_w5_entries if e.get("final_status") == "REPLAYED_NEARMISS"]
    w5_blk_hi = [
        e for e in all_w5_entries
        if e.get("final_status") == "BLOCKED_DATA" and journal_tier(e.get("journal")) <= 2
    ]
    w5_blk_hi.sort(key=lambda e: (journal_tier(e.get("journal")), e["pmcid"]))

    lines.extend([
        "",
        "---",
        "",
        f"## 4. Wave 5 High-Impact Near-Misses (`REPLAYED_NEARMISS`: `{len(w5_nm)}`) & Top-Venue Eligible Blocked Cohorts (`BLOCKED_DATA` Tier 1–2: `{len(w5_blk_hi)}`)",
        "",
        "*(Strictly separated from verified live `REPLAYED_SIG_FLIP` counts; zero CAPTCHA or access-control bypasses.)*",
        "",
    ])
    if w5_nm:
        lines.append("### Near-Misses (`REPLAYED_NEARMISS`: Saved-by-Unshrunk Export / Explicit `ashr` / Non-Default Protection)")
        for e in w5_nm:
            jstr = f"{e['journal']} ({(e['pub_date'] or '')[:7]})"
            rsn = sanitize_text(str(e.get("reason") or e.get("design_formula") or ""))[:180]
            lines.append(f"- **`{e['pmcid']}`** (*{jstr}*): {rsn}")
        lines.append("")
    if w5_blk_hi:
        lines.append("### Top-Venue Eligible `n >= 7` Cohorts Blocked by Controlled Access / Unreleased Raw Counts (`BLOCKED_DATA`)")
        for e in w5_blk_hi[:25]:
            jstr = f"{e['journal']} ({(e['pub_date'] or '')[:7]})"
            rsn = sanitize_text(str(e.get("reason") or e.get("design_formula") or ""))[:180]
            lines.append(f"- **`{e['pmcid']}`** (*{jstr}*): {rsn}")
        lines.append("")
    if not w5_nm and not w5_blk_hi:
        lines.append("- *(None yet — pending Wave 5 replay batches.)*")
        lines.append("")

    return "\n".join(lines)


def build_final_report_md(c5_master, grand_rollup, other_replayed):
    sc = c5_master["summary_counts"]
    db = sc["deep_audit_or_replay_breakdown"]
    roll = sc["census_wide_rollup"]
    cmp_p = c5_master["replayed_sig_flip_comparator_summary"]["primary_contrast_per_paper_pooled"]
    cmp_a = c5_master["replayed_sig_flip_comparator_summary"]["all_primary_contrasts_pooled"]
    sf_rows = c5_master["replayed_sig_flip_comparator_summary"]["per_paper_table"]
    gt = grand_rollup["grand_total_all_5_waves"]
    ex = grand_rollup["exhaustive_unbiased_census_combined_1977_papers"]
    w = grand_rollup["by_wave"]
    q = grand_rollup["full_alltime_pmc_query_coverage"]

    tr = sc["triage_rejected_breakdown"]
    tr_imm_n = roll["IMMUNE_OR_INELIGIBLE_TRIAGE"]
    tr_blk_n = roll["BLOCKED_DATA_TRIAGE"]
    tr_note = (
        f"`{tr_imm_n}` immune/ineligible (`{tr.get('n<7',0)}` `n<7`, `{tr.get('review_or_tool',0)}` review/tool, "
        f"`{tr.get('paired_only',0)}` paired, `{tr.get('continuous_cov',0)}` continuous cov, "
        f"`{tr.get('ashr_only',0)}` `ashr`, `{tr.get('no_lfcshrink',0)}` no `lfcShrink`) + "
        f"`{tr_blk_n}` blocked (`{tr.get('no_open_data',0)}` no open data, `{tr.get('controlled_access',0)}` controlled-access, "
        f"`{tr.get('fastq_only',0)}` FASTQ-only)"
    )

    ashr_n = sc["non_survivor_remaining_breakdown"].get("NON_SURVIVOR_ASHR_ONLY_IMMUNE", 0)
    nobod_n = sc["non_survivor_remaining_breakdown"].get("NON_SURVIVOR_NO_BODY_XML", 0)
    ashr_ge7 = sc.get("non_survivor_ashr_crosses_n_ge_7_counts", {}).get("true", 0)

    active_n = db["total_replayed_live_active_apeglm_normal"]
    alt_n = db["REPLAYED_SIG_FLIP"] + db["REPLAYED_SHIFT_ONLY"]
    alt_pct = round(100.0 * alt_n / max(1, active_n), 2)

    lines = [
        "# Exhaustive All-Time OA PMC DESeq2 `lfcShrink` (`apeglm` / `normal`) Split-Brain Census (`2017–2026`) — Final Report",
        "",
        f"**Compiled (UTC):** `{c5_master['census_metadata']['compiled_utc']}`  ",
        f"**All-Time PMC Query:** `{q['query']}` (`{q['total_alltime_pmc_articles']:,}` frozen PMC all-fields query articles: `{q['already_covered_in_alltime']:,}` already audited in Waves 1–4 + `{q['untouched_alltime_audited_in_census_alltime']:,}` newly audited in Wave 5 `census_alltime` → **100.0% coverage of the frozen PMC query**, `{q['total_screened_across_all_5_waves_unique_pmcids']:,}` total unique PMCIDs screened across all 5 waves).  ",
        "**R Verification Environment:** `DESeq2 1.46.0` / `apeglm 1.28.0` / `limma 3.62.1` (100% reproducible R compute environment)  ",
        "**Sign Convention:** **`❌`** = buggy default `lfcShrink(dds, ..., type = \"apeglm\" | \"normal\")` (unreplaced raw counts vs Cook's-replaced dispersions/size factors); **`✅`** = replacement-consistent `counts(dds_rep) <- counts(dds, replaced = TRUE); lfcShrink(dds_rep, ...)` evaluated against DESeq2-free `limma-voom` and `Wilcoxon AUC` on `counts(dds, normalized = TRUE)`.",
        "",
        "---",
        "",
        "## 1. Executive Accounting (Wave 5 `census_alltime`: 811 / 811 Unique PMCIDs Verified, 0 Duplicates, 0 Missing)",
        "",
        f"All **811** untouched all-time OA PMC articles (`2018–2023` + 4 newly indexed `2024–2026` papers) were partitioned cleanly across **10 triage shards** (`741` full-text XMLs), **non-survivor audit** (`70` papers: `{ashr_n}` `ashr`-only + `{nobod_n}` `<front>`-only no-body XMLs), and **22 independently verified replay/audit batches** (`A01`–`A22`: `{sc['partition_check']['deep_audit_or_replay']}` deep-audited/replayed papers).",
        "",
        "| `census_alltime` Partition / Outcome | Count | Notes |",
        "|---|---:|---|",
        f"| **Deep-Audited / Replayed (22 verified batches `A01`–`A22`)** | **{sc['partition_check']['deep_audit_or_replay']}** | All `187` triage candidates (`76 GOLD + 111 SILVER`) + any rescued overrides |",
        f"| — `REPLAYED_SIG_FLIP` | **{db['REPLAYED_SIG_FLIP']}** | Active `apeglm`/`normal` (`n >= 7` or `minReplicatesForReplace`) live replay with `padj < 0.05` sign flips (`❌ → ✅`) |",
        f"| — `REPLAYED_SHIFT_ONLY` | **{db['REPLAYED_SHIFT_ONLY']}** | Active `apeglm`/`normal` live replay with Cook's replacements & LFC shifts, `0` `padj < 0.05` sign flips |",
        f"| — `REPLAYED_ZERO_REPLACED` | **{db['REPLAYED_ZERO_REPLACED']}** | Active `apeglm`/`normal` live replay with `0` modified counts (genuine clean null) |",
        f"| — `REPLAYED_NEARMISS` | **{db['REPLAYED_NEARMISS']}** | Near-misses protected from published flip (Saved-by-Unshrunk Export, explicit `ashr`, or non-default protection) |",
        f"| — `IMMUNE_CONFIRMED` | **{db['IMMUNE_CONFIRMED']}** | Verified `max cell n < 7`, `ashr`-only, `minReplicatesForReplace = Inf`, paired `n = 1`, continuous covariates, or manual patch (`PMC10560290`) |",
        f"| — `BLOCKED_DATA` | **{db['BLOCKED_DATA']}** | Controlled-access/private portals, FASTQ-only, or float-only matrices (zero CAPTCHA/access bypasses) |",
        f"| — `DUPLICATE_PREPRINT` | **{db['DUPLICATE_PREPRINT']}** | Preprint of a peer-reviewed article already accounted for in the census (excluded from hit-rate denominators) |",
        f"| **Triage-Rejected (10 shards)** | **{sc['partition_check']['triage_rejected_10_shards']}** | {tr_note} |",
        f"| **Non-Survivor Audit (`non_survivor_audit_alltime.json`)** | **{sc['partition_check']['non_survivor_audit_remaining']}** | `{ashr_n}` confirmed `ashr`-only (`{ashr_ge7}` crossing `n >= 7` protected by `ashr`) + `{nobod_n}` `<front>`-only `NO_BODY_XML` |",
        f"| **Total `census_alltime` Verified** | **{sc['total_papers']}** | `0` duplicates, `0` missing, `0` active-ledger cross-wave overlap (33 W2 papers were promoted from W1 screening shards) |",
        "",
        "### Wave 5 (`census_alltime`) Hit Rates & Ground-Truth Comparator Consensus",
        f"- **Active `apeglm`/`normal` live replays:** **`{active_n}`** (`{db['REPLAYED_SIG_FLIP']}` `REPLAYED_SIG_FLIP` + `{db['REPLAYED_SHIFT_ONLY']}` `REPLAYED_SHIFT_ONLY` + `{db['REPLAYED_ZERO_REPLACED']}` `REPLAYED_ZERO_REPLACED`).",
        f"- **Altered by the Cook's-replacement bug:** **`{alt_n} / {active_n}` (`{alt_pct:.2f}%`)**.",
        f"- **Significant (`padj < 0.05`) sign-flip incidence:** **`{db['REPLAYED_SIG_FLIP']} / {active_n}` (`{c5_master['replayed_sig_flip_comparator_summary']['sig_flip_rate_among_active_replayed']['pct']:.2f}%`)** among active live replays (`{db['REPLAYED_SIG_FLIP']} / {db['total_replayed_including_nearmiss']}` = `{c5_master['replayed_sig_flip_comparator_summary']['sig_flip_rate_including_nearmiss']['pct']:.2f}%` including `{db['REPLAYED_NEARMISS']}` near-misses protected by unshrunk export or explicit `ashr`).",
        f"- **Pooled comparator consensus across all `{cmp_p['n_papers']}` `census_alltime` `REPLAYED_SIG_FLIP` papers (1 flagship contrast per paper; `{cmp_p['total_sig_flips']:,}` `padj < 0.05` flips, `{cmp_p['total_sig_delta_ge_1']:,}` `sig |Δ| >= 1`, `max|Δ| = {cmp_p['max_abs_delta_sig']:.3f}`):**",
        f"  - **`limma-voom` agrees with fixed `✅`:** **`{cmp_p['limma_voom_fixed_agrees']:,} / {cmp_p['limma_voom_total']:,}` (`{cmp_p['limma_voom_pct']:.2f}%`)** — `{cmp_p['papers_with_majority_voom_fixed']}/{cmp_p['n_papers']}` papers majority-`✅`, `{cmp_p['papers_with_100pct_voom_fixed']}/{cmp_p['n_papers']}` papers 100%-`✅`.",
        f"  - **`Wilcoxon AUC` agrees with fixed `✅`:** **`{cmp_p['wilcoxon_auc_fixed_agrees']:,} / {cmp_p['wilcoxon_auc_total']:,}` (`{cmp_p['wilcoxon_auc_pct']:.2f}%`)** — `{cmp_p['papers_with_majority_wilcox_fixed']}/{cmp_p['n_papers']}` papers majority-`✅`, `{cmp_p['papers_with_100pct_wilcox_fixed']}/{cmp_p['n_papers']}` papers 100%-`✅`.",
        f"- **All primary contrasts pooled (`{cmp_a['n_contrasts']}` contrasts, `{cmp_a['total_sig_flips']:,}` flips):** **`limma-voom` `{cmp_a['limma_voom_fixed_agrees']:,}/{cmp_a['limma_voom_total']:,}` (`{cmp_a['limma_voom_pct']:.2f}%`) `✅`**, **`Wilcoxon AUC` `{cmp_a['wilcoxon_auc_fixed_agrees']:,}/{cmp_a['wilcoxon_auc_total']:,}` (`{cmp_a['wilcoxon_auc_pct']:.2f}%`) `✅`**.",
        "",
        "---",
        "",
        "## 2. Grand 5-Wave ALL-TIME Publication Rollup (`2,156 / 2,156` OA PMC = 100% Coverage)",
        "",
        "| Wave | Screened Scope | Active `apeglm`/`normal` Live Replays | `REPLAYED_SIG_FLIP` | `REPLAYED_SHIFT_ONLY` | `REPLAYED_ZERO_REPLACED` | `REPLAYED_NEARMISS` | Primary `padj<0.05` Flips | `limma-voom` `✅` | `Wilcoxon AUC` `✅` |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        f"| **Wave 1: Original Drop** | Purposive 2021–2026 (`12` live) | {w['wave1_original_drop']['active_replayed']} | {w['wave1_original_drop']['REPLAYED_SIG_FLIP']} | {w['wave1_original_drop']['REPLAYED_SHIFT_ONLY']} | {w['wave1_original_drop']['REPLAYED_ZERO_REPLACED']} | {w['wave1_original_drop']['REPLAYED_NEARMISS']} | 394 *(Table 2a)* | 356/394 (90.4%) | 380/394 (96.4%) |",
        f"| **Wave 2: Follow-Up 34** | Remaining original sweep (`34` audited) | {w['wave2_followup_34']['active_replayed']} | {w['wave2_followup_34']['REPLAYED_SIG_FLIP']} | {w['wave2_followup_34']['REPLAYED_SHIFT_ONLY']} | {w['wave2_followup_34']['REPLAYED_ZERO_REPLACED']} | {w['wave2_followup_34']['REPLAYED_NEARMISS']} | 922 *(79 bio)* | 849/922 (92.1%) | 856/922 (92.8%) |",
        f"| **Wave 3: `census_447`** | Unscreened 2025–2026 (`417` papers) | {w['wave3_census_447_417_papers']['active_replayed']} | {w['wave3_census_447_417_papers']['REPLAYED_SIG_FLIP']} | {w['wave3_census_447_417_papers']['REPLAYED_SHIFT_ONLY']} | {w['wave3_census_447_417_papers']['REPLAYED_ZERO_REPLACED']} | {w['wave3_census_447_417_papers']['REPLAYED_NEARMISS']} | {w['wave3_census_447_417_papers']['comparators_primary_24_papers']['n_flips']:,} | {w['wave3_census_447_417_papers']['comparators_primary_24_papers']['voom_fixed']:,}/{w['wave3_census_447_417_papers']['comparators_primary_24_papers']['n_flips']:,} ({100*w['wave3_census_447_417_papers']['comparators_primary_24_papers']['voom_fixed']/w['wave3_census_447_417_papers']['comparators_primary_24_papers']['n_flips']:.2f}%) | {w['wave3_census_447_417_papers']['comparators_primary_24_papers']['wilcox_fixed']:,}/{w['wave3_census_447_417_papers']['comparators_primary_24_papers']['n_flips']:,} ({100*w['wave3_census_447_417_papers']['comparators_primary_24_papers']['wilcox_fixed']/w['wave3_census_447_417_papers']['comparators_primary_24_papers']['n_flips']:.2f}%) |",
        f"| **Wave 4: `census_3yr`** | Untouched 3-yr PMC (`749` papers) | {w['wave4_census_3yr_749_papers']['active_replayed']} | {w['wave4_census_3yr_749_papers']['REPLAYED_SIG_FLIP']} | {w['wave4_census_3yr_749_papers']['REPLAYED_SHIFT_ONLY']} | {w['wave4_census_3yr_749_papers']['REPLAYED_ZERO_REPLACED']} | {w['wave4_census_3yr_749_papers']['REPLAYED_NEARMISS']} | {w['wave4_census_3yr_749_papers']['comparators_primary_per_paper']['n_flips']:,} | {w['wave4_census_3yr_749_papers']['comparators_primary_per_paper']['voom_fixed']:,}/{w['wave4_census_3yr_749_papers']['comparators_primary_per_paper']['n_flips']:,} ({100*w['wave4_census_3yr_749_papers']['comparators_primary_per_paper']['voom_fixed']/w['wave4_census_3yr_749_papers']['comparators_primary_per_paper']['n_flips']:.2f}%) | {w['wave4_census_3yr_749_papers']['comparators_primary_per_paper']['wilcox_fixed']:,}/{w['wave4_census_3yr_749_papers']['comparators_primary_per_paper']['n_flips']:,} ({100*w['wave4_census_3yr_749_papers']['comparators_primary_per_paper']['wilcox_fixed']/w['wave4_census_3yr_749_papers']['comparators_primary_per_paper']['n_flips']:.2f}%) |",
        f"| **Wave 5: `census_alltime`** | Untouched all-time PMC (`811` papers) | {w['wave5_census_alltime_811_papers']['active_replayed']} | {w['wave5_census_alltime_811_papers']['REPLAYED_SIG_FLIP']} | {w['wave5_census_alltime_811_papers']['REPLAYED_SHIFT_ONLY']} | {w['wave5_census_alltime_811_papers']['REPLAYED_ZERO_REPLACED']} | {w['wave5_census_alltime_811_papers']['REPLAYED_NEARMISS']} | {cmp_p['total_sig_flips']:,} | {cmp_p['limma_voom_fixed_agrees']:,}/{cmp_p['limma_voom_total']:,} ({cmp_p['limma_voom_pct']:.2f}%) | {cmp_p['wilcoxon_auc_fixed_agrees']:,}/{cmp_p['wilcoxon_auc_total']:,} ({cmp_p['wilcoxon_auc_pct']:.2f}%) |",
        f"| **Exhaustive Unbiased Census (`W3 + W4 + W5`)** | **`1,977` consecutive OA PMC papers** | **{ex['active_replayed']}** | **{ex['REPLAYED_SIG_FLIP']} ({ex['sig_flip_rate_pct']:.2f}%)** | **{ex['REPLAYED_SHIFT_ONLY']}** | **{ex['REPLAYED_ZERO_REPLACED']}** | **{ex['REPLAYED_NEARMISS']}** | **{ex['comparators_primary_per_paper']['total_sig_flips']:,}** | **{ex['comparators_primary_per_paper']['limma_voom_fixed']:,}/{ex['comparators_primary_per_paper']['total_sig_flips']:,} ({ex['comparators_primary_per_paper']['limma_voom_pct']:.2f}%)** | **{ex['comparators_primary_per_paper']['wilcoxon_auc_fixed']:,}/{ex['comparators_primary_per_paper']['total_sig_flips']:,} ({ex['comparators_primary_per_paper']['wilcoxon_auc_pct']:.2f}%)** |",
        f"| **GRAND TOTAL (All 5 Waves)** | **`{q['total_screened_across_all_5_waves_unique_pmcids']:,}` unique PMC papers (`100%` of all-time `2,156` query)** | **{gt['total_active_apeglm_normal_replayed_live']}** | **{gt['REPLAYED_SIG_FLIP']} ({gt['sig_flip_rate_pct']:.2f}%)** | **{gt['REPLAYED_SHIFT_ONLY']}** | **{gt['REPLAYED_ZERO_REPLACED']}** | **{gt['REPLAYED_NEARMISS_SAVED_BY_UNSHRUNK']}** | **{gt['pooled_comparators_primary_per_paper_across_5_waves']['total_sig_flips']:,}** | **{gt['pooled_comparators_primary_per_paper_across_5_waves']['limma_voom_fixed']:,}/{gt['pooled_comparators_primary_per_paper_across_5_waves']['total_sig_flips']:,} ({gt['pooled_comparators_primary_per_paper_across_5_waves']['limma_voom_pct']:.2f}%)** | **{gt['pooled_comparators_primary_per_paper_across_5_waves']['wilcoxon_auc_fixed']:,}/{gt['pooled_comparators_primary_per_paper_across_5_waves']['total_sig_flips']:,} ({gt['pooled_comparators_primary_per_paper_across_5_waves']['wilcoxon_auc_pct']:.2f}%)** |",
        "",
        f"**Headline 5-Wave ALL-TIME Totals:** Across **`{gt['total_active_apeglm_normal_replayed_live']}`** live-replayed active `apeglm`/`normal` studies spanning `2017–2026`, **`{gt['altered_by_bug_count']} / {gt['total_active_apeglm_normal_replayed_live']}` (`{gt['altered_by_bug_pct']:.2f}%`)** were altered by Cook's-replacement split-brain (`{gt['REPLAYED_SIG_FLIP']}` with `padj < 0.05` sign reversals [`{gt['sig_flip_rate_pct']:.2f}%`], `{gt['REPLAYED_SHIFT_ONLY']}` shift/cutoff-only, `{gt['REPLAYED_ZERO_REPLACED']}` genuine clean nulls), plus `{gt['REPLAYED_NEARMISS_SAVED_BY_UNSHRUNK']}` near-misses (Saved-by-Unshrunk exports or explicit `ashr`/non-default protection). Across **`{gt['pooled_comparators_primary_per_paper_across_5_waves']['total_sig_flips']:,}`** pooled primary `padj < 0.05` sign flips (strictly 1 primary contrast/paper across W3–W5 [`{ex['comparators_primary_per_paper']['total_sig_flips']:,}` flips], plus W1 [`394` flips, incl. multi-cohort `PMC13759453` & 6-contrast `PMC11613732`] and W2 [`922` flips, incl. 9-contrast `PMC12089695` `mirrorCheck` benchmark]), **`limma-voom`** agreed with replacement-consistent **`✅`** on **`{gt['pooled_comparators_primary_per_paper_across_5_waves']['limma_voom_fixed']:,}/{gt['pooled_comparators_primary_per_paper_across_5_waves']['total_sig_flips']:,}` (`{gt['pooled_comparators_primary_per_paper_across_5_waves']['limma_voom_pct']:.2f}%`)** and **`Wilcoxon AUC`** agreed with **`✅`** on **`{gt['pooled_comparators_primary_per_paper_across_5_waves']['wilcoxon_auc_fixed']:,}/{gt['pooled_comparators_primary_per_paper_across_5_waves']['total_sig_flips']:,}` (`{gt['pooled_comparators_primary_per_paper_across_5_waves']['wilcoxon_auc_pct']:.2f}%`)**; pooling all primary contrasts across the 5 waves (**`{gt['pooled_comparators_all_primary_contrasts_across_5_waves']['total_sig_flips']:,}`** flips), **`limma-voom`** agreed with **`✅`** on **`{gt['pooled_comparators_all_primary_contrasts_across_5_waves']['limma_voom_fixed']:,}/{gt['pooled_comparators_all_primary_contrasts_across_5_waves']['total_sig_flips']:,}` (`{gt['pooled_comparators_all_primary_contrasts_across_5_waves']['limma_voom_pct']:.2f}%`)** and **`Wilcoxon AUC`** on **`{gt['pooled_comparators_all_primary_contrasts_across_5_waves']['wilcoxon_auc_fixed']:,}/{gt['pooled_comparators_all_primary_contrasts_across_5_waves']['total_sig_flips']:,}` (`{gt['pooled_comparators_all_primary_contrasts_across_5_waves']['wilcoxon_auc_pct']:.2f}%`)**.",
        "",
        "---",
        "",
        f"## 3. All `{len(sf_rows)}` Verified Wave 5 (`census_alltime`) `REPLAYED_SIG_FLIP` Papers",
        "",
        "| # | PMCID | Batch | Journal (Date) | Shrinkage | Primary Contrast | Tested | Replaced | `padj<0.05` Flips (`❌→✅`) | `sig |Δ|>=1` | `max|Δ|_sig` | `voom` `✅` | `AUC` `✅` |",
        "|---:|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for i, x in enumerate(sf_rows, 1):
        jstr = f"{x['journal']} ({(x['pub_date'] or '')[:7]})"
        pc = x["primary_contrast"]
        if len(pc) > 48:
            pc = pc[:45] + "..."
        lines.append(
            f"| {i} | **{x['pmcid']}** | `{x['batch']}` | {jstr} | `{x['shrinkage_type']}` | `{pc}` | "
            f"{x['n_genes_tested']:,} | {x['n_replaced']:,} | **{x['n_sig_flips']:,}** | {x['n_sig_delta_ge_1']:,} | "
            f"{x['max_abs_delta_sig']:.3f} | {x['voom_fixed']}/{x['voom_total']} | {x['wilcox_fixed']}/{x['wilcox_total']} |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 4. Other Live-Replayed Wave 5 Papers (`REPLAYED_SHIFT_ONLY`, `REPLAYED_ZERO_REPLACED`, `REPLAYED_NEARMISS`)",
        "",
        "| PMCID | Batch | Classification | Journal (Date) | Shrinkage | Design / Notes |",
        "|---|---|---|---|---|---|",
    ])
    for row in other_replayed:
        jstr = f"{row['journal']} ({(row['pub_date'] or '')[:7]})"
        note = sanitize_text(str(row.get("design_formula") or row.get("reason") or ""))
        if len(note) > 95:
            note = note[:92] + "..."
        lines.append(
            f"| **{row['pmcid']}** | `{row['batch']}` | `{row['final_status']}` | {jstr} | `{row.get('shrinkage_type')}` | {note} |"
        )

    lines.extend([
        "",
        "---",
        "",
        "## 5. Saved Master Artifacts",
        f"- Wave 5 (`census_alltime`) 811-paper master ledger: `{C5}/census_alltime_master_ledger.json`",
        f"- 5-Wave ALL-TIME 2,156/2,156 Grand Census Rollup: `{C5}/ALLTIME_GRAND_CENSUS_ROLLUP.json`",
        f"- Wave 5 + 5-Wave Final Report: `{C5}/CENSUS_ALLTIME_FINAL_REPORT.md`",
        f"- Huge Misses & Flagship Showcase Shortlist: `{C5}/HUGE_MISSES_SHORTLIST.md`",
        f"- Compiler script: `{C5}/compile_census_alltime.py`",
        "",
    ])
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--allow-partial", action="store_true", help="Allow unfinished replay batches for pre-staging dry-run")
    args = ap.parse_args()

    snapshot = json.load(open(f"{C5}/alltime_pmc_query_snapshot.json"))
    untouched = json.load(open(f"{C5}/untouched_alltime_ids.json"))
    parsed_list = json.load(open(f"{C5}/parsed_alltime.json"))
    manifest = json.load(open(f"{C5}/phase3_batches_manifest.json"))

    parsed_map = {x["pmcid"]: x for x in parsed_list}
    man_ids = set(untouched["pmcids"])
    assert len(snapshot["pmcids"]) == 2156 and snapshot["count"] == 2156
    assert len(man_ids) == 811 and len(parsed_map) == 811 and man_ids == set(parsed_map.keys())
    assert untouched["already_covered_in_alltime_count"] + untouched["untouched_count"] == 2156

    # Verify manifest: exact 22 batches, 187 unique PMCIDs
    manifest_ids = {}
    for bcode, binfo in manifest.items():
        for pid in binfo["pmcids"]:
            assert pid not in manifest_ids, f"Duplicate PMCID {pid} in phase3_batches_manifest.json"
            assert pid in man_ids, f"Manifest PMCID {pid} not in untouched_alltime_ids.json"
            manifest_ids[pid] = bcode
    assert len(manifest) == 22 and len(manifest_ids) == 187

    # Load triage_results_01..10.json (741 survivors; dict with "papers" key or list)
    triage_map = {}
    for shard in range(1, 11):
        fp = f"{C5}/triage_results_{shard:02d}.json"
        td = json.load(open(fp))
        items = td["papers"] if isinstance(td, dict) else td
        for item in items:
            pid = item["pmcid"]
            assert pid not in triage_map, f"Duplicate in triage: {pid}"
            triage_map[pid] = {"shard": shard, "source_file": os.path.basename(fp), **item}
    assert len(triage_map) == 741

    # Load non_survivor_audit_alltime.json (26 ASHR_ONLY_CHECK + 44 NO_BODY_XML = 70)
    nsa = json.load(open(f"{C5}/non_survivor_audit_alltime.json"))
    nsa_map = {}
    for bucket_key, bucket_label in [
        ("ashr_only_check_papers", "ASHR_ONLY_CHECK"),
        ("no_body_xml_papers", "NO_BODY_XML"),
    ]:
        for item in nsa[bucket_key]:
            pid = item["pmcid"]
            assert pid not in nsa_map, f"Duplicate in non_survivor_audit_alltime: {pid}"
            nsa_map[pid] = {"non_survivor_bucket": bucket_label, **item}
    assert len(nsa_map) == 70
    assert set(triage_map.keys()).isdisjoint(set(nsa_map.keys()))
    assert (set(triage_map.keys()) | set(nsa_map.keys())) == man_ids

    # Check triage candidates == manifest_ids (187 = 76 GOLD + 111 SILVER)
    cand_ids = {pid for pid, x in triage_map.items() if x["tier"] != "REJECTED"}
    assert cand_ids == set(manifest_ids.keys()), (
        f"Triage candidates ({len(cand_ids)}) != manifest ({len(manifest_ids)})"
    )

    # Load all replay_alltime_A01..A22.json batch files (exclude any per-paper replay_PMC*.json)
    replay_files = sorted(glob.glob(f"{C5}/results/replay_alltime_A*.json"))
    replay_map = {}
    batch_manifest = []
    for rf in replay_files:
        bn = os.path.basename(rf)
        d = sanitize_text(json.load(open(rf)))
        if isinstance(d, list):
            papers = d
            batch_name = bn.replace(".json", "")
        else:
            papers = d.get("papers") or d.get("results") or []
            if isinstance(papers, dict):
                papers = [{"pmcid": k, **v} for k, v in papers.items()]
            batch_name = d.get("batch") or d.get("batch_id") or bn.replace(".json", "")
        batch_cls = Counter()
        for p in papers:
            pid = p.get("pmcid") or p.get("PMCID") or p.get("pmc_id")
            cls = p.get("classification") or p.get("status")
            assert pid, f"Missing pmcid in {bn}"
            assert cls in VALID_CLASSIFICATIONS, f"Invalid classification '{cls}' for {pid} in {bn}"
            assert pid not in replay_map, f"Duplicate PMCID across replay_alltime files: {pid} in {bn}"
            assert pid in man_ids, f"Unknown PMCID {pid} in {bn}"
            m_bn = re.search(r"(A\d\d)", bn)
            if m_bn and pid in manifest_ids:
                assert manifest_ids[pid] == m_bn.group(1), f"Batch mismatch for {pid}: in {bn} but manifest assigns {manifest_ids[pid]}"
            replay_map[pid] = {
                "batch": batch_name,
                "source_file": bn,
                "classification": cls,
                "record": p,
            }
            batch_cls[cls] += 1
        batch_manifest.append({
            "file": bn,
            "batch": batch_name,
            "n_papers": len(papers),
            "counts": dict(batch_cls),
        })

    pending_cands = sorted(cand_ids - set(replay_map.keys()))
    if pending_cands and not args.allow_partial:
        raise RuntimeError(f"Missing {len(pending_cands)} unreplayed candidates (of 187): {pending_cands[:15]}...")

    # Build unified 811-paper Wave 5 ledger
    ledger = []
    final_status_counts = Counter()
    replay_status_counts = Counter()
    triage_rejected_counts = Counter()
    non_survivor_final_counts = Counter()
    ashr_crosses_counts = Counter()
    pub_year_counts = Counter()
    sig_flip_table = []
    other_replayed = []

    for pid in untouched["pmcids"]:
        pinfo = parsed_map[pid]
        pyear = str(pinfo.get("pub_date") or "")[:4] or "unknown"
        pub_year_counts[pyear] += 1
        entry = {
            "pmcid": pid,
            "pmid": pinfo.get("pmid"),
            "doi": pinfo.get("doi"),
            "title": pinfo.get("title"),
            "journal": pinfo.get("journal"),
            "pub_date": pinfo.get("pub_date"),
            "pub_year": pyear,
            "parsed_bucket": pinfo.get("bucket"),
            "batch_xml": pinfo.get("batch_xml"),
        }

        if pid in replay_map:
            rp = replay_map[pid]
            rec = rp["record"]
            cls = rp["classification"]
            entry["resolution_stage"] = "DEEP_AUDIT_OR_REPLAY"
            entry["source_file"] = rp["source_file"]
            entry["batch"] = rp["batch"]
            if pid in triage_map:
                orig_tier = triage_map[pid]["tier"]
                entry["triage_tier"] = "RESCUED_FROM_TRIAGE_REJECTED" if orig_tier == "REJECTED" else orig_tier
            else:
                entry["triage_tier"] = "RESCUED_NON_SURVIVOR"
            entry["final_status"] = cls
            entry["shrinkage_type"] = rec.get("shrinkage_type")
            entry["crosses_n_ge_7"] = rec.get("crosses_n_ge_7")
            entry["design_formula"] = rec.get("design_formula") or rec.get("design")
            entry["replay_script"] = rec.get("replay_script") or rec.get("script_path") or rec.get("script")
            if cls == "IMMUNE_CONFIRMED":
                entry["reason"] = first_reason(
                    rec, ("immunity_reason", "immune_reason", "reason", "verification_evidence", "evidence", "notes")
                )
            elif cls == "BLOCKED_DATA":
                entry["reason"] = first_reason(
                    rec,
                    (
                        "block_reason", "blocked_reason", "blocking_reason", "blocked_evidence",
                        "reason", "immunity_reason", "evidence", "verification_evidence", "notes",
                    ),
                )
            elif cls == "REPLAYED_NEARMISS":
                entry["reason"] = first_reason(
                    rec, ("nearmiss_reason", "nearmiss_mechanism", "nearmiss_subtype", "reason", "verification_evidence", "evidence", "notes")
                )
            elif cls == "DUPLICATE_PREPRINT":
                entry["reason"] = first_reason(
                    rec, ("duplicate_of", "duplicate_of_pmcid", "reason", "notes", "verification_evidence")
                )
            elif cls == "REPLAYED_SIG_FLIP":
                sf = extract_sig_flip_metrics(pid, rec)
                entry["sig_flip_summary"] = sf
                sig_flip_table.append({
                    "pmcid": pid,
                    "batch": rp["batch"],
                    "journal": pinfo.get("journal"),
                    "pub_date": pinfo.get("pub_date"),
                    "title": pinfo.get("title"),
                    "shrinkage_type": rec.get("shrinkage_type"),
                    "replay_script": entry["replay_script"],
                    **sf,
                })
            if cls in ("REPLAYED_SHIFT_ONLY", "REPLAYED_ZERO_REPLACED", "REPLAYED_NEARMISS"):
                other_replayed.append(entry)
            replay_status_counts[cls] += 1
            final_status_counts[cls] += 1

        elif pid in triage_map:
            tr = triage_map[pid]
            if tr["tier"] == "REJECTED":
                rr = tr.get("reject_reason")
                entry["resolution_stage"] = "TRIAGE_REJECTED"
                entry["source_file"] = tr["source_file"]
                entry["batch"] = f"triage_shard_{tr['shard']:02d}"
                entry["triage_tier"] = "REJECTED"
                entry["reject_reason"] = rr
                entry["shrinkage_type"] = tr.get("shrinkage_type")
                entry["crosses_n_ge_7"] = tr.get("crosses_n_ge_7")
                entry["design_formula"] = tr.get("design_summary")
                entry["notes"] = tr.get("notes")
                if rr in ("n<7", "paired_only", "continuous_cov", "ashr_only", "no_lfcshrink", "review_or_tool"):
                    fstat = f"TRIAGE_IMMUNE_OR_INELIGIBLE:{rr}"
                elif rr in ("no_open_data", "controlled_access", "fastq_only"):
                    fstat = f"TRIAGE_BLOCKED_DATA:{rr}"
                else:
                    fstat = f"TRIAGE_REJECTED:{rr}"
                entry["final_status"] = fstat
                triage_rejected_counts[rr] += 1
                final_status_counts[fstat] += 1
            else:
                entry["resolution_stage"] = "PENDING_REPLAY"
                entry["source_file"] = tr["source_file"]
                entry["batch"] = manifest_ids.get(pid, f"triage_shard_{tr['shard']:02d}")
                entry["triage_tier"] = tr["tier"]
                entry["final_status"] = "PENDING_REPLAY"
                final_status_counts["PENDING_REPLAY"] += 1

        else:
            ns = nsa_map[pid]
            bkt = ns["non_survivor_bucket"]
            entry["resolution_stage"] = "NON_SURVIVOR_AUDIT"
            entry["source_file"] = "non_survivor_audit_alltime.json"
            entry["batch"] = "non_survivor_audit_alltime"
            entry["triage_tier"] = bkt
            if bkt == "ASHR_ONLY_CHECK":
                fstat = "NON_SURVIVOR_ASHR_ONLY_IMMUNE"
                cn7 = ns.get("crosses_n_ge_7") if "crosses_n_ge_7" in ns else ns.get("crosses_n_ge_7_design_cell")
                entry["crosses_n_ge_7"] = cn7
                ashr_crosses_counts[str(cn7).lower()] += 1
                entry["shrinkage_type"] = "ashr"
                entry["notes"] = ns.get("design_notes")
            else:
                fstat = "NON_SURVIVOR_NO_BODY_XML"
                entry["notes"] = ns.get("missing_body_reason")
                entry["abstract_sample_size_clue"] = ns.get("abstract_sample_size_clue")
            entry["final_status"] = fstat
            non_survivor_final_counts[fstat] += 1
            final_status_counts[fstat] += 1

        ledger.append(entry)

    # Strict 811/811 assertions
    ledger_ids = [x["pmcid"] for x in ledger]
    assert len(ledger_ids) == 811 and len(set(ledger_ids)) == 811 and set(ledger_ids) == man_ids
    assert sum(final_status_counts.values()) == 811
    ashr_nulls = [x["pmcid"] for x in ledger if x["final_status"] == "NON_SURVIVOR_ASHR_ONLY_IMMUNE" and x.get("crosses_n_ge_7") is None]
    assert len(ashr_nulls) == 0, f"Null crosses_n_ge_7 on ASHR_ONLY_CHECK: {ashr_nulls}"
    if not args.allow_partial:
        assert len(replay_files) == 22, f"Expected 22 replay_alltime_A*.json batches, found {len(replay_files)}"
        assert len(pending_cands) == 0
        null_reasons = [
            x["pmcid"] for x in ledger
            if x["final_status"] in ("IMMUNE_CONFIRMED", "BLOCKED_DATA", "REPLAYED_NEARMISS", "DUPLICATE_PREPRINT")
            and not x.get("reason")
        ]
        assert len(null_reasons) == 0, f"Null reason on deep-audited rows: {null_reasons}"

    sig_flip_table.sort(key=lambda x: (-x["n_sig_flips"], x["pmcid"]))
    other_replayed.sort(key=lambda x: (x["final_status"], x["pmcid"]))

    prim_sig_flips = sum(x["n_sig_flips"] for x in sig_flip_table)
    prim_sig_d1 = sum(x["n_sig_delta_ge_1"] for x in sig_flip_table)
    prim_voom_fix = sum(x["voom_fixed"] for x in sig_flip_table)
    prim_voom_tot = sum(x["voom_total"] for x in sig_flip_table)
    prim_wilc_fix = sum(x["wilcox_fixed"] for x in sig_flip_table)
    prim_wilc_tot = sum(x["wilcox_total"] for x in sig_flip_table)
    prim_max_d = max((x["max_abs_delta_sig"] for x in sig_flip_table), default=0.0)

    pool_contrasts = sum(x["pooled_multi_contrast"]["n_contrasts"] for x in sig_flip_table)
    pool_sig_flips = sum(x["pooled_multi_contrast"]["sum_sig_flips"] for x in sig_flip_table)
    pool_sig_d1 = sum(x["pooled_multi_contrast"]["sum_sig_delta_ge_1"] for x in sig_flip_table)
    pool_voom_fix = sum(x["pooled_multi_contrast"]["voom_fixed"] for x in sig_flip_table)
    pool_wilc_fix = sum(x["pooled_multi_contrast"]["wilcox_fixed"] for x in sig_flip_table)
    pool_max_d = max((x["pooled_multi_contrast"]["max_abs_delta_sig"] for x in sig_flip_table), default=0.0)

    n_active_replayed = (
        replay_status_counts["REPLAYED_SIG_FLIP"]
        + replay_status_counts["REPLAYED_SHIFT_ONLY"]
        + replay_status_counts["REPLAYED_ZERO_REPLACED"]
    )
    n_replayed_incl_nm = n_active_replayed + replay_status_counts["REPLAYED_NEARMISS"]

    n_triage_immune = sum(
        triage_rejected_counts[k]
        for k in ("n<7", "paired_only", "continuous_cov", "ashr_only", "no_lfcshrink", "review_or_tool")
    )
    n_triage_blocked = sum(
        triage_rejected_counts[k]
        for k in ("no_open_data", "controlled_access", "fastq_only")
    )
    n_non_surv_ashr = non_survivor_final_counts["NON_SURVIVOR_ASHR_ONLY_IMMUNE"]
    n_non_surv_nobody = non_survivor_final_counts["NON_SURVIVOR_NO_BODY_XML"]

    c5_master = {
        "census_metadata": {
            "compiled_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "is_partial_dry_run": bool(pending_cands),
            "pmc_query": untouched["query"],
            "pmc_query_snapshot_utc": untouched["timestamp_utc"],
            "total_alltime_pmc_articles": untouched["total_alltime_count"],
            "already_covered_in_alltime_waves_1_to_4": untouched["already_covered_in_alltime_count"],
            "untouched_alltime_delta": untouched["untouched_count"],
            "total_papers": 811,
            "r_environment": "DESeq2 1.46.0 / apeglm 1.28.0 / limma 3.62.1",
            "sign_convention": "❌ = buggy default lfcShrink(type='apeglm'|'normal'); ✅ = replacement-consistent counts(dds_rep) <- counts(dds, replaced = TRUE)",
            "n_replay_batches_loaded": len(replay_files),
            "replay_batch_manifest": batch_manifest,
        },
        "summary_counts": {
            "total_papers": 811,
            "partition_check": {
                "deep_audit_or_replay": sum(replay_status_counts.values()),
                "pending_replay": final_status_counts.get("PENDING_REPLAY", 0),
                "triage_rejected_10_shards": sum(triage_rejected_counts.values()),
                "non_survivor_audit_remaining": sum(non_survivor_final_counts.values()),
                "sum": sum(final_status_counts.values()),
            },
            "deep_audit_or_replay_breakdown": {
                "REPLAYED_SIG_FLIP": replay_status_counts["REPLAYED_SIG_FLIP"],
                "REPLAYED_SHIFT_ONLY": replay_status_counts["REPLAYED_SHIFT_ONLY"],
                "REPLAYED_ZERO_REPLACED": replay_status_counts["REPLAYED_ZERO_REPLACED"],
                "REPLAYED_NEARMISS": replay_status_counts["REPLAYED_NEARMISS"],
                "IMMUNE_CONFIRMED": replay_status_counts["IMMUNE_CONFIRMED"],
                "BLOCKED_DATA": replay_status_counts["BLOCKED_DATA"],
                "DUPLICATE_PREPRINT": replay_status_counts["DUPLICATE_PREPRINT"],
                "total_replayed_live_active_apeglm_normal": n_active_replayed,
                "total_replayed_including_nearmiss": n_replayed_incl_nm,
            },
            "triage_rejected_breakdown": dict(triage_rejected_counts.most_common()),
            "non_survivor_remaining_breakdown": dict(non_survivor_final_counts),
            "non_survivor_ashr_crosses_n_ge_7_counts": dict(ashr_crosses_counts),
            "pub_year_breakdown": dict(sorted(pub_year_counts.items())),
            "census_wide_rollup": {
                "REPLAYED_SIG_FLIP": replay_status_counts["REPLAYED_SIG_FLIP"],
                "REPLAYED_SHIFT_ONLY": replay_status_counts["REPLAYED_SHIFT_ONLY"],
                "REPLAYED_ZERO_REPLACED": replay_status_counts["REPLAYED_ZERO_REPLACED"],
                "REPLAYED_NEARMISS": replay_status_counts["REPLAYED_NEARMISS"],
                "IMMUNE_OR_INELIGIBLE_TOTAL": replay_status_counts["IMMUNE_CONFIRMED"] + n_triage_immune + n_non_surv_ashr,
                "IMMUNE_CONFIRMED_DEEP_AUDIT": replay_status_counts["IMMUNE_CONFIRMED"],
                "IMMUNE_OR_INELIGIBLE_TRIAGE": n_triage_immune,
                "IMMUNE_OR_INELIGIBLE_NON_SURVIVOR_AUDIT": n_non_surv_ashr,
                "BLOCKED_DATA_TOTAL": replay_status_counts["BLOCKED_DATA"] + n_triage_blocked,
                "BLOCKED_DATA_DEEP_AUDIT": replay_status_counts["BLOCKED_DATA"],
                "BLOCKED_DATA_TRIAGE": n_triage_blocked,
                "DUPLICATE_PREPRINT": replay_status_counts["DUPLICATE_PREPRINT"],
                "NO_BODY_XML": n_non_surv_nobody,
            },
        },
        "replayed_sig_flip_comparator_summary": {
            "n_sig_flip_papers": len(sig_flip_table),
            "sig_flip_rate_among_active_replayed": {
                "numerator": replay_status_counts["REPLAYED_SIG_FLIP"],
                "denominator": n_active_replayed,
                "pct": round(100.0 * replay_status_counts["REPLAYED_SIG_FLIP"] / max(1, n_active_replayed), 2),
            },
            "sig_flip_rate_including_nearmiss": {
                "numerator": replay_status_counts["REPLAYED_SIG_FLIP"],
                "denominator": n_replayed_incl_nm,
                "pct": round(100.0 * replay_status_counts["REPLAYED_SIG_FLIP"] / max(1, n_replayed_incl_nm), 2),
            },
            "primary_contrast_per_paper_pooled": {
                "n_papers": len(sig_flip_table),
                "total_sig_flips": prim_sig_flips,
                "total_sig_delta_ge_1": prim_sig_d1,
                "max_abs_delta_sig": round(prim_max_d, 6),
                "limma_voom_fixed_agrees": prim_voom_fix,
                "limma_voom_total": prim_voom_tot,
                "limma_voom_pct": round(100.0 * prim_voom_fix / max(1, prim_voom_tot), 2),
                "wilcoxon_auc_fixed_agrees": prim_wilc_fix,
                "wilcoxon_auc_total": prim_wilc_tot,
                "wilcoxon_auc_pct": round(100.0 * prim_wilc_fix / max(1, prim_wilc_tot), 2),
                "papers_with_100pct_voom_fixed": sum(1 for x in sig_flip_table if x["voom_fixed"] == x["voom_total"]),
                "papers_with_100pct_wilcox_fixed": sum(1 for x in sig_flip_table if x["wilcox_fixed"] == x["wilcox_total"]),
                "papers_with_majority_voom_fixed": sum(1 for x in sig_flip_table if x["voom_fixed"] > x["voom_total"] / 2.0),
                "papers_with_majority_wilcox_fixed": sum(1 for x in sig_flip_table if x["wilcox_fixed"] > x["wilcox_total"] / 2.0),
            },
            "all_primary_contrasts_pooled": {
                "n_papers": len(sig_flip_table),
                "n_contrasts": pool_contrasts,
                "total_sig_flips": pool_sig_flips,
                "total_sig_delta_ge_1": pool_sig_d1,
                "max_abs_delta_sig": round(pool_max_d, 6),
                "limma_voom_fixed_agrees": pool_voom_fix,
                "limma_voom_total": pool_sig_flips,
                "limma_voom_pct": round(100.0 * pool_voom_fix / max(1, pool_sig_flips), 2),
                "wilcoxon_auc_fixed_agrees": pool_wilc_fix,
                "wilcoxon_auc_total": pool_sig_flips,
                "wilcoxon_auc_pct": round(100.0 * pool_wilc_fix / max(1, pool_sig_flips), 2),
            },
            "per_paper_table": sig_flip_table,
        },
        "papers": ledger,
    }

    # --- 5-WAVE ALL-TIME GRAND ROLLUP (W1 + W2 + W3 + W4 + W5) ---
    c4_master = json.load(open(f"{C4}/census_417_master_ledger.json"))
    c3_master = json.load(open(f"{C3}/census_3yr_master_ledger.json"))
    c3_rollup = json.load(open(f"{C3}/GRAND_CENSUS_ROLLUP.json"))
    fu_master = json.load(open(f"{FU}/followup_master_ledger.json"))

    # Strict 5-wave pairwise disjointness check
    w1_ids = {
        "PMC8390461", "PMC11186631", "PMC11994452", "PMC12749967", "PMC13759453",
        "PMC13526953", "PMC12357944", "PMC12852738", "PMC12650030", "PMC11613732",
        "PMC12204788", "PMC12783092", "PMC11882983", "PMC11541677", "PMC12584950",
        "PMC12510738", "PMC13140028",
    }
    fu_ids = set(fu_master["papers"].keys())
    c4_ids = {x["pmcid"] for x in c4_master["papers"]}
    c3_ids = {x["pmcid"] for x in c3_master["papers"]}
    c5_ids = set(ledger_ids)

    wave_sets = [("W1", w1_ids), ("W2", fu_ids), ("W3_census447", c4_ids), ("W4_census3yr", c3_ids), ("W5_census_alltime", c5_ids)]
    for i in range(len(wave_sets)):
        for j in range(i + 1, len(wave_sets)):
            na, sa = wave_sets[i]
            nb, sb = wave_sets[j]
            assert sa.isdisjoint(sb), f"Cross-wave overlap {na} vs {nb}: {sa & sb}"

    # Strict cross-wave DOI & PMID dedup guard (catches PMID-only Wave 1 entries like Gorelick PMID 33833465 == PMC9304985)
    prev_dois = {"10.1038/s42255-021-00378-8": ("W1", "PMID33833465")}
    prev_pmids = {"33833465": ("W1", "PMID33833465")}
    for wlabel, wlist in [("W3", c4_master["papers"]), ("W4", c3_master["papers"])]:
        for x in wlist:
            if x.get("doi"):
                prev_dois[str(x["doi"]).lower().strip()] = (wlabel, x.get("pmcid"))
            if x.get("pmid"):
                prev_pmids[str(x["pmid"]).strip()] = (wlabel, x.get("pmcid"))
    for pid, raw_x in fu_master["papers"].items():
        if isinstance(raw_x, dict):
            x = raw_x.get("data") if isinstance(raw_x.get("data"), dict) else raw_x
            if x.get("doi"):
                prev_dois[str(x["doi"]).lower().strip()] = ("W2", pid)
            if x.get("pmid"):
                prev_pmids[str(x["pmid"]).strip()] = ("W2", pid)
    cross_wave_doi_pmid_dups = []
    for x in ledger:
        doi = str(x.get("doi") or "").lower().strip()
        pmid = str(x.get("pmid") or "").strip()
        hit = prev_dois.get(doi) if doi in prev_dois else (prev_pmids.get(pmid) if pmid in prev_pmids else None)
        if hit:
            assert x["final_status"] == "DUPLICATE_PREPRINT", (
                f"Unflagged cross-wave DOI/PMID duplicate: {x['pmcid']} ({x['final_status']}) matches {hit}"
            )
            cross_wave_doi_pmid_dups.append({"pmcid": x["pmcid"], "matches": list(hit), "status": x["final_status"]})

    w_prev = c3_rollup["by_wave"]
    w1 = w_prev["wave1_original_drop"]
    w2 = w_prev["wave2_followup_34"]
    w3 = w_prev["wave3_census_447_417_papers"]
    w4 = w_prev["wave4_census_3yr_749_papers"]

    w5_wave = {
        "total_papers": 811,
        "active_replayed": n_active_replayed,
        "REPLAYED_SIG_FLIP": replay_status_counts["REPLAYED_SIG_FLIP"],
        "REPLAYED_SHIFT_ONLY": replay_status_counts["REPLAYED_SHIFT_ONLY"],
        "REPLAYED_ZERO_REPLACED": replay_status_counts["REPLAYED_ZERO_REPLACED"],
        "REPLAYED_NEARMISS": replay_status_counts["REPLAYED_NEARMISS"],
        "IMMUNE_CONFIRMED_DEEP": replay_status_counts["IMMUNE_CONFIRMED"],
        "BLOCKED_DATA_DEEP": replay_status_counts["BLOCKED_DATA"],
        "DUPLICATE_PREPRINT": replay_status_counts["DUPLICATE_PREPRINT"],
        "comparators_primary_per_paper": {
            "n_flips": prim_sig_flips,
            "voom_fixed": prim_voom_fix,
            "wilcox_fixed": prim_wilc_fix,
        },
        "comparators_all_primary_contrasts": {
            "n_contrasts": pool_contrasts,
            "n_flips": pool_sig_flips,
            "voom_fixed": pool_voom_fix,
            "wilcox_fixed": pool_wilc_fix,
        },
    }

    # Exhaustive unbiased census combined (W3 + W4 + W5 = 417 + 749 + 811 = 1,977 papers)
    ex_active = w3["active_replayed"] + w4["active_replayed"] + n_active_replayed
    ex_sig_flip = w3["REPLAYED_SIG_FLIP"] + w4["REPLAYED_SIG_FLIP"] + replay_status_counts["REPLAYED_SIG_FLIP"]
    ex_shift = w3["REPLAYED_SHIFT_ONLY"] + w4["REPLAYED_SHIFT_ONLY"] + replay_status_counts["REPLAYED_SHIFT_ONLY"]
    ex_zero = w3["REPLAYED_ZERO_REPLACED"] + w4["REPLAYED_ZERO_REPLACED"] + replay_status_counts["REPLAYED_ZERO_REPLACED"]
    ex_nearmiss = w3["REPLAYED_NEARMISS"] + w4["REPLAYED_NEARMISS"] + replay_status_counts["REPLAYED_NEARMISS"]
    assert ex_sig_flip + ex_shift + ex_zero == ex_active

    ex_voom_fix = w3["comparators_primary_24_papers"]["voom_fixed"] + w4["comparators_primary_per_paper"]["voom_fixed"] + prim_voom_fix
    ex_voom_tot = w3["comparators_primary_24_papers"]["n_flips"] + w4["comparators_primary_per_paper"]["n_flips"] + prim_voom_tot
    ex_wilc_fix = w3["comparators_primary_24_papers"]["wilcox_fixed"] + w4["comparators_primary_per_paper"]["wilcox_fixed"] + prim_wilc_fix
    ex_wilc_tot = w3["comparators_primary_24_papers"]["n_flips"] + w4["comparators_primary_per_paper"]["n_flips"] + prim_wilc_tot

    ex_all_flips = w3["comparators_all_72_contrasts"]["n_flips"] + w4["comparators_all_primary_contrasts"]["n_flips"] + pool_sig_flips
    ex_all_voom = w3["comparators_all_72_contrasts"]["voom_fixed"] + w4["comparators_all_primary_contrasts"]["voom_fixed"] + pool_voom_fix
    ex_all_wilc = w3["comparators_all_72_contrasts"]["wilcox_fixed"] + w4["comparators_all_primary_contrasts"]["wilcox_fixed"] + pool_wilc_fix

    # Grand total all 5 waves
    gt_prev = c3_rollup["grand_total_all_4_waves"]
    grand_active = gt_prev["total_active_apeglm_normal_replayed_live"] + n_active_replayed
    grand_sig_flip = gt_prev["REPLAYED_SIG_FLIP"] + replay_status_counts["REPLAYED_SIG_FLIP"]
    grand_shift = gt_prev["REPLAYED_SHIFT_ONLY"] + replay_status_counts["REPLAYED_SHIFT_ONLY"]
    grand_zero = gt_prev["REPLAYED_ZERO_REPLACED"] + replay_status_counts["REPLAYED_ZERO_REPLACED"]
    grand_altered = grand_sig_flip + grand_shift
    grand_nearmiss = gt_prev["REPLAYED_NEARMISS_SAVED_BY_UNSHRUNK"] + replay_status_counts["REPLAYED_NEARMISS"]
    assert grand_sig_flip + grand_shift + grand_zero == grand_active

    gp4 = gt_prev["pooled_comparators_primary_per_paper_across_4_waves"]
    ga4 = gt_prev["pooled_comparators_all_primary_contrasts_across_4_waves"]

    grand_voom_fix_prim = gp4["limma_voom_fixed"] + prim_voom_fix
    grand_voom_tot_prim = gp4["total_sig_flips"] + prim_voom_tot
    grand_wilc_fix_prim = gp4["wilcoxon_auc_fixed"] + prim_wilc_fix
    grand_wilc_tot_prim = gp4["total_sig_flips"] + prim_wilc_tot

    grand_voom_fix_all = ga4["limma_voom_fixed"] + pool_voom_fix
    grand_voom_tot_all = ga4["total_sig_flips"] + pool_sig_flips
    grand_wilc_fix_all = ga4["wilcoxon_auc_fixed"] + pool_wilc_fix
    grand_wilc_tot_all = ga4["total_sig_flips"] + pool_sig_flips

    grand_rollup = {
        "compiled_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "is_partial_dry_run": bool(pending_cands),
        "cross_wave_overlap_check": {
            "wave1_vs_wave2_vs_census447_vs_census3yr_vs_census_alltime_pmcid_overlap": 0,
            "unflagged_cross_wave_doi_pmid_duplicates": 0,
            "explicitly_excluded_cross_wave_doi_pmid_duplicates": cross_wave_doi_pmid_dups,
            "verified_active_denominators_disjoint": True,
        },
        "full_alltime_pmc_query_coverage": {
            "query": untouched["query"],
            "snapshot_timestamp_utc": untouched["timestamp_utc"],
            "total_alltime_pmc_articles": untouched["total_alltime_count"],
            "already_covered_in_alltime": untouched["already_covered_in_alltime_count"],
            "untouched_alltime_audited_in_census_alltime": untouched["untouched_count"],
            "alltime_coverage_pct": round(
                100.0 * (untouched["already_covered_in_alltime_count"] + untouched["untouched_count"]) / untouched["total_alltime_count"],
                2,
            ),
            "total_screened_across_all_5_waves_unique_pmcids": untouched["already_covered_union_count"] + untouched["untouched_count"],
        },
        "by_wave": {
            "wave1_original_drop": w1,
            "wave2_followup_34": w2,
            "wave3_census_447_417_papers": w3,
            "wave4_census_3yr_749_papers": w4,
            "wave5_census_alltime_811_papers": w5_wave,
        },
        "exhaustive_unbiased_census_combined_1977_papers": {
            "total_papers": 417 + 749 + 811,
            "active_replayed": ex_active,
            "REPLAYED_SIG_FLIP": ex_sig_flip,
            "REPLAYED_SHIFT_ONLY": ex_shift,
            "REPLAYED_ZERO_REPLACED": ex_zero,
            "REPLAYED_NEARMISS": ex_nearmiss,
            "altered_by_bug_count": ex_sig_flip + ex_shift,
            "altered_by_bug_pct": round(100.0 * (ex_sig_flip + ex_shift) / max(1, ex_active), 2),
            "sig_flip_rate_pct": round(100.0 * ex_sig_flip / max(1, ex_active), 2),
            "comparators_primary_per_paper": {
                "n_papers": ex_sig_flip,
                "total_sig_flips": ex_voom_tot,
                "limma_voom_fixed": ex_voom_fix,
                "limma_voom_pct": round(100.0 * ex_voom_fix / max(1, ex_voom_tot), 2),
                "wilcoxon_auc_fixed": ex_wilc_fix,
                "wilcoxon_auc_pct": round(100.0 * ex_wilc_fix / max(1, ex_wilc_tot), 2),
            },
            "comparators_all_primary_contrasts": {
                "total_sig_flips": ex_all_flips,
                "limma_voom_fixed": ex_all_voom,
                "limma_voom_pct": round(100.0 * ex_all_voom / max(1, ex_all_flips), 2),
                "wilcoxon_auc_fixed": ex_all_wilc,
                "wilcoxon_auc_pct": round(100.0 * ex_all_wilc / max(1, ex_all_flips), 2),
            },
        },
        "grand_total_all_5_waves": {
            "total_active_apeglm_normal_replayed_live": grand_active,
            "altered_by_bug_count": grand_altered,
            "altered_by_bug_pct": round(100.0 * grand_altered / max(1, grand_active), 2),
            "REPLAYED_SIG_FLIP": grand_sig_flip,
            "sig_flip_rate_pct": round(100.0 * grand_sig_flip / max(1, grand_active), 2),
            "REPLAYED_SHIFT_ONLY": grand_shift,
            "REPLAYED_ZERO_REPLACED": grand_zero,
            "REPLAYED_NEARMISS_SAVED_BY_UNSHRUNK": grand_nearmiss,
            "pooled_comparators_primary_per_paper_across_5_waves": {
                "total_sig_flips": grand_voom_tot_prim,
                "limma_voom_fixed": grand_voom_fix_prim,
                "limma_voom_pct": round(100.0 * grand_voom_fix_prim / max(1, grand_voom_tot_prim), 2),
                "wilcoxon_auc_fixed": grand_wilc_fix_prim,
                "wilcoxon_auc_pct": round(100.0 * grand_wilc_fix_prim / max(1, grand_wilc_tot_prim), 2),
            },
            "pooled_comparators_all_primary_contrasts_across_5_waves": {
                "total_sig_flips": grand_voom_tot_all,
                "limma_voom_fixed": grand_voom_fix_all,
                "limma_voom_pct": round(100.0 * grand_voom_fix_all / max(1, grand_voom_tot_all), 2),
                "wilcoxon_auc_fixed": grand_wilc_fix_all,
                "wilcoxon_auc_pct": round(100.0 * grand_wilc_fix_all / max(1, grand_wilc_tot_all), 2),
            },
        },
    }

    report_md = build_final_report_md(c5_master, grand_rollup, other_replayed)
    shortlist_md = build_huge_misses_shortlist_md(c5_master, c3_master, c4_master, ledger)

    # Strict publication hygiene check: zero forbidden tool leakage and zero escaped emoji artifacts
    forbidden = "scale" + "nb"
    c5_str = json.dumps(c5_master, indent=2, ensure_ascii=False)
    gr_str = json.dumps(grand_rollup, indent=2, ensure_ascii=False)
    for label, blob in [
        ("census_alltime_master_ledger.json", c5_str),
        ("ALLTIME_GRAND_CENSUS_ROLLUP.json", gr_str),
        ("CENSUS_ALLTIME_FINAL_REPORT.md", report_md),
        ("HUGE_MISSES_SHORTLIST.md", shortlist_md),
    ]:
        assert forbidden not in blob.lower(), f"Publication hygiene failure: forbidden token in {label}"
        assert "<e2><9d><8c>" not in blob and "<e2><9c><85>" not in blob, f"Escaped emoji artifact in {label}"

    if not args.allow_partial:
        out_c5 = f"{C5}/census_alltime_master_ledger.json"
        out_gr = f"{C5}/ALLTIME_GRAND_CENSUS_ROLLUP.json"
        out_md = f"{C5}/CENSUS_ALLTIME_FINAL_REPORT.md"
        out_hm = f"{C5}/HUGE_MISSES_SHORTLIST.md"
        for path, data in [(out_c5, c5_str), (out_gr, gr_str), (out_md, report_md), (out_hm, shortlist_md)]:
            with open(path, "w", encoding="utf-8") as f:
                f.write(data)
        print("WROTE ALL 4 FINAL PUBLICATION ARTIFACTS:")
        for path in (out_c5, out_gr, out_md, out_hm):
            print(f"  {path} ({os.path.getsize(path):,} bytes)")
    else:
        print(
            f"DRY-RUN OK: 811/811 accounted, 5-wave disjointness verified (0 overlap), "
            f"hygiene clean (0 forbidden tokens, 0 escaped emoji), "
            f"loaded {len(replay_files)}/22 batches ({len(replay_map)}/187 done, {len(pending_cands)} pending)."
        )

    print("\n=== census_alltime SUMMARY (811/811 VERIFIED, 0 DUPLICATES) ===")
    print(json.dumps(c5_master["summary_counts"], indent=2))
    print("\n=== GRAND 5-WAVE ALL-TIME ROLLUP ===")
    print(json.dumps(grand_rollup["grand_total_all_5_waves"], indent=2))
    print("\n=== EXHAUSTIVE 1,977-PAPER UNBIASED CENSUS (W3 + W4 + W5) ===")
    print(json.dumps(grand_rollup["exhaustive_unbiased_census_combined_1977_papers"], indent=2))


if __name__ == "__main__":
    main()
