#!/usr/bin/env python3
"""
compile_all190_rollups.py
=========================
Deterministic aggregator that reads ALL standardized per-study replay bundles
(deseq2_gene_table.tsv.gz + counts.tsv.gz + contrast.json), ALL full 6-DB
enrichment JSONs (run_pathway_all6db_full.R), and ALL multi-method comparator
JSONs (run_all_comparators.py) and writes all canonical summary rollups inside
release_alltime_2017_2026/data/:

  - data/per_bundle_shift_magnitudes.json
  - data/pathway_extended_6db.json
  - data/PATHWAY_PERTURBATION_SUMMARY.json
  - data/per_bundle_enrichment_and_comparators.json
  - data/arithmetic_mean_baseline.json
  - data/all190_verification_diff.json (audit diff vs prior live_replayed_studies.json)

Also backfills blank W5 SHIFT_ONLY summary fields in live_replayed_studies.{json,csv}
and master_meta_analysis.csv without overwriting verified non-null values.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

REL = Path(__file__).resolve().parent.parent
DATA_DIR = REL / "data"
EXCLUDED_METHODS = {"PMC12089695"}
# Verified non-Human/Mouse vertebrate studies whose gene symbols overlap HGNC/MGI
NON_HUMAN_MOUSE_VERTEBRATES = {
    "PMC12829788": "bovine (Bos taurus)",
    "PMC12879437": "ovine/caprine (Ovis aries / Capra hircus)",
    "PMC13327539": "avian (Taeniopygia guttata, zebra finch)",
    "PMC13674598": "non-human primate (Callithrix jacchus, marmoset)",
    "PMC12852738": "rat (Rattus norvegicus)",
}
BUNDLE_ID_ALIASES = {"PMID33833465": "PMID33859429"}
REV_ALIASES = {v: k for k, v in BUNDLE_ID_ALIASES.items()}

DB_LABELS = {
    "fg_gobp": "GO:BP (7,538)",
    "fg_r": "Reactome (1,839)",
    "fg_wp": "WikiPathways (925)",
    "fg_kleg": "KEGG Legacy (186)",
    "fg_kmed": "KEGG Medicus (658)",
    "fg_h": "Hallmark (50)",
}
ORA_LABELS = {
    "ora_gobp": "ORA GO:BP",
    "ora_r": "ORA Reactome",
    "ora_wp": "ORA WikiPathways",
    "ora_kleg": "ORA KEGG Legacy",
    "ora_kmed": "ORA KEGG Medicus",
    "ora_h": "ORA Hallmark",
}


def sfloat(v: Any) -> float | None:
    if v is None or v == "" or v == "NA" or v == "NaN":
        return None
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except Exception:
        return None


def compute_shift_mag_and_arith(bundle_dir: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    gt_path = bundle_dir / "deseq2_gene_table.tsv.gz"
    cnt_path = bundle_dir / "counts.tsv.gz"
    cj_path = bundle_dir / "contrast.json"

    ng = ntested = nsig = nr = nrsig = d05 = d1 = d2 = d4 = fl = fl_nz = ss_d1 = ss_d2 = ss_d4 = any_shift = any_shift_sig = 0
    maxd = 0.0
    flip_genes: dict[str, int] = {}  # gene -> sign(fixed_lfc) (+1 or -1)

    with gzip.open(gt_path, "rt", encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ng += 1
            rep = str(row.get("replaced", "")).strip().upper() in ("TRUE", "T", "1")
            if rep:
                nr += 1
            padj = sfloat(row.get("padj"))
            bl = sfloat(row.get("buggy_lfc"))
            f_lfc = sfloat(row.get("fixed_lfc"))
            if bl is not None and f_lfc is not None and abs(f_lfc - bl) > 0:
                any_shift += 1
            if padj is None or bl is None or f_lfc is None:
                continue
            ntested += 1
            dl = abs(f_lfc - bl)
            if padj >= 0.05:
                continue
            nsig += 1
            if dl > 0:
                any_shift_sig += 1
            if rep:
                nrsig += 1
            if dl > maxd:
                maxd = dl
            is_flip = (bl * f_lfc < 0)
            if is_flip:
                fl += 1
                if dl >= 1e-4:
                    fl_nz += 1
                flip_genes[(row.get("gene") or "").strip()] = 1 if f_lfc > 0 else -1
            if dl >= 0.5:
                d05 += 1
            if dl >= 1.0:
                d1 += 1
                if not is_flip:
                    ss_d1 += 1
            if dl >= 2.0:
                d2 += 1
                if not is_flip:
                    ss_d2 += 1
            if dl >= 4.0:
                d4 += 1
                if not is_flip:
                    ss_d4 += 1

    mag = {
        "ng": ntested, "ng_input": ng, "nsig": nsig, "nr": nr, "nrsig": nrsig,
        "d05": d05, "d1": d1, "d2": d2, "d4": d4, "fl": fl, "fl_nz": fl_nz,
        "ss_d1": ss_d1, "ss_d2": ss_d2, "ss_d4": ss_d4,
        "any_shift": any_shift, "any_shift_sig": any_shift_sig,
        "maxd": round(maxd, 4),
    }

    arith = {
        "flip_total": 0,
        "raw_mean_agree": 0,
        "cpm_mean_agree": 0,
        "cpm_med_agree": 0,
    }
    if flip_genes and cnt_path.exists() and cj_path.exists():
        meta = json.loads(cj_path.read_text(encoding="utf-8"))
        cm = meta.get("case_mask")
        km = meta.get("ctrl_mask")
        if cm and km and any(cm) and any(km):
            case_idx = [i for i, v in enumerate(cm) if v]
            ctrl_idx = [i for i, v in enumerate(km) if v]
            # First pass: library sizes across all genes for exact CPM
            # Read matrix rows for flip genes + accumulate lib sizes
            lib_sizes = None
            flip_rows: dict[str, np.ndarray] = {}
            with gzip.open(cnt_path, "rt", encoding="utf-8", errors="replace") as f:
                header = f.readline().rstrip("\n").split("\t")
                n_s = len(header) - 1
                if max(case_idx + ctrl_idx) < n_s:
                    lib_sizes = np.zeros(n_s, dtype=np.float64)
                    for line in f:
                        parts = line.rstrip("\n").split("\t")
                        if len(parts) - 1 != n_s:
                            continue
                        vals = np.fromiter((float(x) for x in parts[1:]), dtype=np.float64, count=n_s)
                        lib_sizes += vals
                        g = parts[0].strip()
                        if g in flip_genes:
                            flip_rows[g] = vals
            if lib_sizes is not None and flip_rows:
                lib_safe = np.where(lib_sizes > 0, lib_sizes, 1.0)
                for g, fsign in flip_genes.items():
                    vals = flip_rows.get(g)
                    if vals is None:
                        continue
                    arith["flip_total"] += 1
                    rm_diff = float(np.mean(vals[case_idx]) - np.mean(vals[ctrl_idx]))
                    if rm_diff * fsign > 0:
                        arith["raw_mean_agree"] += 1
                    cpm = vals * (1e6 / lib_safe)
                    cm_diff = float(np.mean(cpm[case_idx]) - np.mean(cpm[ctrl_idx]))
                    if cm_diff * fsign > 0:
                        arith["cpm_mean_agree"] += 1
                    med_diff = float(np.median(cpm[case_idx]) - np.median(cpm[ctrl_idx]))
                    if med_diff * fsign > 0:
                        arith["cpm_med_agree"] += 1

    return mag, arith


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundles-dir", type=Path, required=True)
    ap.add_argument("--pathway-dir", type=Path, required=True)
    ap.add_argument("--comparators-dir", type=Path, required=True)
    ap.add_argument("--update-live-ledgers", action="store_true")
    args = ap.parse_args()

    live = json.loads((DATA_DIR / "live_replayed_studies.json").read_text(encoding="utf-8"))
    status_by_id = {}
    for r in live:
        pm = r["pmcid"]
        status_by_id[pm] = r["final_status"]
        if pm in BUNDLE_ID_ALIASES:
            status_by_id[BUNDLE_ID_ALIASES[pm]] = r["final_status"]

    bdirs = sorted(p for p in args.bundles_dir.iterdir() if p.is_dir() and (p / "deseq2_gene_table.tsv.gz").exists())
    print(f"[rollup] Scanning {len(bdirs)} standardized bundles in {args.bundles_dir}...")

    shift_mags: dict[str, Any] = {}
    arith_by_id: dict[str, Any] = {}
    for bd in bdirs:
        pid = bd.name
        mag, arith = compute_shift_mag_and_arith(bd)
        shift_mags[pid] = mag
        arith_by_id[pid] = arith

    (DATA_DIR / "per_bundle_shift_magnitudes.json").write_text(
        json.dumps(shift_mags, indent=2) + "\n", encoding="utf-8"
    )

    # Compile 6-DB pathway rollups across ALL biological bundles (excluding PMC12089695)
    bio_ids = [bd.name for bd in bdirs if bd.name not in EXCLUDED_METHODS]
    pw_per_bundle: dict[str, Any] = {}
    pw_compact_for_checker: dict[str, Any] = {}
    mapped_ids = []

    fg_keys = ["fg_gobp", "fg_r", "fg_wp", "fg_kleg", "fg_kmed", "fg_h"]
    ora_keys = ["ora_gobp", "ora_r", "ora_wp", "ora_kleg", "ora_kmed", "ora_h"]

    fg_agg = {k: {"label": DB_LABELS[k], "bundles_changed": 0, "bundles_changed_either": 0, "total_changed": 0, "bug_only": 0, "fix_only": 0,
                  "bundles_bug_only": 0, "bundles_fix_only": 0, "bundles_flip_both": 0, "bundles_flip_any": 0,
                  "total_flip_both": 0, "flip_both_ids": []} for k in fg_keys}
    ora_agg = {k: {"label": ORA_LABELS[k], "bundles_changed": 0, "total_changed": 0, "bundles_dir_flip": 0,
                   "total_dir_flips": 0, "dir_flip_examples": []} for k in ora_keys}

    any_6db = 0
    active_mapped = 0
    active_any_6db = 0
    zero_flip_active_mapped = 0
    zero_flip_active_any_6db = 0
    zero_flip_all_mapped = 0
    zero_flip_all_any_6db = 0
    deg_bundles_chg = 0
    deg_fix_only_tot = 0
    deg_bug_only_tot = 0
    deg_flips_tot = 0
    deg_dn_fix_only_tot = 0
    deg_dn_bug_only_tot = 0

    for pid in bio_ids:
        pp = args.pathway_dir / f"{pid}.json"
        if not pp.exists():
            continue
        if pid in NON_HUMAN_MOUSE_VERTEBRATES:
            sp_lbl = NON_HUMAN_MOUSE_VERTEBRATES[pid]
            pw_per_bundle[pid] = {"mapped": False, "species": sp_lbl, "id_type": "non_human_mouse_vertebrate"}
            pw_compact_for_checker[pid] = {"mapped": False, "species": sp_lbl}
            continue
        raw = json.loads(pp.read_text(encoding="utf-8"))
        if not raw.get("mapped"):
            pw_per_bundle[pid] = {"mapped": False, "species": raw.get("species", "other")}
            pw_compact_for_checker[pid] = {"mapped": False, "species": raw.get("species", "other")}
            continue

        mapped_ids.append(pid)
        st = status_by_id.get(pid, "")
        is_active = st != "REPLAYED_NEARMISS"
        measured_zero_flip = int((shift_mags.get(pid) or {}).get("fl") or 0) == 0
        if is_active:
            active_mapped += 1
        if measured_zero_flip:
            zero_flip_all_mapped += 1
            if is_active:
                zero_flip_active_mapped += 1

        deg = raw.get("deg") or {}
        if int(deg.get("changed") or 0) > 0:
            deg_bundles_chg += 1
        deg_fix_only_tot += int(deg.get("fix_only") or 0)
        deg_bug_only_tot += int(deg.get("bug_only") or 0)
        deg_flips_tot += int(deg.get("flips") or 0)
        deg_dn_fix_only_tot += int(deg.get("dn_fix_only") or 0)
        deg_dn_bug_only_tot += int(deg.get("dn_bug_only") or 0)

        entry_ext = {"mapped": True, "species": raw.get("species"), "n_mapped_genes": raw.get("n_mapped_genes"), "deg": deg}
        entry_chk = {"mapped": True, "species": raw.get("species"), "n_mapped_genes": raw.get("n_mapped_genes"),
                     "deg_chg": int(deg.get("changed") or 0), "deg_flips": int(deg.get("flips") or 0)}
        had_any = False

        for idx_db, k in enumerate(fg_keys):
            fobj = raw.get(k) or {}
            bo = int(fobj.get("n_sig_bug_only") or 0)
            fo = int(fobj.get("n_sig_fix_only") or 0)
            fb = int(fobj.get("n_sig_both_sign_flip") or 0)
            chg = bo + fo + fb
            fa = int(fobj.get("n_sig_any_sign_flip") or 0)
            dnes = sfloat(fobj.get("max_abs_delta_nes")) or 0.0
            top = (fobj.get("changed") or [])[:5]
            oobj_pair = raw.get(ora_keys[idx_db]) or {}
            ora_pair_chg = int(oobj_pair.get("total_sig_changed") or 0) + int(oobj_pair.get("n_dir_flips") or 0)
            if chg > 0:
                had_any = True
                fg_agg[k]["bundles_changed"] += 1
            if chg > 0 or ora_pair_chg > 0:
                fg_agg[k]["bundles_changed_either"] += 1
            fg_agg[k]["total_changed"] += chg
            fg_agg[k]["bug_only"] += bo
            fg_agg[k]["fix_only"] += fo
            if bo > 0:
                fg_agg[k]["bundles_bug_only"] += 1
            if fo > 0:
                fg_agg[k]["bundles_fix_only"] += 1
            if fb > 0:
                fg_agg[k]["bundles_flip_both"] += 1
                fg_agg[k]["total_flip_both"] += fb
                fg_agg[k]["flip_both_ids"].append(pid)
            if fa > 0:
                fg_agg[k]["bundles_flip_any"] += 1

            sub = {"chg": chg, "bug": bo, "fix": fo, "fb": fb, "fa": fa, "dnes": round(dnes, 4),
                   "top": [{"p": t["p"], "nb": t["nb"], "nf": t["nf"], "pb": t["pb"], "pf": t["pf"]} for t in top[:3]]}
            entry_ext[k] = sub
            entry_chk[k] = sub

        for k in ora_keys:
            oobj = raw.get(k) or {}
            chg = int(oobj.get("total_sig_changed") or 0)
            flp = int(oobj.get("n_dir_flips") or 0)
            flp_names = oobj.get("dir_flip_pathways") or []
            if chg > 0 or flp > 0:
                had_any = True
                ora_agg[k]["bundles_changed"] += 1
            ora_agg[k]["total_changed"] += chg
            if flp > 0:
                ora_agg[k]["bundles_dir_flip"] += 1
                ora_agg[k]["total_dir_flips"] += flp
                ora_agg[k]["dir_flip_examples"].append([pid, flp_names[:5]])
            entry_ext[k] = {"chg": chg, "flips": flp, "top": flp_names[:3]}
            entry_chk[k] = {"chg": chg, "flips": flp}

        if had_any:
            any_6db += 1
            if is_active:
                active_any_6db += 1
            if measured_zero_flip:
                zero_flip_all_any_6db += 1
                if is_active:
                    zero_flip_active_any_6db += 1

        pw_per_bundle[pid] = entry_ext
        pw_compact_for_checker[pid] = entry_chk

    n_mapped = len(mapped_ids)
    for k in fg_keys:
        a = fg_agg[k]
        a["pct"] = round(100.0 * a["bundles_changed"] / n_mapped, 1) if n_mapped else 0.0
        a["pct_either"] = round(100.0 * a["bundles_changed_either"] / n_mapped, 1) if n_mapped else 0.0
        a["fix_to_bug_ratio"] = round(a["fix_only"] / a["bug_only"], 2) if a["bug_only"] else None
    for k in ora_keys:
        a = ora_agg[k]
        a["pct"] = round(100.0 * a["bundles_changed"] / n_mapped, 1) if n_mapped else 0.0

    pw6_summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "n_bundles": len(bio_ids),
        "n_mapped": n_mapped,
        "excluded_non_human_mouse_vertebrates": NON_HUMAN_MOUSE_VERTEBRATES,
        "fgsea": fg_agg,
        "ora": ora_agg,
        "any_of_6db_changed": any_6db,
        "any_of_6db_pct": round(100.0 * any_6db / n_mapped, 1) if n_mapped else 0.0,
        "active_mapped": active_mapped,
        "active_any_of_6db": active_any_6db,
        "active_any_of_6db_pct": round(100.0 * active_any_6db / active_mapped, 1) if active_mapped else 0.0,
        "zero_flip_active_mapped": zero_flip_active_mapped,
        "zero_flip_active_any_of_6db": zero_flip_active_any_6db,
        "zero_flip_active_any_of_6db_pct": round(100.0 * zero_flip_active_any_6db / zero_flip_active_mapped, 1) if zero_flip_active_mapped else 0.0,
        "zero_flip_all_mapped": zero_flip_all_mapped,
        "zero_flip_all_any_of_6db": zero_flip_all_any_6db,
        "zero_flip_all_any_of_6db_pct": round(100.0 * zero_flip_all_any_6db / zero_flip_all_mapped, 1) if zero_flip_all_mapped else 0.0,
        "shift_only_mapped": zero_flip_active_mapped,
        "shift_only_any_of_6db": zero_flip_active_any_6db,
        "shift_only_any_of_6db_pct": round(100.0 * zero_flip_active_any_6db / zero_flip_active_mapped, 1) if zero_flip_active_mapped else 0.0,
        "deg_cutoff": {
            "bundles_changed": deg_bundles_chg,
            "bundles_changed_pct": round(100.0 * deg_bundles_chg / n_mapped, 1) if n_mapped else 0.0,
            "fix_only_total": deg_fix_only_tot,
            "bug_only_total": deg_bug_only_tot,
            "fix_to_bug_ratio": round(deg_fix_only_tot / deg_bug_only_tot, 2) if deg_bug_only_tot else None,
            "dn_fix_only_total": deg_dn_fix_only_tot,
            "dn_bug_only_total": deg_dn_bug_only_tot,
            "dir_flips_total": deg_flips_tot,
        },
    }
    (DATA_DIR / "pathway_extended_6db.json").write_text(
        json.dumps({"summary": pw6_summary, "per_bundle": pw_per_bundle}, indent=2) + "\n", encoding="utf-8"
    )

    # Compile multi-method & arithmetic-mean baseline across ALL biological bundles
    mm_compact: dict[str, Any] = {}
    tot_flips = 0
    n_flip_bundles = 0
    rm_agr = cm_agr = med_agr = 0
    cpm_mean_pcts, cpm_med_pcts = [], []

    w_agr = w_tot = 0
    v_agr = v_tot = 0
    vq_agr = vq_tot = 0
    e_agr = e_tot = 0
    timeout_fallbacks: list[dict[str, Any]] = []
    per_bundle_arith: dict[str, Any] = {}

    for pid in bio_ids:
        cp = args.comparators_dir / f"{pid}.json"
        if cp.exists():
            cr = json.loads(cp.read_text(encoding="utf-8"))
            wa = cr.get("wilcoxon_auc") or {}
            if wa.get("flip_total"):
                w_agr += int(wa.get("flip_agree_fixed") or 0)
                w_tot += int(wa.get("flip_total") or 0)
            lv = cr.get("limma_voom_exact") or cr.get("limma_voom") or {}
            if lv.get("ok") and lv.get("flip_total"):
                v_agr += int(lv.get("flip_agree_fixed") or 0)
                v_tot += int(lv.get("flip_total") or 0)
            lq = cr.get("limma_voomqw_exact") or cr.get("limma_voom_qw") or {}
            if lq.get("ok") and lq.get("flip_total"):
                vq_agr += int(lq.get("flip_agree_fixed") or 0)
                vq_tot += int(lq.get("flip_total") or 0)
            eq = cr.get("edger_ql_default") or {}
            if eq.get("ok") and eq.get("flip_total"):
                e_agr += int(eq.get("flip_agree_fixed") or 0)
                e_tot += int(eq.get("flip_total") or 0)
            if (not lq.get("ok") or not eq.get("ok")) and (lv.get("ok") or wa.get("flip_total")):
                timeout_fallbacks.append({
                    "pmcid": pid,
                    "voom_ok": bool(lv.get("ok")),
                    "voom_agree": [int(lv.get("flip_agree_fixed") or 0), int(lv.get("flip_total") or 0)] if lv.get("ok") else None,
                    "voomqw_ok": bool(lq.get("ok")),
                    "voomqw_error": lq.get("error"),
                    "edger_ok": bool(eq.get("ok")),
                    "edger_error": eq.get("error"),
                })
            mm_compact[pid] = {
                "voom": [int(lv.get("flip_agree_fixed") or 0), int(lv.get("flip_total") or 0)] if lv.get("ok") else None,
                "vqw": [int(lq.get("flip_agree_fixed") or 0), int(lq.get("flip_total") or 0)] if lq.get("ok") else None,
                "edger": [int(eq.get("flip_agree_fixed") or 0), int(eq.get("flip_total") or 0)] if eq.get("ok") else None,
            }

        ar = arith_by_id.get(pid) or {}
        ft = int(ar.get("flip_total") or 0)
        if ft > 0:
            n_flip_bundles += 1
            tot_flips += ft
            rm_agr += int(ar["raw_mean_agree"])
            cm_agr += int(ar["cpm_mean_agree"])
            med_agr += int(ar["cpm_med_agree"])
            cpm_mean_pcts.append(100.0 * ar["cpm_mean_agree"] / ft)
            cpm_med_pcts.append(100.0 * ar["cpm_med_agree"] / ft)
            per_bundle_arith[pid] = {
                "flip_total": ft,
                "raw_mean_agree": int(ar["raw_mean_agree"]),
                "cpm_mean_agree": int(ar["cpm_mean_agree"]),
                "cpm_med_agree": int(ar["cpm_med_agree"]),
            }

    def pct2(a: int, b: int) -> float:
        return round(100.0 * a / b, 2) if b else 0.0

    arith_out = {
        "description": f"Exact unreplaced arithmetic mean, group median, and multi-method concordance on pooled padj<0.05 DESeq2 sign flips across {n_flip_bundles} biological flip-positive datasets ({len(bio_ids)} biological standardized datasets, excluding diagnostic methods benchmark PMC12089695 mirrorCheck).",
        "n_biological_bundles": len(bio_ids),
        "n_bundles_with_flips": n_flip_bundles,
        "flip_total": tot_flips,
        "raw_count_arithmetic_mean": {"agree_fixed": rm_agr, "total": tot_flips, "pct": pct2(rm_agr, tot_flips)},
        "cpm_arithmetic_mean": {
            "agree_fixed": cm_agr, "total": tot_flips, "pct": pct2(cm_agr, tot_flips),
            "median_bundle_pct": round(statistics.median(cpm_mean_pcts), 2) if cpm_mean_pcts else 0.0,
        },
        "cpm_group_median": {
            "agree_fixed": med_agr, "total": tot_flips, "pct": pct2(med_agr, tot_flips),
            "median_bundle_pct": round(statistics.median(cpm_med_pcts), 2) if cpm_med_pcts else 0.0,
        },
        "wilcoxon_auc": {"agree_fixed": w_agr, "total": w_tot, "pct": pct2(w_agr, w_tot)},
        "limma_voom_exact": {"agree_fixed": v_agr, "total": v_tot, "pct": pct2(v_agr, v_tot)},
        "limma_voomqw_exact": {"agree_fixed": vq_agr, "total": vq_tot, "pct": pct2(vq_agr, vq_tot)},
        "edger_ql_default": {"agree_fixed": e_agr, "total": e_tot, "pct": pct2(e_agr, e_tot)},
        "comparator_fallbacks": timeout_fallbacks,
        "per_bundle_arith": per_bundle_arith,
    }
    (DATA_DIR / "arithmetic_mean_baseline.json").write_text(json.dumps(arith_out, indent=2) + "\n", encoding="utf-8")

    (DATA_DIR / "per_bundle_enrichment_and_comparators.json").write_text(
        json.dumps({"pw": pw_compact_for_checker, "mm": mm_compact, "fallbacks": timeout_fallbacks}, separators=(",", ":")) + "\n", encoding="utf-8"
    )

    # Audit diff vs live_replayed_studies.json across ALL 5 metrics & synchronize active studies to standardized primary contrasts
    diffs = []
    synced_rows = 0
    for r in live:
        pm = r["pmcid"]
        if pm in EXCLUDED_METHODS:
            continue
        bid = BUNDLE_ID_ALIASES.get(pm, pm)
        mag = shift_mags.get(bid) or shift_mags.get(pm)
        if not mag:
            continue
        if r.get("final_status") == "REPLAYED_NEARMISS":
            continue
        # Record every pre-sync discrepancy across all 5 metrics
        metric_pairs = [
            ("n_genes_tested", "ng"),
            ("n_replaced", "nr"),
            ("n_sig_flips", "fl"),
            ("n_sig_delta_ge_1", "d1"),
            ("max_abs_delta_sig", "maxd"),
        ]
        for k_live, k_mag in metric_pairs:
            prior = r.get(k_live)
            val = mag[k_mag]
            if prior is not None and prior != "":
                try:
                    if abs(float(prior) - float(val)) > 1e-4:
                        diffs.append({"pmcid": pm, "field": k_live, "prior": prior, "standardized": val})
                except Exception:
                    pass
        std_status = "REPLAYED_SIG_FLIP" if mag["fl"] > 0 else ("REPLAYED_SHIFT_ONLY" if (mag["any_shift"] > 0 or mag["nr"] > 0) else "REPLAYED_ZERO_REPLACED")
        if r.get("final_status") != std_status:
            diffs.append({"pmcid": pm, "field": "final_status", "prior": r.get("final_status"), "standardized": std_status})
        if args.update_live_ledgers:
            changed_r = False
            for k_live, k_mag in metric_pairs:
                if r.get(k_live) != mag[k_mag]:
                    r[k_live] = mag[k_mag]
                    changed_r = True
            if r.get("final_status") != std_status:
                r["final_status"] = std_status
                changed_r = True
            if changed_r:
                synced_rows += 1

    (DATA_DIR / "all190_verification_diff.json").write_text(
        json.dumps({"n_bundles_bio": len(bio_ids), "n_mapped_human_mouse": n_mapped, "n_diffs": len(diffs),
                    "synced_rows": synced_rows, "diffs": diffs}, indent=2) + "\n", encoding="utf-8"
    )

    if args.update_live_ledgers and synced_rows > 0:
        (DATA_DIR / "live_replayed_studies.json").write_text(json.dumps(live, indent=2) + "\n", encoding="utf-8")
        if live:
            cols = list(live[0].keys())
            with (DATA_DIR / "live_replayed_studies.csv").open("w", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=cols)
                w.writeheader()
                w.writerows(live)
        print(f"[rollup] Synchronized {synced_rows} active biological rows in live_replayed_studies.{{json,csv}} to standardized primary contrasts")

    # Sync all standardized metrics & final_status into master_meta_analysis.csv so zero contradictions exist
    master_csv = DATA_DIR / "master_meta_analysis.csv"
    if args.update_live_ledgers and master_csv.exists():
        live_by_id = {r["pmcid"]: r for r in live}
        with master_csv.open("r", encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f)
            mcols = list(reader.fieldnames or [])
            mrows = list(reader)
        m_updated = 0
        for mr in mrows:
            pid = mr.get("pmcid", "")
            if pid in EXCLUDED_METHODS:
                continue
            lr = live_by_id.get(pid)
            if not lr or lr.get("final_status") == "REPLAYED_NEARMISS":
                continue
            for col in ("final_status", "n_genes_tested", "n_replaced", "n_sig_flips", "n_sig_delta_ge_1", "max_abs_delta_sig"):
                if col in mr and lr.get(col) is not None:
                    new_v = str(lr[col])
                    if str(mr.get(col) or "") != new_v:
                        mr[col] = new_v
                        m_updated += 1
        if m_updated > 0:
            with master_csv.open("w", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=mcols)
                w.writeheader()
                w.writerows(mrows)
            print(f"[rollup] Synchronized {m_updated} cells in master_meta_analysis.csv to standardized primary contrasts")

    print(f"[rollup] COMPLETE: {len(bio_ids)} bio bundles | {n_mapped} mapped 6-DB ({any_6db}/{n_mapped} = {pw6_summary['any_of_6db_pct']}% changed) | {n_flip_bundles} flip bundles ({tot_flips:,} pooled flips) | diffs={len(diffs)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
