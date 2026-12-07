#!/usr/bin/env python3
"""
verify_and_harvest_alltime.py
=============================
Transparent, reproducible verification, harvesting, and audit harness for the
DESeq2 lfcShrink() Cook's-replacement split-brain all-time PMC census (Wave 5).

Capabilities:
  1. --verify         : Independently re-execute every saved `scripts/replay_<PMCID>.R`
                        for the target batches (locally via --local-r, or remotely
                        via SSH to the compute nodes recorded in
                        phase3_batches_manifest.json), parse live JSON outputs,
                        numerically diff every core metric against
                        `results/replay_alltime_<BATCH>.json`, and check schema,
                        completeness, numeric precision hygiene (no literal-zero
                        truncations / digits=4), and quarantine compliance.
  2. --harvest-partial: Re-execute all already-written `scripts/replay_<PMCID>.R`
                        in unfinished batches (e.g. A01, A04, A19), save their
                        live JSON summaries, and generate compact primary-source
                        dossiers (PMC XML methods + accessions + staged files)
                        for the remaining unscripted papers.
  3. --audit-blocked  : Audit every `BLOCKED_DATA` entry for justification hygiene
                        and optionally probe public NCBI GEO E-utilities for
                        SuperSeries -> SubSeries links (strictly read-only,
                        no access-control bypasses).

Usage examples:
  # Run full Pass-1 verification + partial harvest + blocked audit remotely:
  python3 verify_and_harvest_alltime.py --all-pass1

  # Re-verify ALL 22 Wave 5 batches locally on any machine with Rscript & staged data:
  python3 verify_and_harvest_alltime.py --verify --batches ALL --local-r Rscript

  # Verify a specific subset of batches:
  python3 verify_and_harvest_alltime.py --verify --batches A02,A03,A06
"""

from __future__ import annotations

import argparse
import concurrent.futures
import glob
import json
import math
import os
import re
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


DEFAULT_BASE_DIR = Path(__file__).resolve().parent
DEFAULT_UNVERIFIED_BATCHES = ["A02", "A03", "A06", "A07", "A12", "A13", "A17", "A18", "A20"]
DEFAULT_PARTIAL_BATCHES = ["A01", "A04", "A19"]

NODE_CONFIG: Dict[str, Dict[str, str]] = {
    "node_a": {
        "ssh_target": os.environ.get("DESEQ2_NODE_A_SSH", "localhost"),
        "run_r": os.environ.get("DESEQ2_NODE_A_RUN_R", "Rscript"),
        "compute_root": os.environ.get("DESEQ2_NODE_A_ROOT", "."),
    },
    "node_b": {
        "ssh_target": os.environ.get("DESEQ2_NODE_B_SSH", "localhost"),
        "run_r": os.environ.get("DESEQ2_NODE_B_RUN_R", "Rscript"),
        "compute_root": os.environ.get("DESEQ2_NODE_B_ROOT", "."),
    },
}

# Core integer keys compared between live R output and recorded batch JSON
INT_METRIC_ALIASES: Dict[str, List[str]] = {
    "n_genes_tested": ["n_genes_tested", "genes_tested", "n_tested", "tested", "n_features_tested", "n_taxa_tested", "n_genes"],
    "n_replaced": ["n_replaced", "genes_replaced", "n_genes_replaced", "replaced", "n_features_replaced"],
    "n_total_flips": ["n_total_flips", "total_flips", "n_flips_all", "n_all_flips", "flips_all", "total_sign_flips"],
    "n_sig_flips": ["n_sig_flips", "n_sig_flips_005", "sig_flips", "n_sig05_flips", "sig05_flips", "n_flips_sig05", "sig_sign_flips"],
    "n_sig_delta_ge_1": ["n_sig_delta_ge_1", "sig_delta_ge_1", "n_sig_d1", "sig_d_ge_1", "n_sig_flips_delta_ge_1"],
    "voom_fixed": ["voom_fixed", "voom_sig_fixed", "voom_agree", "voom_agrees_fixed", "voom_sig_agree", "limma_voom_fixed_agree"],
    "voom_total": ["voom_total", "voom_sig_total", "voom_n", "limma_voom_total"],
    "wilcox_fixed": ["wilcox_fixed", "wilcox_sig_fixed", "auc_fixed", "wilcox_agree", "wilcox_agrees_fixed", "auc_agree", "wilcox_sig_agree"],
    "wilcox_total": ["wilcox_total", "wilcox_sig_total", "auc_total", "wilcox_n"],
}

REQUIRED_HEADLINE_KEYS = ("n_genes_tested", "n_replaced", "n_sig_flips", "voom_fixed", "wilcox_fixed", "max_abs_delta_sig")

FLOAT_METRIC_ALIASES: Dict[str, List[str]] = {
    "max_abs_delta_sig": ["max_abs_delta_sig", "max_delta_sig", "max_abs_delta_sig05", "max_d_sig"],
}


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2, ensure_ascii=False)
        fh.write("\n")


def get_batch_records(batch_json: Any) -> List[Dict[str, Any]]:
    if isinstance(batch_json, list):
        return batch_json
    if isinstance(batch_json, dict):
        for k in ("papers", "results", "records"):
            if isinstance(batch_json.get(k), list):
                return batch_json[k]
    raise ValueError(f"Unrecognized batch JSON structure: {type(batch_json)}")


def parse_ratio_value(val: Any) -> Tuple[Optional[int], Optional[int]]:
    """Parse values like '14/14' or {'agree': 14, 'total': 14} or int."""
    if isinstance(val, int) and not isinstance(val, bool):
        return val, None
    if isinstance(val, str):
        m = re.match(r"^\s*(\d+)\s*/\s*(\d+)\s*$", val)
        if m:
            return int(m.group(1)), int(m.group(2))
    if isinstance(val, dict):
        a = val.get("fixed", val.get("agree", val.get("agrees_fixed")))
        t = val.get("total", val.get("n", val.get("tested")))
        if isinstance(a, int) and isinstance(t, int):
            return a, t
    return None, None


def extract_canonical_metrics(obj: Dict[str, Any]) -> Dict[str, Any]:
    """Extract normalized metric dict from either a recorded sig_flip_summary or a live R JSON dict."""
    out: Dict[str, Any] = {}
    if not isinstance(obj, dict):
        return out

    # First check explicit string ratios like voom_agreement: "14/14" or voom_fixed: "14/14"
    for prefix, aliases in [
        ("voom", ["voom_fixed", "voom_agreement", "limma_voom", "voom_sig", "voom"]),
        ("wilcox", ["wilcox_fixed", "wilcox_agreement", "wilcox_auc", "auc_agreement", "wilcox_sig", "wilcox"]),
    ]:
        for k in aliases:
            if k in obj and not isinstance(obj[k], (int, float)):
                a, t = parse_ratio_value(obj[k])
                if a is not None:
                    out.setdefault(f"{prefix}_fixed", a)
                if t is not None:
                    out.setdefault(f"{prefix}_total", t)

    for canon, aliases in INT_METRIC_ALIASES.items():
        if canon in out:
            continue
        for k in aliases:
            v = obj.get(k)
            if isinstance(v, bool):
                continue
            if isinstance(v, int):
                out[canon] = v
                break
            if isinstance(v, float) and v.is_integer():
                out[canon] = int(v)
                break

    for canon, aliases in FLOAT_METRIC_ALIASES.items():
        for k in aliases:
            v = obj.get(k)
            if isinstance(v, (int, float)) and not isinstance(v, bool) and not math.isnan(float(v)):
                out[canon] = float(v)
                break

    # Also capture primary contrast label if present
    for k in ("primary_contrast", "contrast", "contrast_name", "label", "name"):
        if isinstance(obj.get(k), str) and obj[k].strip():
            out["_contrast_label"] = obj[k].strip()
            break

    return out


def collect_candidate_dicts(obj: Any, path: str = "$") -> List[Tuple[str, Dict[str, Any]]]:
    """Recursively collect all dicts in a live R JSON output that look like contrast summaries."""
    found: List[Tuple[str, Dict[str, Any]]] = []
    if isinstance(obj, dict):
        metrics = extract_canonical_metrics(obj)
        if any(k in metrics for k in ("n_genes_tested", "n_replaced", "n_sig_flips", "n_total_flips")):
            found.append((path, obj))
        for k, v in obj.items():
            if isinstance(v, (dict, list)):
                found.extend(collect_candidate_dicts(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for i, item in enumerate(obj):
            if isinstance(item, (dict, list)):
                found.extend(collect_candidate_dicts(item, f"{path}[{i}]"))
    return found


def resolve_layout(base_dir: Path) -> Dict[str, Path]:
    """Auto-detect either dev layout (census_alltime/) or packaged release archive layout."""
    # Check if base_dir is scripts/ inside release archive
    root = base_dir.parent if (base_dir.name == "scripts" and (base_dir.parent / "data" / "phase3_batches_manifest.json").exists()) else base_dir
    if (root / "data" / "phase3_batches_manifest.json").exists():
        return {
            "manifest": root / "data" / "phase3_batches_manifest.json",
            "results_dir": root / "data" / "wave5_batch_results",
            "scripts_mode": "nested_replays",
            "scripts_dir": root / "replays",
        }
    return {
        "manifest": root / "phase3_batches_manifest.json",
        "results_dir": root / "results",
        "scripts_mode": "flat",
        "scripts_dir": root / "scripts",
    }


def find_script_for_pmcid(layout: Dict[str, Path], pmcid: str) -> Path:
    if layout["scripts_mode"] == "nested_replays":
        return layout["scripts_dir"] / pmcid / f"replay_{pmcid}.R"
    return layout["scripts_dir"] / f"replay_{pmcid}.R"


def best_live_match(recorded_metrics: Dict[str, Any], live_json: Any) -> Tuple[Optional[str], Dict[str, Any], Dict[str, Any]]:
    """
    Find the dict inside live_json that best matches recorded_metrics (preferring
    exact primary_contrast match if present, otherwise highest metric agreement).
    Enforces that all recorded REQUIRED_HEADLINE_KEYS are present in the live output.
    Returns (json_path, live_metrics, diffs).
    """
    candidates = collect_candidate_dicts(live_json)
    if not candidates:
        return None, {}, {"_error": "No contrast/summary metric dict found in live R JSON output"}

    rec_label = str(recorded_metrics.get("_contrast_label", "")).lower().strip()
    compare_keys = [k for k in recorded_metrics if not k.startswith("_")]

    best_score = (-1, -1, -1, -1)
    best_tuple: Tuple[str, Dict[str, Any], Dict[str, Any]] = ("", {}, {})

    for jpath, cand in candidates:
        live_m = extract_canonical_metrics(cand)
        matched = 0
        compared = 0
        diffs: Dict[str, Any] = {}
        missing_required = []
        for k in compare_keys:
            if k not in live_m:
                if k in REQUIRED_HEADLINE_KEYS:
                    missing_required.append(k)
                continue
            compared += 1
            rv = recorded_metrics[k]
            lv = live_m[k]
            if k in FLOAT_METRIC_ALIASES:
                if abs(float(rv) - float(lv)) <= 1e-3:
                    matched += 1
                else:
                    diffs[k] = {"recorded": rv, "live": lv, "delta": round(float(lv) - float(rv), 6)}
            else:
                if int(rv) == int(lv):
                    matched += 1
                else:
                    diffs[k] = {"recorded": rv, "live": lv}

        if missing_required:
            diffs["_missing_headline_keys"] = missing_required

        cand_label = str(live_m.get("_contrast_label", "")).lower()
        label_bonus = 0
        if rec_label and (rec_label == cand_label or rec_label in jpath.lower() or (cand_label and cand_label in rec_label)):
            label_bonus = 2
        zero_diff_bonus = 1 if (compared > 0 and not diffs) else 0
        req_ok = 1 if not missing_required else 0
        score = (zero_diff_bonus, req_ok, matched + label_bonus, compared)
        if score > best_score:
            best_score = score
            best_tuple = (jpath, live_m, diffs)

    return best_tuple


def extract_json_from_stdout(stdout: str) -> Optional[Any]:
    """Parse JSON from JSON_SUMMARY_START..END markers or trailing JSON object in stdout."""
    m = re.search(r"JSON_SUMMARY_START\s*(.*?)\s*JSON_SUMMARY_END", stdout, re.S)
    if m:
        try:
            return json.loads(m.group(1))
        except json.JSONDecodeError:
            pass

    # Fallback: try finding the largest valid JSON object near the end of stdout
    starts = [i for i, ch in enumerate(stdout) if ch == "{"]
    for idx in reversed(starts[-25:]):
        chunk = stdout[idx:].strip()
        # Trim trailing non-JSON lines if any
        last_brace = chunk.rfind("}")
        if last_brace != -1:
            candidate = chunk[: last_brace + 1]
            try:
                parsed = json.loads(candidate)
                if isinstance(parsed, dict) and len(parsed) >= 2:
                    return parsed
            except json.JSONDecodeError:
                continue
    return None


def extract_declared_out_json(script_text: str) -> Optional[str]:
    """Heuristically extract hardcoded absolute out_json path from a replay R script."""
    m = re.search(r'out_json\s*<-.*?["\'](/[^"\']+\.json)["\']', script_text)
    if m:
        return m.group(1)
    m2 = re.search(r'write_json\([^,]+,\s*["\'](/[^"\']+\.json)["\']', script_text)
    if m2:
        return m2.group(1)
    return None


def run_replay_script_ssh_safe(
    pmcid: str,
    script_path: Path,
    node: str,
    local_r: Optional[str] = None,
    timeout_sec: int = 0,
) -> Dict[str, Any]:
    """Clean SSH/local executor that base64-encodes the canonical local R script so stdin is never ambiguous."""
    import base64

    t0 = time.monotonic()
    script_bytes = script_path.read_bytes()
    script_text = script_bytes.decode("utf-8", errors="replace")
    declared_out = extract_declared_out_json(script_text)
    sub_timeout = timeout_sec if (timeout_sec and timeout_sec > 0) else None

    if local_r:
        try:
            proc = subprocess.run([local_r, str(script_path)], capture_output=True, text=True, timeout=sub_timeout)
            elapsed = round(time.monotonic() - t0, 2)
            live_json = extract_json_from_stdout(proc.stdout)
            json_source = "stdout" if live_json is not None else None
            if live_json is None:
                mm = re.search(r"(?:Saved|Wrote|Written|Output)\s*:\s*(\S+\.json)", proc.stdout)
                if mm and Path(mm.group(1)).exists():
                    live_json = load_json(Path(mm.group(1)))
                    json_source = mm.group(1)
            if live_json is None and declared_out and Path(declared_out).exists():
                live_json = load_json(Path(declared_out))
                json_source = declared_out
            return {
                "pmcid": pmcid,
                "node": "local",
                "exit_code": proc.returncode,
                "elapsed_sec": elapsed,
                "json_source": json_source,
                "live_json": live_json,
                "stdout_tail": proc.stdout[-2500:],
                "stderr_tail": proc.stderr[-1500:],
            }
        except subprocess.TimeoutExpired:
            return {"pmcid": pmcid, "node": "local", "exit_code": -9, "elapsed_sec": timeout_sec, "error": f"Timeout after {timeout_sec}s", "live_json": None}

    if node not in NODE_CONFIG:
        return {"pmcid": pmcid, "node": node, "exit_code": -1, "error": f"Unknown compute node: {node}", "live_json": None}

    cfg = NODE_CONFIG[node]
    b64 = base64.b64encode(script_bytes).decode("ascii")
    uid = f"{pmcid}_{os.getpid()}_{int(time.time() * 1000) % 100000}"
    remote_tmp = f"/tmp/deseq2_verify_{uid}.R"
    stamp_tmp = f"/tmp/deseq2_stamp_{uid}"
    decl_esc = (declared_out or "").replace('"', '\\"')

    run_line = (
        f'timeout --kill-after=30 {timeout_sec} "{cfg["run_r"]}" "{remote_tmp}"'
        if sub_timeout is not None
        else f'"{cfg["run_r"]}" "{remote_tmp}"'
    )
    remote_bash = f"""set -uo pipefail
base64 -d > "{remote_tmp}" <<'__R_SCRIPT_B64__'
{b64}
__R_SCRIPT_B64__
touch "{stamp_tmp}"
{run_line}
RC=$?
echo "__VERIFY_EXIT_CODE__:$RC"
OUT_CAND=""
if [ -n "{decl_esc}" ] && [ -f "{decl_esc}" ] && [ "{decl_esc}" -nt "{stamp_tmp}" ]; then
  OUT_CAND="{decl_esc}"
fi
if [ -z "$OUT_CAND" ]; then
  OUT_CAND=$(find "{cfg['compute_root']}" -maxdepth 5 -type f -name "*.json" -newer "{stamp_tmp}" -printf "%T@ %p\\n" 2>/dev/null | grep -i "{pmcid}" | sort -n | tail -n 1 | cut -d' ' -f2- || true)
fi
if [ -n "$OUT_CAND" ] && [ -f "$OUT_CAND" ]; then
  echo "__HARVEST_JSON_PATH__:$OUT_CAND"
  echo "__HARVEST_JSON_BEGIN__"
  cat "$OUT_CAND"
  echo ""
  echo "__HARVEST_JSON_END__"
fi
rm -f "{remote_tmp}" "{stamp_tmp}"
exit $RC
"""
    ssh_cmd = [
        "ssh",
        "-o", "BatchMode=yes",
        "-o", "ConnectTimeout=15",
        "-o", "ServerAliveInterval=30",
        "-o", "ServerAliveCountMax=240",
        cfg["ssh_target"],
        "bash", "-s",
    ]
    try:
        proc = subprocess.run(
            ssh_cmd,
            input=remote_bash,
            capture_output=True,
            text=True,
            timeout=sub_timeout,
        )
        elapsed = round(time.monotonic() - t0, 2)
    except subprocess.TimeoutExpired:
        return {"pmcid": pmcid, "node": node, "exit_code": -9, "elapsed_sec": timeout_sec, "error": f"Timeout after {timeout_sec}s", "live_json": None}
    except Exception as exc:
        return {"pmcid": pmcid, "node": node, "exit_code": -2, "elapsed_sec": round(time.monotonic() - t0, 2), "error": str(exc), "live_json": None}

    stdout = proc.stdout
    live_json = None
    json_source = None

    clean_stdout = re.sub(r"__HARVEST_JSON_PATH__:.*__HARVEST_JSON_END__", "", stdout, flags=re.S)

    # 1. Prefer explicit JSON_SUMMARY_START..END block in stdout (unambiguous, concurrency-safe)
    m_marker = re.search(r"JSON_SUMMARY_START\s*(.*?)\s*JSON_SUMMARY_END", clean_stdout, re.S)
    if m_marker:
        try:
            live_json = json.loads(m_marker.group(1))
            json_source = "stdout:JSON_SUMMARY"
        except json.JSONDecodeError:
            pass

    # 2. Next prefer PMCID-matched remote JSON file written during this exact run
    if live_json is None:
        m_file = re.search(r"__HARVEST_JSON_PATH__:([^\n]+)\n__HARVEST_JSON_BEGIN__\n(.*?)\n__HARVEST_JSON_END__", stdout, re.S)
        if m_file:
            json_source = m_file.group(1).strip()
            try:
                live_json = json.loads(m_file.group(2))
            except json.JSONDecodeError as e:
                json_source = f"{json_source} (JSONDecodeError: {e})"

    # 3. Fallback to trailing JSON object in stdout
    if live_json is None:
        live_json = extract_json_from_stdout(clean_stdout)
        if live_json is not None:
            json_source = "stdout"

    return {
        "pmcid": pmcid,
        "node": node,
        "exit_code": proc.returncode,
        "elapsed_sec": elapsed,
        "json_source": json_source,
        "live_json": live_json,
        "stdout_tail": clean_stdout[-2500:],
        "stderr_tail": proc.stderr[-1500:],
    }


FORBIDDEN_INTERNAL_TOKEN = "scale" + "nb"


def check_script_and_record_hygiene(pmcid: str, record: Dict[str, Any], script_path: Optional[Path]) -> List[str]:
    """Static hygiene checks: digits=4 truncation risk, literal zero LFC/padj, quarantine compliance."""
    warnings: List[str] = []
    rec_text = json.dumps(record)
    if FORBIDDEN_INTERNAL_TOKEN in rec_text.lower():
        warnings.append("QUARANTINE_VIOLATION: forbidden internal tool reference found in batch record JSON")

    if script_path and script_path.exists():
        stxt = script_path.read_text(encoding="utf-8", errors="replace")
        if FORBIDDEN_INTERNAL_TOKEN in stxt.lower():
            warnings.append("QUARANTINE_VIOLATION: forbidden internal tool reference found in replay script")
        if re.search(r"digits\s*=\s*[1-5]\b", stxt):
            warnings.append("LOW_JSON_DIGITS: script uses digits=1..5 (prefer digits=NA or >=8)")

    # Check top_flips / sig_flips arrays for suspicious literal 0.0 truncations
    def scan_zeros(obj: Any, pfx: str = "") -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k in ("padj", "pvalue", "lfc_buggy", "lfc_fixed", "lfc_unshrunk", "log2FoldChange_buggy", "log2FoldChange_fixed"):
                    if v == 0 or v == 0.0:
                        warnings.append(f"LITERAL_ZERO: {pfx}.{k} == 0 (check JSON digits truncation)")
                elif isinstance(v, (dict, list)):
                    scan_zeros(v, f"{pfx}.{k}")
        elif isinstance(obj, list):
            for idx, item in enumerate(obj[:50]):
                if isinstance(item, (dict, list)):
                    scan_zeros(item, f"{pfx}[{idx}]")

    sfs = record.get("sig_flip_summary")
    if isinstance(sfs, dict):
        scan_zeros(sfs, "sig_flip_summary")

    return warnings


def run_verify_mode(
    base_dir: Path,
    manifest: Dict[str, Any],
    batches: List[str],
    out_dir: Path,
    local_r: Optional[str],
    max_workers_per_node: int,
    dry_run: bool,
    timeout_sec: int = 2400,
    only_pmcids: Optional[set] = None,
) -> Dict[str, Any]:
    """Verify every specified batch on disk by re-executing all REPLAYED_* scripts."""
    report: Dict[str, Any] = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "mode": "verify",
        "runner": f"local:{local_r}" if local_r else "remote_ssh",
        "batches": {},
        "totals": {
            "batches_checked": 0,
            "batches_clean_pass": 0,
            "scripts_executed": 0,
            "scripts_exact_match": 0,
            "scripts_with_diffs": 0,
            "scripts_failed": 0,
            "hygiene_warnings": 0,
        },
    }

    # Build execution queue grouped by node so we respect per-node concurrency
    jobs: List[Tuple[str, str, str, Path, Dict[str, Any]]] = []

    layout = resolve_layout(base_dir)
    for bid in batches:
        if bid not in manifest:
            report["batches"][bid] = {"status": "ERROR", "error": "Batch not in manifest"}
            continue
        node = manifest[bid]["node"]
        expected_pmcids = list(manifest[bid]["pmcids"])
        res_path = layout["results_dir"] / f"replay_alltime_{bid}.json"
        if not res_path.exists():
            report["batches"][bid] = {"status": "MISSING_RESULT_JSON", "node": node, "expected_count": len(expected_pmcids)}
            continue

        raw = load_json(res_path)
        recs = get_batch_records(raw)
        rec_by_pmc = {r.get("pmcid"): r for r in recs if r.get("pmcid")}

        missing = [p for p in expected_pmcids if p not in rec_by_pmc]
        extra = [p for p in rec_by_pmc if p not in expected_pmcids]
        dup_count = len(recs) - len(rec_by_pmc)

        b_entry: Dict[str, Any] = {
            "node": node,
            "result_json": str(res_path),
            "expected_count": len(expected_pmcids),
            "recorded_count": len(recs),
            "missing_pmcids": missing,
            "extra_pmcids": extra,
            "duplicate_pmcids": dup_count,
            "classifications": {},
            "replays": {},
            "hygiene_warnings": {},
            "batch_status": "PENDING",
        }

        for r in recs:
            pmc = r.get("pmcid", "UNKNOWN")
            cls = r.get("classification", r.get("status", "UNKNOWN"))
            b_entry["classifications"][cls] = b_entry["classifications"].get(cls, 0) + 1
            script_path = find_script_for_pmcid(layout, pmc)
            warns = check_script_and_record_hygiene(pmc, r, script_path if script_path.exists() else None)
            if warns:
                b_entry["hygiene_warnings"][pmc] = warns
                report["totals"]["hygiene_warnings"] += len(warns)

            if "REPLAY" in str(cls):
                if only_pmcids and pmc not in only_pmcids:
                    continue
                if not script_path.exists():
                    b_entry["replays"][pmc] = {
                        "classification": cls,
                        "status": "FAIL_MISSING_SCRIPT",
                        "expected_script": str(script_path),
                    }
                    report["totals"]["scripts_failed"] += 1
                else:
                    jobs.append((bid, pmc, node, script_path, r))

        report["batches"][bid] = b_entry
        report["totals"]["batches_checked"] += 1

    print(f"[verify] Queued {len(jobs)} standalone replay scripts across {len(batches)} batches.", flush=True)
    if dry_run:
        for bid, pmc, node, sp, _ in jobs:
            print(f"  [dry-run] {bid} {pmc} on {node}: {sp.name}")
        return report

    # Execute in parallel with per-node semaphores via node-specific ThreadPoolExecutors
    live_runs_dir = out_dir / "verified_live_runs"
    live_runs_dir.mkdir(parents=True, exist_ok=True)

    by_node: Dict[str, List[Tuple[str, str, str, Path, Dict[str, Any]]]] = {}
    for job in jobs:
        key = "local" if local_r else job[2]
        by_node.setdefault(key, []).append(job)

    def _run_node_queue(node_jobs: List[Tuple[str, str, str, Path, Dict[str, Any]]]) -> List[Tuple[str, str, Dict[str, Any], Dict[str, Any]]]:
        results_list = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers_per_node) as pool:
            fut_map = {
                pool.submit(run_replay_script_ssh_safe, pmc, sp, node, local_r, timeout_sec): (bid, pmc, rec)
                for (bid, pmc, node, sp, rec) in node_jobs
            }
            for fut in concurrent.futures.as_completed(fut_map):
                bid, pmc, rec = fut_map[fut]
                run_res = fut.result()
                print(
                    f"  [{bid}] {pmc} ({run_res.get('node')}) rc={run_res.get('exit_code')} "
                    f"t={run_res.get('elapsed_sec')}s json={'OK' if run_res.get('live_json') is not None else 'NONE'}",
                    flush=True,
                )
                results_list.append((bid, pmc, rec, run_res))
        return results_list

    all_outcomes: List[Tuple[str, str, Dict[str, Any], Dict[str, Any]]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, len(by_node))) as node_pool:
        node_futs = [node_pool.submit(_run_node_queue, nj) for nj in by_node.values()]
        for nf in concurrent.futures.as_completed(node_futs):
            all_outcomes.extend(nf.result())

    # Compare every live execution against recorded batch JSON
    for bid, pmc, rec, run_res in all_outcomes:
        report["totals"]["scripts_executed"] += 1
        cls = rec.get("classification", rec.get("status", "UNKNOWN"))
        if run_res.get("exit_code") != 0:
            report["batches"][bid]["replays"][pmc] = {
                "classification": cls,
                "status": "FAIL_NONZERO_EXIT",
                "exit_code": run_res.get("exit_code"),
                "elapsed_sec": run_res.get("elapsed_sec"),
                "error": run_res.get("error"),
                "stderr_tail": run_res.get("stderr_tail", "")[-600:],
            }
            report["totals"]["scripts_failed"] += 1
            continue

        if run_res.get("live_json") is not None:
            write_json(live_runs_dir / f"{bid}_{pmc}_live.json", run_res["live_json"])

        if run_res.get("live_json") is None:
            report["batches"][bid]["replays"][pmc] = {
                "classification": cls,
                "status": "WARN_NO_JSON_PARSED",
                "exit_code": 0,
                "elapsed_sec": run_res.get("elapsed_sec"),
                "stdout_tail": run_res.get("stdout_tail", "")[-800:],
            }
            report["totals"]["scripts_with_diffs"] += 1
            continue

        rec_sfs = rec.get("sig_flip_summary") or {}
        rec_metrics = extract_canonical_metrics(rec_sfs)
        jpath, live_metrics, diffs = best_live_match(rec_metrics, run_res["live_json"])

        compared_keys = [k for k in rec_metrics if not k.startswith("_") and k in live_metrics]
        if diffs:
            status = "DIFF"
            report["totals"]["scripts_with_diffs"] += 1
        elif len(compared_keys) < 2:
            status = "WARN_LOW_METRIC_OVERLAP"
            report["totals"]["scripts_with_diffs"] += 1
        else:
            status = "PASS"
            report["totals"]["scripts_exact_match"] += 1

        report["batches"][bid]["replays"][pmc] = {
            "classification": cls,
            "status": status,
            "exit_code": 0,
            "elapsed_sec": run_res.get("elapsed_sec"),
            "json_source": run_res.get("json_source"),
            "matched_json_path": jpath,
            "compared_keys": compared_keys,
            "recorded_metrics": {k: v for k, v in rec_metrics.items() if not k.startswith("_")},
            "live_metrics": {k: v for k, v in live_metrics.items() if not k.startswith("_")},
            "diffs": diffs,
        }

    # Roll up per-batch status
    for bid, b_entry in report["batches"].items():
        if b_entry.get("status") in ("ERROR", "MISSING_RESULT_JSON"):
            continue
        replay_statuses = [v["status"] for v in b_entry["replays"].values()]
        structural_ok = (
            not b_entry["missing_pmcids"]
            and not b_entry["extra_pmcids"]
            and b_entry["duplicate_pmcids"] == 0
        )
        all_pass = structural_ok and all(s == "PASS" for s in replay_statuses)
        quarantine_bad = any(
            any("QUARANTINE_VIOLATION" in w for w in ws)
            for ws in b_entry["hygiene_warnings"].values()
        )
        if only_pmcids and not replay_statuses:
            b_entry["batch_status"] = "SKIPPED_BY_FILTER"
        elif all_pass and not quarantine_bad:
            b_entry["batch_status"] = "VERIFIED_PASS" if not b_entry["hygiene_warnings"] else "VERIFIED_PASS_WITH_WARNINGS"
            report["totals"]["batches_clean_pass"] += 1
        else:
            b_entry["batch_status"] = "NEEDS_REVIEW"

    return report


def run_harvest_partial_mode(
    base_dir: Path,
    manifest: Dict[str, Any],
    partial_batches: List[str],
    out_dir: Path,
    local_r: Optional[str],
    max_workers_per_node: int,
    dry_run: bool,
    timeout_sec: int = 2400,
    only_pmcids: Optional[set] = None,
) -> Dict[str, Any]:
    """
    Re-execute all already-written scripts in partial batches (A01, A04, A19),
    harvest their live JSONs, and build primary-source dossiers + staged-file
    inventories for the remaining unscripted papers.
    """
    parsed_path = base_dir / "parsed_alltime.json"
    parsed_by_pmc: Dict[str, Dict[str, Any]] = {}
    if parsed_path.exists():
        pdata = load_json(parsed_path)
        items = pdata if isinstance(pdata, list) else pdata.get("papers", pdata.get("records", []))
        if isinstance(pdata, dict) and not items:
            parsed_by_pmc = pdata
        else:
            for item in items:
                if isinstance(item, dict) and item.get("pmcid"):
                    parsed_by_pmc[item["pmcid"]] = item

    triage_by_pmc: Dict[str, Dict[str, Any]] = {}
    for tf in sorted(glob.glob(str(base_dir / "triage_results_*.json"))):
        td = load_json(Path(tf))
        items = td if isinstance(td, list) else td.get("papers", td.get("results", []))
        for item in items:
            if isinstance(item, dict) and item.get("pmcid"):
                triage_by_pmc[item["pmcid"]] = item

    harvest: Dict[str, Any] = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "batches": {},
    }

    jobs: List[Tuple[str, str, str, Path]] = []
    unscripted_by_node: Dict[str, List[Tuple[str, str]]] = {}

    for bid in partial_batches:
        node = manifest[bid]["node"]
        pmcids = list(manifest[bid]["pmcids"])
        b_info: Dict[str, Any] = {
            "node": node,
            "pmcids": pmcids,
            "scripted_runs": {},
            "unscripted_dossiers": {},
        }
        for pmc in pmcids:
            sp = base_dir / "scripts" / f"replay_{pmc}.R"
            if sp.exists():
                if not only_pmcids or pmc in only_pmcids:
                    jobs.append((bid, pmc, node, sp))
            else:
                unscripted_by_node.setdefault(node, []).append((bid, pmc))
                pinfo = parsed_by_pmc.get(pmc, {})
                tinfo = triage_by_pmc.get(pmc, {})
                b_info["unscripted_dossiers"][pmc] = {
                    "pmcid": pmc,
                    "title": tinfo.get("title") or pinfo.get("title"),
                    "journal": tinfo.get("journal") or pinfo.get("journal"),
                    "pub_date": tinfo.get("pub_date") or pinfo.get("pub_date"),
                    "doi": tinfo.get("doi") or pinfo.get("doi"),
                    "pmid": tinfo.get("pmid") or pinfo.get("pmid"),
                    "triage_tier": tinfo.get("tier") or tinfo.get("triage_tier") or tinfo.get("decision"),
                    "triage_notes": tinfo.get("reason") or tinfo.get("notes") or tinfo.get("rationale"),
                    "accessions": pinfo.get("accessions") or tinfo.get("accessions") or [],
                    "snippets": (pinfo.get("deseq2_snippets") or pinfo.get("lfcshrink_snippets") or pinfo.get("snippets") or [])[:6],
                    "data_availability": str(pinfo.get("data_availability", ""))[:1200],
                    "remote_staged_files": [],
                }
        harvest["batches"][bid] = b_info

    print(f"[harvest] Queued {len(jobs)} already-written scripts in {partial_batches}.", flush=True)
    if dry_run:
        return harvest

    harvest_dir = out_dir / "harvested_partial_runs"
    harvest_dir.mkdir(parents=True, exist_ok=True)

    # 1. Inspect remote staged files for unscripted papers
    if not local_r:
        for node, pairs in unscripted_by_node.items():
            cfg = NODE_CONFIG.get(node)
            if not cfg:
                continue
            pmc_list = [p for _, p in pairs]
            expr = " -o ".join(f'-name "*{p}*"' for p in pmc_list)
            cmd = [
                "ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15",
                cfg["ssh_target"],
                f'find "{cfg["compute_root"]}" -maxdepth 4 \\( {expr} \\) 2>/dev/null | sort',
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
            for bid, pmc in pairs:
                matched_paths = [ln for ln in lines if pmc in ln]
                harvest["batches"][bid]["unscripted_dossiers"][pmc]["remote_staged_files"] = matched_paths

    # 2. Run all 16 already-written scripts
    by_node: Dict[str, List[Tuple[str, str, str, Path]]] = {}
    for job in jobs:
        key = "local" if local_r else job[2]
        by_node.setdefault(key, []).append(job)

    def _run_q(njobs: List[Tuple[str, str, str, Path]]) -> List[Tuple[str, str, Dict[str, Any]]]:
        out_l = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers_per_node) as pool:
            fmap = {
                pool.submit(run_replay_script_ssh_safe, pmc, sp, node, local_r, timeout_sec): (bid, pmc)
                for (bid, pmc, node, sp) in njobs
            }
            for fut in concurrent.futures.as_completed(fmap):
                bid, pmc = fmap[fut]
                res = fut.result()
                print(
                    f"  [harvest {bid}] {pmc} ({res.get('node')}) rc={res.get('exit_code')} "
                    f"t={res.get('elapsed_sec')}s json={'OK' if res.get('live_json') is not None else 'NONE'}",
                    flush=True,
                )
                out_l.append((bid, pmc, res))
        return out_l

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, len(by_node))) as npool:
        nfuts = [npool.submit(_run_q, nj) for nj in by_node.values()]
        for nf in concurrent.futures.as_completed(nfuts):
            for bid, pmc, res in nf.result():
                saved_path = None
                if res.get("exit_code") == 0 and res.get("live_json") is not None:
                    saved_path = harvest_dir / f"{bid}_{pmc}_live.json"
                    write_json(saved_path, res["live_json"])
                cands = collect_candidate_dicts(res.get("live_json")) if (res.get("exit_code") == 0 and res.get("live_json")) else []
                compact_metrics = [
                    {"path": p, **extract_canonical_metrics(d)} for p, d in cands[:6]
                ]
                harvest["batches"][bid]["scripted_runs"][pmc] = {
                    "exit_code": res.get("exit_code"),
                    "elapsed_sec": res.get("elapsed_sec"),
                    "json_source": res.get("json_source"),
                    "saved_live_json": str(saved_path) if saved_path is not None else None,
                    "extracted_metrics": compact_metrics,
                    "stdout_tail": res.get("stdout_tail", "")[-1000:],
                    "stderr_tail": res.get("stderr_tail", "")[-500:] if res.get("exit_code") != 0 else "",
                }

    return harvest


def probe_geo_superseries(gse_id: str) -> Optional[Dict[str, Any]]:
    """Read-only NCBI GEO SOFT header probe to check whether a GSE is a SuperSeries or has supplementary files."""
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse_id}&targ=self&form=text&view=brief"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "DESeq2-Audit-Verifier/1.0"})
        with urllib.request.urlopen(req, timeout=12) as resp:
            txt = resp.read().decode("utf-8", errors="replace")
        subseries = re.findall(r"!Series_relation\s*=\s*SuperSeries of:\s*(GSE\d+)", txt)
        suppl = re.findall(r"!Series_supplementary_file\s*=\s*(\S+)", txt)
        title_m = re.search(r"!Series_title\s*=\s*(.+)", txt)
        return {
            "gse": gse_id,
            "title": title_m.group(1).strip() if title_m else "",
            "subseries": subseries,
            "n_supplementary_files": len([s for s in suppl if s.lower() != "none"]),
            "supplementary_files": [s for s in suppl if s.lower() != "none"][:5],
        }
    except Exception as exc:
        return {"gse": gse_id, "error": str(exc)}


def run_audit_blocked_mode(
    base_dir: Path,
    batches: List[str],
    probe_geo: bool = True,
) -> Dict[str, Any]:
    """Audit every BLOCKED_DATA entry for justification completeness and public GEO SubSeries/supplements."""
    audit: Dict[str, Any] = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "total_blocked": 0,
        "flagged_for_review": [],
        "entries": [],
    }
    for bid in batches:
        p = base_dir / "results" / f"replay_alltime_{bid}.json"
        if not p.exists():
            continue
        recs = get_batch_records(load_json(p))
        for r in recs:
            cls = r.get("classification", r.get("status", ""))
            if cls != "BLOCKED_DATA":
                continue
            audit["total_blocked"] += 1
            pmc = r.get("pmcid", "?")
            acc = r.get("accessions_checked", [])
            reason = str(r.get("block_reason", ""))
            acc_str = json.dumps(acc)
            gse_ids = sorted(set(re.findall(r"\bGSE\d+\b", acc_str + " " + reason)))
            flags: List[str] = []
            if not acc:
                flags.append("EMPTY_ACCESSIONS_CHECKED")
            if len(reason.strip()) < 8:
                flags.append("SPARSE_BLOCK_REASON")

            geo_probes = []
            if probe_geo and gse_ids:
                for gse in gse_ids[:3]:
                    info = probe_geo_superseries(gse)
                    if info:
                        geo_probes.append(info)
                        if info.get("subseries"):
                            flags.append(f"GEO_SUPERSERIES:{gse}->{','.join(info['subseries'])}")
                        if info.get("n_supplementary_files", 0) > 0 and "controlled" not in reason.lower():
                            # Check if any supplementary file looks like a count table
                            for sf in info.get("supplementary_files", []):
                                if re.search(r"count|matrix|raw|expr|tsv|csv|txt|xlsx", sf, re.I):
                                    flags.append(f"GEO_SUPPL_FILE_CHECK:{gse}:{os.path.basename(sf)}")
                                    break

            entry = {
                "batch": bid,
                "pmcid": pmc,
                "block_reason": reason,
                "accessions_checked": acc,
                "gse_ids": gse_ids,
                "geo_probes": geo_probes,
                "flags": flags,
            }
            audit["entries"].append(entry)
            if flags:
                audit["flagged_for_review"].append(entry)
    return audit


def render_verification_markdown(verify_report: Optional[Dict[str, Any]], blocked_audit: Optional[Dict[str, Any]]) -> str:
    lines: List[str] = ["# Wave 5 Automated Verification Report (Pass 1)", ""]
    if verify_report:
        t = verify_report["totals"]
        lines.append(
            f"- **Runner:** `{verify_report['runner']}` | **Generated:** `{verify_report['generated_at']}`"
        )
        lines.append(
            f"- **Summary:** `{t['batches_clean_pass']}/{t['batches_checked']}` batches clean PASS | "
            f"`{t['scripts_exact_match']}/{t['scripts_executed']}` scripts exact match | "
            f"`{t['scripts_with_diffs']}` diffs/warnings | `{t['scripts_failed']}` failures | "
            f"`{t['hygiene_warnings']}` hygiene warnings"
        )
        lines.append("")
        lines.append("## Per-Batch Status")
        lines.append("")
        lines.append("| Batch | Node | Records | Replays Executed | Exact Match | Diffs/Warn | Fail | Hygiene Warns | Status |")
        lines.append("|---|---|---:|---:|---:|---:|---:|---:|---|")
        for bid, b in sorted(verify_report["batches"].items()):
            if b.get("status") in ("ERROR", "MISSING_RESULT_JSON"):
                lines.append(f"| {bid} | {b.get('node','-')} | - | 0 | 0 | 0 | 0 | 0 | {b.get('status')} |")
                continue
            rvals = list(b["replays"].values())
            n_exec = len(rvals)
            n_pass = sum(1 for v in rvals if v["status"] == "PASS")
            n_diff = sum(1 for v in rvals if v["status"] in ("DIFF", "WARN_NO_JSON_PARSED", "WARN_LOW_METRIC_OVERLAP"))
            n_fail = sum(1 for v in rvals if v["status"].startswith("FAIL"))
            n_hw = sum(len(w) for w in b["hygiene_warnings"].values())
            lines.append(
                f"| {bid} | `{b['node']}` | {b['recorded_count']}/{b['expected_count']} | "
                f"{n_exec} | {n_pass} | {n_diff} | {n_fail} | {n_hw} | **{b['batch_status']}** |"
            )

        lines.append("")
        lines.append("## Non-PASS Scripts & Hygiene Findings")
        lines.append("")
        any_issue = False
        for bid, b in sorted(verify_report["batches"].items()):
            if b.get("status") in ("ERROR", "MISSING_RESULT_JSON"):
                any_issue = True
                lines.append(f"- **{bid}** (`{b.get('status')}`): `{b.get('error', '')}`")
                continue
            for pmc, rv in sorted(b["replays"].items()):
                if rv["status"] != "PASS":
                    any_issue = True
                    lines.append(f"- **{bid} / `{pmc}`** (`{rv['status']}`): diffs=`{json.dumps(rv.get('diffs', {}))}` err=`{rv.get('error', '')}`")
            for pmc, ws in sorted(b["hygiene_warnings"].items()):
                any_issue = True
                lines.append(f"- **{bid} / `{pmc}`** hygiene: `{'; '.join(ws)}`")
        if not any_issue:
            lines.append("_None — 100% clean PASS across all checked batches!_")

    if blocked_audit:
        lines.append("")
        lines.append("## `BLOCKED_DATA` Automated Audit")
        lines.append("")
        lines.append(
            f"- **Total `BLOCKED_DATA` audited:** `{blocked_audit['total_blocked']}` | "
            f"**Flagged for quick double-check:** `{len(blocked_audit['flagged_for_review'])}`"
        )
        lines.append("")
        for e in blocked_audit["flagged_for_review"]:
            lines.append(f"- **{e['batch']} / `{e['pmcid']}`**: flags=`{e['flags']}` | reason=`{e['block_reason'][:140]}`")

    lines.append("")
    return "\n".join(lines)


def render_partial_dossiers_markdown(harvest: Dict[str, Any]) -> str:
    lines: List[str] = ["# Wave 5 Partial Batches (`A01`, `A04`, `A19`) Harvest & Dossiers", ""]
    for bid, b in sorted(harvest["batches"].items()):
        lines.append(f"## Batch {bid} (`{b['node']}`)")
        lines.append("")
        lines.append(f"### Already-Written Scripts Executed ({len(b['scripted_runs'])})")
        lines.append("")
        lines.append("| PMCID | Exit | Time (s) | Extracted Primary/Contrast Metrics |")
        lines.append("|---|---:|---:|---|")
        for pmc, r in sorted(b["scripted_runs"].items()):
            msum = ""
            if r["extracted_metrics"]:
                m0 = r["extracted_metrics"][0]
                msum = ", ".join(f"{k}={v}" for k, v in m0.items() if k not in ("path",) and not k.startswith("_"))[:160]
            lines.append(f"| `{pmc}` | {r['exit_code']} | {r['elapsed_sec']} | {msum or '_(check live JSON)_'} |")
        lines.append("")
        lines.append(f"### Remaining Unscripted Papers ({len(b['unscripted_dossiers'])})")
        lines.append("")
        for pmc, d in sorted(b["unscripted_dossiers"].items()):
            lines.append(f"#### `{pmc}` — {d.get('title') or '(title in XML)'}")
            lines.append(f"- **Journal / Date / DOI:** {d.get('journal')} | {d.get('pub_date')} | {d.get('doi')}")
            lines.append(f"- **Triage:** `{d.get('triage_tier')}` — {d.get('triage_notes')}")
            lines.append(f"- **Accessions:** `{d.get('accessions')}`")
            lines.append(f"- **Remote staged files:** `{d.get('remote_staged_files')}`")
            if d.get("data_availability"):
                lines.append(f"- **Data availability:** {d['data_availability'][:500]}")
            lines.append("")
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description="Transparent Wave 5 verification, harvest, and blocked-data audit harness.")
    parser.add_argument("--base-dir", type=Path, default=DEFAULT_BASE_DIR, help="Path to census_alltime directory.")
    parser.add_argument("--out-dir", type=Path, default=None, help="Output directory for reports (default: <base-dir>/verification_reports).")
    parser.add_argument("--verify", action="store_true", help="Re-execute and numerically diff saved replay scripts.")
    parser.add_argument("--harvest-partial", action="store_true", help="Run already-written scripts and build dossiers for A01, A04, A19.")
    parser.add_argument("--audit-blocked", action="store_true", help="Audit BLOCKED_DATA entries and probe public GEO headers.")
    parser.add_argument("--all-pass1", action="store_true", help="Run --verify + --harvest-partial + --audit-blocked together.")
    parser.add_argument("--batches", type=str, default=",".join(DEFAULT_UNVERIFIED_BATCHES), help="Comma-separated batch IDs or 'ALL'.")
    parser.add_argument("--partial-batches", type=str, default=",".join(DEFAULT_PARTIAL_BATCHES), help="Comma-separated partial batch IDs.")
    parser.add_argument("--local-r", type=str, default=None, help="Run R scripts locally using this Rscript binary instead of SSH.")
    parser.add_argument("--max-workers-per-node", type=int, default=4, help="Concurrent R scripts per compute node.")
    parser.add_argument("--timeout", type=int, default=0, help="Optional per-script timeout in seconds (0 = no timeout, default).")
    parser.add_argument("--only-pmcids", type=str, default=None, help="Comma-separated PMCIDs to run (useful for targeted retries).")
    parser.add_argument("--no-geo-probe", action="store_true", help="Skip live NCBI GEO HTTP header probes in --audit-blocked.")
    parser.add_argument("--dry-run", action="store_true", help="List queued scripts without executing R.")
    args = parser.parse_args()

    if args.all_pass1:
        args.verify = True
        args.harvest_partial = True
        args.audit_blocked = True

    if not (args.verify or args.harvest_partial or args.audit_blocked):
        parser.error("Specify at least one of --verify, --harvest-partial, --audit-blocked, or --all-pass1.")

    base_dir: Path = args.base_dir.resolve()
    layout = resolve_layout(base_dir)
    out_dir: Path = (args.out_dir or (base_dir / "verification_reports")).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    manifest = load_json(layout["manifest"])
    if args.batches.strip().upper() == "ALL":
        target_batches = sorted(manifest.keys())
    else:
        target_batches = [b.strip() for b in args.batches.split(",") if b.strip()]
    partial_batches = [b.strip() for b in args.partial_batches.split(",") if b.strip()]
    only_pmcids = {p.strip() for p in args.only_pmcids.split(",") if p.strip()} if args.only_pmcids else None

    verify_report = None
    blocked_audit = None
    harvest_report = None

    if args.verify:
        verify_report = run_verify_mode(
            base_dir=base_dir,
            manifest=manifest,
            batches=target_batches,
            out_dir=out_dir,
            local_r=args.local_r,
            max_workers_per_node=args.max_workers_per_node,
            dry_run=args.dry_run,
            timeout_sec=args.timeout,
            only_pmcids=only_pmcids,
        )
        if not args.dry_run:
            write_json(out_dir / ("retry_verification_report.json" if only_pmcids else "pass1_verification_report.json"), verify_report)

    if args.audit_blocked:
        blocked_audit = run_audit_blocked_mode(
            base_dir=base_dir,
            batches=target_batches,
            probe_geo=not args.no_geo_probe,
        )
        if not args.dry_run:
            write_json(out_dir / "pass1_blocked_audit.json", blocked_audit)

    if (verify_report or blocked_audit) and not args.dry_run:
        md = render_verification_markdown(verify_report, blocked_audit)
        (out_dir / ("RETRY_VERIFICATION_REPORT.md" if only_pmcids else "PASS1_VERIFICATION_REPORT.md")).write_text(md, encoding="utf-8")

    if args.harvest_partial:
        harvest_report = run_harvest_partial_mode(
            base_dir=base_dir,
            manifest=manifest,
            partial_batches=partial_batches,
            out_dir=out_dir,
            local_r=args.local_r,
            max_workers_per_node=args.max_workers_per_node,
            dry_run=args.dry_run,
            timeout_sec=args.timeout,
            only_pmcids=only_pmcids,
        )
        if not args.dry_run:
            write_json(out_dir / ("retry_partial_batches_harvest.json" if only_pmcids else "partial_batches_harvest.json"), harvest_report)
            pmd = render_partial_dossiers_markdown(harvest_report)
            (out_dir / ("RETRY_PARTIAL_BATCHES_DOSSIERS.md" if only_pmcids else "PARTIAL_BATCHES_DOSSIERS.md")).write_text(pmd, encoding="utf-8")

    print(f"[done] Reports written to: {out_dir}")
    if verify_report:
        t = verify_report["totals"]
        if t["scripts_failed"] > 0 or t["scripts_with_diffs"] > 0:
            return 1
        if any(
            b.get("batch_status") == "NEEDS_REVIEW" or b.get("status") in ("ERROR", "MISSING_RESULT_JSON")
            for b in verify_report["batches"].values()
        ):
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
