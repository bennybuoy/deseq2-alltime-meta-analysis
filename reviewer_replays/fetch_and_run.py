#!/usr/bin/env python3
"""
Portable Live-URL Downloader & Replay Runner for the DESeq2 lfcShrink() Split-Brain Audit.

Usage examples:
  python3 reviewer_replays/fetch_and_run.py --list
  python3 reviewer_replays/fetch_and_run.py --pmcid PMC10709367 --dry-run
  python3 reviewer_replays/fetch_and_run.py --pmcid PMC10709367 --download-only
  python3 reviewer_replays/fetch_and_run.py --pmcid PMC10709367 --run
  python3 reviewer_replays/fetch_and_run.py --source GEO --limit 5 --run
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import re
import subprocess
import sys
import urllib.error
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent
RELEASE_ROOT = ROOT.parent
MANIFEST_PATH = ROOT / "manifest.json"
DEFAULT_CACHE = ROOT / "cache"


def http_get_text(url: str, timeout: int = 30) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "DESeq2-Audit-Reviewer/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def download_file(url: str, dest: pathlib.Path, timeout: int = 120) -> bool:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "DESeq2-Audit-Reviewer/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp, tmp.open("wb") as out:
            while True:
                chunk = resp.read(1 << 16)
                if not chunk:
                    break
                out.write(chunk)
        tmp.replace(dest)
        return True
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, OSError) as exc:
        if tmp.exists():
            tmp.unlink()
        print(f"    [miss] {url} ({exc})")
        return False


def discover_geo_suppl_url(gse: str, target_filename: str) -> str | None:
    num = gse.upper().replace("GSE", "")
    pref = "GSEnnn" if len(num) <= 3 else f"GSE{num[:-3]}nnn"
    idx_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse.upper()}/suppl/"
    try:
        html = http_get_text(idx_url, timeout=20)
    except Exception:
        return None
    hrefs = re.findall(r'href="([^"]+)"', html, re.I)
    low_target = target_filename.lower()
    for h in hrefs:
        if urllib.parse.unquote(h).lower() == low_target:
            return idx_url + h
    # Fuzzy match ignoring .gz suffix or prefix
    stem = low_target.removesuffix(".gz")
    for h in hrefs:
        uh = urllib.parse.unquote(h).lower()
        if stem in uh and not uh.endswith("/"):
            return idx_url + h
    return None


def fetch_zenodo_files(record_id: str, data_dir: pathlib.Path, dry_run: bool) -> list[str]:
    api_url = f"https://zenodo.org/api/records/{record_id}"
    downloaded = []
    try:
        meta = json.loads(http_get_text(api_url, timeout=30))
    except Exception as exc:
        print(f"    [warn] Zenodo API {api_url} failed: {exc}")
        return downloaded
    for fobj in meta.get("files", []):
        key = fobj.get("key")
        dl = (fobj.get("links") or {}).get("self")
        if not key or not dl:
            continue
        dest = data_dir / key
        if dry_run:
            print(f"    [dry-run] Zenodo {record_id}: {dl} -> {dest}")
            downloaded.append(key)
        elif dest.exists() and dest.stat().st_size > 0:
            print(f"    [cached] {dest.name}")
            downloaded.append(key)
        else:
            print(f"    [fetch] {dl} -> {dest.name}")
            if download_file(dl, dest):
                downloaded.append(key)
    return downloaded


def fetch_inputs(entry: dict, data_root: pathlib.Path, tcga_dir: pathlib.Path, dry_run: bool) -> tuple[int, int]:
    pid = entry["pmcid"]
    data_dir = data_root / pid
    data_dir.mkdir(parents=True, exist_ok=True)
    ok_count = 0
    miss_count = 0

    for item in entry.get("expected_files", []):
        rel = item["file"]
        dest = (tcga_dir / pathlib.Path(rel).name) if rel.endswith("_clean.rds") else (data_dir / rel)
        if dest.exists() and dest.stat().st_size > 0:
            print(f"  [cached] {dest}")
            ok_count += 1
            continue
        urls = list(item.get("urls") or [])
        if dry_run:
            print(f"  [dry-run] {rel} -> {urls[0] if urls else 'NO_DIRECT_URL (check PMC/repo)'}")
            continue
        fetched = False
        for u in urls:
            print(f"  [fetch] {u}")
            if download_file(u, dest):
                fetched = True
                break
        if not fetched and entry.get("geo_accessions"):
            for gse in entry["geo_accessions"]:
                alt = discover_geo_suppl_url(gse, pathlib.Path(rel).name)
                if alt and alt not in urls:
                    print(f"  [fetch-geo-index] {alt}")
                    if download_file(alt, dest):
                        fetched = True
                        break
        if fetched:
            ok_count += 1
        else:
            miss_count += 1

    if miss_count > 0 and entry.get("zenodo_records"):
        for zid in entry["zenodo_records"]:
            fetch_zenodo_files(zid, data_dir, dry_run=dry_run)

    if entry.get("tcga_projects") and not dry_run:
        missing_tcga = [p for p in entry["tcga_projects"] if not (tcga_dir / f"{p}_clean.rds").exists()]
        if missing_tcga:
            print(
                f"  [info] Missing TCGA RDS ({', '.join(missing_tcga)}). Run:\n"
                f"         Rscript {ROOT / 'fetch_tcga_gdc.R'} {','.join(missing_tcga)} {tcga_dir}"
            )

    return ok_count, miss_count


def run_replay(entry: dict, data_root: pathlib.Path, out_root: pathlib.Path, tcga_dir: pathlib.Path, rscript: str, standardized: bool = False) -> int:
    pid = entry["pmcid"]
    script_path = ROOT / entry["portable_script"]
    data_dir = data_root / pid
    out_dir = out_root / pid
    out_dir.mkdir(parents=True, exist_ok=True)
    out_json = out_dir / f"replay_{pid}_out.json"

    env = os.environ.copy()
    env["DESEQ2_DATA_ROOT"] = str(data_root)
    env["DESEQ2_DATA_DIR"] = str(data_dir)
    env["DATA_DIR"] = str(data_dir)
    env[f"{pid}_DATA_DIR"] = str(data_dir)
    env["DESEQ2_OUT_ROOT"] = str(out_root)
    env["DESEQ2_TCGA_DIR"] = str(tcga_dir)
    env["TCGA_RDS_DIR"] = str(tcga_dir)

    if standardized:
        wrapper = ROOT / "run_standardized_replay.R"
        bundle_dir = out_root / "bundles" / pid
        fl = str(entry.get("expected_sig_flips", "NA") or "NA")
        rp = str(entry.get("expected_n_replaced", "NA") or "NA")
        cmd = [rscript, "--vanilla", str(wrapper), str(script_path), str(bundle_dir), fl, rp]
    else:
        cmd = [rscript, "--vanilla", str(script_path), str(data_dir), str(out_json)]
    print(f"  [run] {' '.join(cmd)}")
    proc = subprocess.run(cmd, env=env)
    if proc.returncode == 0:
        expected_flips = entry.get("expected_sig_flips")
        target = out_root / "bundles" / pid if standardized else out_dir
        print(f"  [done] exit=0 (audited n_sig_flips={expected_flips}; output dir={target})")
    else:
        print(f"  [fail] exit={proc.returncode}")
    return proc.returncode


def main() -> int:
    ap = argparse.ArgumentParser(description="Live-URL fetcher and portable replay runner")
    ap.add_argument("--list", action="store_true", help="List manifest summary and exit")
    ap.add_argument("--pmcid", nargs="+", help="One or more PMCIDs to fetch/run")
    ap.add_argument("--source", choices=["GEO", "TCGA_GDC", "ARRAYEXPRESS", "ZENODO", "GITHUB", "RECOUNT3", "PMC_OR_REPO_SUPPLEMENT"])
    ap.add_argument("--status", help="Filter by final_status (e.g. REPLAYED_SIG_FLIP)")
    ap.add_argument("--limit", type=int, default=0, help="Max studies to process")
    ap.add_argument("--data-root", type=pathlib.Path, default=DEFAULT_CACHE / "data")
    ap.add_argument("--out-root", type=pathlib.Path, default=DEFAULT_CACHE / "results")
    ap.add_argument("--tcga-dir", type=pathlib.Path, default=DEFAULT_CACHE / "tcga_clean_rds")
    ap.add_argument("--rscript", default="Rscript", help="Path to Rscript binary")
    ap.add_argument("--dry-run", action="store_true", help="Print resolved live URLs without downloading or running")
    ap.add_argument("--download-only", action="store_true", help="Download inputs without executing R")
    ap.add_argument("--run", action="store_true", help="Download inputs (if needed) and execute R replay")
    ap.add_argument("--standardized", action="store_true", help="Run via run_standardized_replay.R to emit deseq2_gene_table.tsv.gz + contrast.json")
    args = ap.parse_args()

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    entries = manifest["entries"]

    if args.list:
        print(f"Total portable replay scripts: {len(entries)}")
        for k, v in manifest["summary"]["by_source_type"].items():
            print(f"  {k:24s}: {v}")
        return 0

    sel = entries
    if args.pmcid:
        want = set(args.pmcid)
        sel = [e for e in sel if e["pmcid"] in want]
    if args.source:
        sel = [e for e in sel if e["source_type"] == args.source]
    if args.status:
        sel = [e for e in sel if e.get("final_status") == args.status]
    if args.limit > 0:
        sel = sel[: args.limit]

    if not sel:
        print("No matching studies found in manifest.")
        return 1

    rc_any = 0
    for e in sel:
        print(f"=== {e['pmcid']} [{e['source_type']} | {e.get('final_status', '')}] ===")
        print(f"  PMC: {e['pmc_url']}")
        if e.get("doi"):
            print(f"  DOI: https://doi.org/{e['doi']}")
        fetch_inputs(e, args.data_root.resolve(), args.tcga_dir.resolve(), dry_run=args.dry_run)
        if args.run and not args.dry_run and not args.download_only:
            rc = run_replay(e, args.data_root.resolve(), args.out_root.resolve(), args.tcga_dir.resolve(), args.rscript, standardized=args.standardized)
            if rc != 0:
                rc_any = rc
    return rc_any


if __name__ == "__main__":
    raise SystemExit(main())
