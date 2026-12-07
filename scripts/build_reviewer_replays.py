#!/usr/bin/env python3
"""
Generate portable, reviewer-runnable side-by-side replay scripts in reviewer_replays/
from the verbatim archived scripts in replays/ without modifying any original file.

Outputs (all inside release_alltime_2017_2026/reviewer_replays/):
  - replays/<PMCID>/replay_<PMCID>.R   (205 portable scripts with zero /home/ paths)
  - manifest.json & manifest.csv       (live public URLs, accessions, expected files)
  - fetch_and_run.py                   (standalone live-URL downloader + R runner)
  - fetch_tcga_gdc.R                   (live NCI GDC fetcher for TCGA *_clean.rds)
  - README.md                          (reviewer quick-start & source coverage)
"""

from __future__ import annotations

import csv
import json
import pathlib
import re
import subprocess
import sys
from collections import Counter

RELEASE_DIR = pathlib.Path(__file__).resolve().parent.parent
VERBATIM_DIR = RELEASE_DIR / "replays"
OUT_ROOT = RELEASE_DIR / "reviewer_replays"
OUT_REPLAYS = OUT_ROOT / "replays"

LIVE_JSON = RELEASE_DIR / "data" / "live_replayed_studies.json"
MASTER_CSV = RELEASE_DIR / "data" / "master_meta_analysis.csv"


def geo_series_prefix(gse: str) -> str:
    num = gse.upper().replace("GSE", "")
    if len(num) <= 3:
        return "GSEnnn"
    return f"GSE{num[:-3]}nnn"


def geo_urls_for_file(gse: str, filename: str) -> list[str]:
    gse = gse.upper()
    pref = geo_series_prefix(gse)
    fn = filename.strip()
    urls = []
    if "series_matrix" in fn.lower():
        urls.append(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse}/matrix/{fn}")
    elif "_NCBI.tsv.gz" in fn or "_raw_counts_GRCh" in fn or "_raw_counts_GRCm" in fn:
        urls.append(
            f"https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&acc={gse}&file={fn}"
        )
        urls.append(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse}/suppl/{fn}")
    else:
        urls.append(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{pref}/{gse}/suppl/{fn}")
    return urls


def extract_metadata_maps() -> tuple[dict[str, dict], dict[str, str]]:
    meta: dict[str, dict] = {}
    notes_by_id: dict[str, str] = {}

    if MASTER_CSV.exists():
        with MASTER_CSV.open(encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                pid = (row.get("pmcid") or "").strip()
                if pid:
                    meta[pid] = row
                    notes_by_id[pid] = row.get("notes") or ""

    if LIVE_JSON.exists():
        live = json.loads(LIVE_JSON.read_text(encoding="utf-8"))
        if isinstance(live, list):
            for row in live:
                pid = (row.get("pmcid") or "").strip()
                if pid:
                    if pid not in meta:
                        meta[pid] = row
                    else:
                        for k, v in row.items():
                            if v not in (None, "") and not meta[pid].get(k):
                                meta[pid][k] = v
                    if row.get("notes"):
                        notes_by_id[pid] = (notes_by_id.get(pid, "") + " " + str(row["notes"])).strip()

    # Also harvest exact per-PMCID provenance URLs/accessions from frozen ledger JSONs inside data/
    ledger_paths = [
        RELEASE_DIR / "data" / "census_alltime_master_ledger.json",
        RELEASE_DIR / "data" / "census_3yr_master_ledger.json",
        RELEASE_DIR / "data" / "census_417_master_ledger.json",
        RELEASE_DIR / "data" / "followup_master_ledger.json",
        *sorted((RELEASE_DIR / "data" / "wave5_batch_results").glob("*.json")),
    ]

    def _walk_ledger(obj: object) -> None:
        if isinstance(obj, dict):
            pid = obj.get("pmcid") or obj.get("id")
            if isinstance(pid, str) and (pid.startswith("PMC") or pid.startswith("PMID")):
                # Keep only provenance fields (skip huge nested gene lists)
                snippets = []
                for fk in ("accessions", "accessions_checked", "data_source", "source_url", "repo_url",
                           "github_url", "zenodo_url", "verification_evidence", "notes", "remote_inputs",
                           "download_url", "supp_url"):
                    v = obj.get(fk)
                    if v:
                        snippets.append(json.dumps(v) if not isinstance(v, str) else v)
                if snippets:
                    notes_by_id[pid] = (notes_by_id.get(pid, "") + " " + " ".join(snippets)).strip()
            for v in obj.values():
                if isinstance(v, (dict, list)):
                    _walk_ledger(v)
        elif isinstance(obj, list):
            for x in obj:
                if isinstance(x, (dict, list)):
                    _walk_ledger(x)

    for lp in ledger_paths:
        if lp.exists():
            try:
                _walk_ledger(json.loads(lp.read_text(encoding="utf-8")))
            except Exception:
                pass

    return meta, notes_by_id


def extract_expected_files(script_text: str) -> list[str]:
    files: list[str] = []
    seen = set()
    # Match quoted filenames with common data extensions inside file.path(...) or read.*(...)
    ext_pat = re.compile(
        r'["\']([A-Za-z0-9_.\-/]+\.(?:txt|tsv|csv|tar|gz|zip|rds|rda|rdata|xlsx|xls|mtx|h5|h5ad|bed|gmt|sdrf\.txt|tab|counts|dat|json))["\']',
        re.I,
    )
    for m in ext_pat.finditer(script_text):
        val = m.group(1)
        low = val.lower()
        # Skip output JSONs and /home/ absolute paths (handled separately)
        if val.startswith("/") or val.startswith("http"):
            continue
        if low.endswith(".json") and ("replay_" in low or "result" in low or "_out" in low):
            continue
        if val not in seen:
            seen.add(val)
            files.append(val)
    # Also check quoted /home/... paths pointing directly to a specific input file
    abs_file_pat = re.compile(
        r'["\'](/home/[^"\']+\.(?:txt|tsv|csv|tar|gz|zip|rds|rda|rdata|xlsx|xls|mtx|h5|h5ad|tab))["\']',
        re.I,
    )
    for m in abs_file_pat.finditer(script_text):
        p = m.group(1)
        base = pathlib.Path(p).name
        if base not in seen:
            seen.add(base)
            files.append(base)
    return files


def extract_accessions_and_urls(pid: str, script_text: str, extra_text: str) -> dict:
    blob = script_text + "\n" + extra_text
    gses = sorted(set(m.upper() for m in re.findall(r"\bGSE\d{4,}\b", blob, re.I)))
    emtabs = sorted(set(m.upper() for m in re.findall(r"\bE-MTAB-\d+\b", blob, re.I)))
    prjs = sorted(set(m.upper() for m in re.findall(r"\b(?:PRJNA|PRJEB|SRP|ERP)\d+\b", blob, re.I)))
    zenodos = sorted(
        set(
            re.findall(r"zenodo\.org/records?/(\d+)", blob, re.I)
            + re.findall(r"10\.5281/zenodo\.(\d+)", blob, re.I)
            + re.findall(r"\bZenodo\s+(?:record\s+)?(\d{6,})\b", blob, re.I)
        )
    )
    githubs = sorted(
        set(
            m.rstrip(".,;)\"'")
            for m in re.findall(r"https?://github\.com/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+", blob, re.I)
        )
    )
    # Also capture bare github.com/owner/repo
    for m in re.findall(r"(?<![/:])github\.com/([A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+)", blob, re.I):
        u = "https://github.com/" + m.rstrip(".,;)\"'")
        if u not in githubs:
            githubs.append(u)
    other_urls = sorted(
        set(
            m.rstrip(".,;)\"'")
            for m in re.findall(r"https?://[^\s\"'<>)\]]+", blob, re.I)
            if "github.com" not in m.lower()
        )
    )
    tcga_projects = sorted(
        set(re.findall(r"\b([A-Z]{2,5})_clean\.rds\b", script_text))
        | set(re.findall(r"TCGA_([A-Z]{2,5})_counts\.rds", script_text))
    )
    uses_tcga = bool(tcga_projects) or ("tcga_clean_rds" in script_text.lower())

    expected_files = extract_expected_files(script_text)
    resolved_files = []
    for fn in expected_files:
        base = pathlib.Path(fn).name
        candidates: list[str] = []
        # 1. File explicitly names a GSE
        fm = re.search(r"(GSE\d{4,})", base, re.I)
        if fm:
            candidates.extend(geo_urls_for_file(fm.group(1), base))
        elif base.lower() == "homo_sapiens.gene_info.gz":
            candidates.append("https://ftp.ncbi.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz")
        elif emtabs and ("emtab" in base.lower() or "e-mtab" in base.lower() or "sdrf" in base.lower() or base == "counts.txt"):
            acc = emtabs[0]
            biostudies_fn = base.replace("EMTAB3929_sdrf.txt", "E-MTAB-3929.sdrf.txt").replace("EMTAB3929_counts.txt", "counts.txt")
            candidates.append(f"https://www.ebi.ac.uk/biostudies/files/{acc}/{biostudies_fn}")
        elif len(gses) == 1 and not base.endswith("_clean.rds") and (
            re.match(r"^(?:GSE|GSM)\d+", base, re.I)
            or "series_matrix" in base.lower()
            or "_raw_counts_grc" in base.lower()
            or "_ncbi.tsv.gz" in base.lower()
        ):
            candidates.extend(geo_urls_for_file(gses[0], base))
        resolved_files.append({"file": fn, "urls": candidates})

    # Classify primary public source
    if uses_tcga and not gses:
        src_type = "TCGA_GDC"
    elif gses:
        src_type = "GEO"
    elif emtabs:
        src_type = "ARRAYEXPRESS"
    elif zenodos:
        src_type = "ZENODO"
    elif githubs:
        src_type = "GITHUB"
    elif "recount3" in blob.lower():
        src_type = "RECOUNT3"
    else:
        src_type = "PMC_OR_REPO_SUPPLEMENT"

    return {
        "source_type": src_type,
        "geo_accessions": gses,
        "arrayexpress_accessions": emtabs,
        "sra_bioproject": prjs,
        "zenodo_records": zenodos,
        "github_repos": githubs,
        "tcga_projects": tcga_projects,
        "other_urls": other_urls[:10],
        "expected_files": resolved_files,
        "geo_ftp_dirs": [
            f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_series_prefix(g)}/{g}/suppl/"
            for g in gses
        ],
        "zenodo_api_urls": [f"https://zenodo.org/api/records/{z}" for z in zenodos],
    }


def rewrite_script_portable(pid: str, raw_text: str) -> str:
    """Replace all hardcoded /home/... paths with portable env/relative paths."""

    def repl_quoted(match: re.Match) -> str:
        quote = match.group(1)
        path_str = match.group(2)
        low = path_str.lower()

        # 1. TCGA clean RDS directory or specific file
        if "tcga_clean_rds" in low or "tcga_rds" in low:
            tail = re.split(r"tcga_(?:clean_)?rds/?", path_str, maxsplit=1, flags=re.I)[1]
            if not tail:
                return 'Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds")'
            return f'file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "{tail}")'

        if "tcga_mastercalls.abs_tables" in low:
            base = pathlib.Path(path_str).name
            return f'file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "{base}")'

        # 2. Output JSON / output directory
        if (
            low.endswith(".json")
            or "/results/" in low
            or low.endswith("/results")
            or "/out/" in low
            or "_out.json" in low
        ):
            base = pathlib.Path(path_str).name
            if base.endswith(".json"):
                return f'file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "{pid}", "{base}")'
            return f'file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "{pid}")'

        # 3. Path containing the paper's own PMCID
        if pid in path_str:
            after = path_str.split(pid, 1)[1].lstrip("/")
            if not after:
                return f'file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "{pid}")'
            return f'file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "{pid}", "{after}")'

        # 4. Known misc paths (repos/, recount3, shared gene_info, batch subdir)
        if "/repos/" in path_str:
            after = "repos/" + path_str.split("/repos/", 1)[1].lstrip("/")
            return f'file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "{pid}", "{after}")'

        base = pathlib.Path(path_str).name
        return f'file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "{pid}", "{base}")'

    out_lines: list[str] = []
    # Add portable header banner after shebang (if present)
    raw_lines = raw_text.splitlines()
    banner = [
        "# ---------------------------------------------------------------------------",
        f"# Portable Reviewer Replay Script ({pid})",
        "# Generated side-by-side from archived replays/ without modifying audit logic.",
        "# Configure directories via CLI args (data_dir, out_json) or env vars:",
        "#   DESEQ2_DATA_ROOT (default: ./data)",
        "#   DESEQ2_OUT_ROOT  (default: ./results)",
        "#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)",
        "# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid " + pid,
        "# ---------------------------------------------------------------------------",
    ]
    start_idx = 0
    if raw_lines and raw_lines[0].startswith("#!"):
        out_lines.append(raw_lines[0])
        start_idx = 1
    out_lines.extend(banner)

    quoted_home_pat = re.compile(r'(["\'])(/home/[^"\']+)\1')
    host_pat = re.compile(r"\bsmith@atrium\b|\batrium-agents\b")
    for ln in raw_lines[start_idx:]:
        if "/home/" not in ln:
            if ln.lstrip().startswith("#") and host_pat.search(ln):
                ln = host_pat.sub("compute-host", ln)
            out_lines.append(ln)
            continue
        if ln.lstrip().startswith("#"):
            # Scrub hardcoded machine paths and internal hostnames from comments while keeping meaning intact
            cleaned = re.sub(r"/home/[A-Za-z0-9_.\-/]+", "<DATA_DIR>", ln)
            cleaned = host_pat.sub("compute-host", cleaned)
            out_lines.append(cleaned)
            continue
        # Handle Sys.getenv("VAR", unset = "/home/...") or Sys.getenv("VAR", "/home/...") cleanly
        new_ln = quoted_home_pat.sub(repl_quoted, ln)
        # Also scrub /home/... embedded inside log/cat strings (e.g. cat("Saved /home/.../out.json\n"))
        if "/home/" in new_ln:
            new_ln = re.sub(r"/home/[A-Za-z0-9_.\-/]+/([^/\"'\\\s]+)", r"./results/" + pid + r"/\1", new_ln)
        out_lines.append(new_ln)

    # Ensure output directory exists before write_json / writeLines
    joined = "\n".join(out_lines) + "\n"
    if "out_json" in joined and "dir.create(dirname(out_json)" not in joined:
        joined = re.sub(
            r"(?m)^(\s*)((?:jsonlite::)?write_json\s*\([^)]*out_json|writeLines\s*\([^)]*out_json|cat\s*\([^)]*out_json)",
            r"\1dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)\n\1\2",
            joined,
            count=1,
        )
    elif 'DESEQ2_OUT_ROOT' in joined and 'dir.create(' not in joined:
        joined = re.sub(
            r'(?m)^(\s*)((?:jsonlite::)?write_json\s*\([^\n]*DESEQ2_OUT_ROOT)',
            rf'\1dir.create(file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "{pid}"), recursive = TRUE, showWarnings = FALSE)\n\1\2',
            joined,
            count=1,
        )
    return joined


def write_fetch_and_run() -> None:
    code = r'''#!/usr/bin/env python3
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
'''
    p = OUT_ROOT / "fetch_and_run.py"
    p.write_text(code, encoding="utf-8")
    p.chmod(0o755)


def write_fetch_tcga_r() -> None:
    code = '''#!/usr/bin/env Rscript
# Fetch live TCGA STAR raw integer counts from NCI GDC via TCGAbiolinks
# and save <PROJECT>_clean.rds into the target directory for portable reviewer replays.
#
# Usage:
#   Rscript reviewer_replays/fetch_tcga_gdc.R BRCA,LUAD,KIRC ./reviewer_replays/cache/tcga_clean_rds

suppressPackageStartupMessages({
  if (!requireNamespace("TCGAbiolinks", quietly = TRUE) ||
      !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Install Bioconductor packages TCGAbiolinks and SummarizedExperiment first.")
  }
  library(TCGAbiolinks)
  library(SummarizedExperiment)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript fetch_tcga_gdc.R <PROJECT1,PROJECT2,...> [out_dir]")
}
projects <- strsplit(args[1], ",", fixed = TRUE)[[1]]
out_dir <- if (length(args) >= 2) args[2] else Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
gdc_cache <- file.path(out_dir, "GDCdata")
dir.create(gdc_cache, recursive = TRUE, showWarnings = FALSE)

for (proj in projects) {
  proj <- toupper(trimws(proj))
  out_rds <- file.path(out_dir, paste0(proj, "_clean.rds"))
  if (file.exists(out_rds)) {
    message("[cached] ", out_rds)
    next
  }
  message("[GDC query] TCGA-", proj)
  q <- GDCquery(
    project = paste0("TCGA-", proj),
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts"
  )
  GDCdownload(q, directory = gdc_cache)
  se <- GDCprepare(q, directory = gdc_cache)
  cnt <- assay(se, "unstranded")
  storage.mode(cnt) <- "integer"
  meta <- as.data.frame(colData(se))
  row_df <- as.data.frame(rowData(se))
  obj <- list(
    counts = cnt,
    sample_meta = meta,
    gene_info = row_df,
    colData = meta,
    rowData = row_df,
    project = paste0("TCGA-", proj)
  )
  saveRDS(obj, out_rds)
  message("[saved] ", out_rds, " (", nrow(cnt), " genes x ", ncol(cnt), " samples)")
}
'''
    p = OUT_ROOT / "fetch_tcga_gdc.R"
    p.write_text(code, encoding="utf-8")
    p.chmod(0o755)


def main() -> int:
    meta_map, notes_map = extract_metadata_maps()
    OUT_REPLAYS.mkdir(parents=True, exist_ok=True)

    verbatim_scripts = sorted(VERBATIM_DIR.glob("*/*.R"))
    entries = []
    source_counts: Counter = Counter()
    with_direct_url = 0
    total_direct_files = 0
    total_expected_files = 0
    leaked_home = []

    for src in verbatim_scripts:
        pid = src.parent.name
        raw = src.read_text(encoding="utf-8", errors="ignore")
        portable = rewrite_script_portable(pid, raw)
        if "/home/" in portable:
            leaked_home.append(pid)

        dst_dir = OUT_REPLAYS / pid
        dst_dir.mkdir(parents=True, exist_ok=True)
        dst = dst_dir / src.name
        dst.write_text(portable, encoding="utf-8")

        m = meta_map.get(pid, {})
        acc = extract_accessions_and_urls(pid, raw, notes_map.get(pid, ""))
        source_counts[acc["source_type"]] += 1

        exp_files = acc["expected_files"]
        total_expected_files += len(exp_files)
        n_direct = sum(1 for x in exp_files if x["urls"])
        total_direct_files += n_direct
        if n_direct > 0 or acc["geo_accessions"] or acc["zenodo_records"] or acc["github_repos"] or acc["tcga_projects"]:
            with_direct_url += 1

        entries.append(
            {
                "pmcid": pid,
                "final_status": m.get("final_status", ""),
                "journal": m.get("journal", ""),
                "pub_year": m.get("pub_year", ""),
                "doi": m.get("doi", ""),
                "pmc_url": f"https://pmc.ncbi.nlm.nih.gov/articles/{pid}/" if pid.startswith("PMC") else "",
                "verbatim_script": f"replays/{pid}/{src.name}",
                "portable_script": f"replays/{pid}/{src.name}",
                "expected_sig_flips": m.get("n_sig_flips", ""),
                "expected_sig_delta_ge_1": m.get("n_sig_delta_ge_1", ""),
                "expected_n_replaced": m.get("n_replaced", ""),
                **acc,
            }
        )

    assert not leaked_home, f"Hardcoded /home/ remained in: {leaked_home}"

    summary = {
        "total_scripts": len(entries),
        "scripts_with_public_source_pointer": with_direct_url,
        "total_expected_input_files": total_expected_files,
        "direct_resolved_input_files": total_direct_files,
        "by_source_type": dict(source_counts.most_common()),
    }
    manifest = {"summary": summary, "entries": entries}
    (OUT_ROOT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    with (OUT_ROOT / "manifest.csv").open("w", encoding="utf-8", newline="") as f:
        cols = [
            "pmcid",
            "final_status",
            "source_type",
            "doi",
            "pmc_url",
            "geo_accessions",
            "arrayexpress_accessions",
            "zenodo_records",
            "github_repos",
            "tcga_projects",
            "n_expected_files",
            "n_direct_urls",
            "portable_script",
        ]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for e in entries:
            w.writerow(
                {
                    "pmcid": e["pmcid"],
                    "final_status": e["final_status"],
                    "source_type": e["source_type"],
                    "doi": e["doi"],
                    "pmc_url": e["pmc_url"],
                    "geo_accessions": ";".join(e["geo_accessions"]),
                    "arrayexpress_accessions": ";".join(e["arrayexpress_accessions"]),
                    "zenodo_records": ";".join(e["zenodo_records"]),
                    "github_repos": ";".join(e["github_repos"]),
                    "tcga_projects": ";".join(e["tcga_projects"]),
                    "n_expected_files": len(e["expected_files"]),
                    "n_direct_urls": sum(1 for x in e["expected_files"] if x["urls"]),
                    "portable_script": e["portable_script"],
                }
            )

    write_fetch_and_run()
    write_fetch_tcga_r()
    # Copy standardized bundle exporter & wrapper into reviewer_replays/ so reviewers can emit uniform gene tables
    import shutil
    for helper in ("export_replay_bundle.R", "run_standardized_replay.R"):
        src_h = RELEASE_DIR / "scripts" / helper
        if src_h.exists():
            shutil.copy2(src_h, OUT_ROOT / helper)

    # Write reviewer README.md (zero em-dashes!)
    src_rows = "\n".join(f"| `{k}` | {v} |" for k, v in source_counts.most_common())
    readme = f"""# Portable Reviewer Replay Package (Live Public URLs)

This folder sits **side by side** with the untouched verbatim audit archive (`../replays/`). Every one of the `{len(entries)}` R replay scripts here preserves the exact DESeq2, apeglm/normal, limma, and edgeR analysis code while removing all hardcoded machine paths (`/home/...`) and wiring inputs to portable directories plus live public data URLs.

## Quick Start

```bash
# 1. Inspect manifest & public source breakdown
python3 reviewer_replays/fetch_and_run.py --list

# 2. Dry-run resolved live URLs for any paper (no download)
python3 reviewer_replays/fetch_and_run.py --pmcid PMC10709367 --dry-run

# 3. Download live public inputs from NCBI GEO / BioStudies / Zenodo and run the R replay
python3 reviewer_replays/fetch_and_run.py --pmcid PMC10709367 --run

# 4. Run in standardized export mode (emits uniform deseq2_gene_table.tsv.gz + contrast.json)
python3 reviewer_replays/fetch_and_run.py --pmcid PMC10709367 --run --standardized

# 5. For TCGA studies, materialize clean raw STAR counts directly from NCI GDC
Rscript reviewer_replays/fetch_tcga_gdc.R BRCA,LUAD,KIRC reviewer_replays/cache/tcga_clean_rds
```

## Public Source Coverage (`{len(entries)}` Portable Scripts)

| Source Type | Scripts |
| :--- | ---: |
{src_rows}

- **Zero hardcoded `/home/` paths** across all `{len(entries)}` portable R scripts (`replays/<PMCID>/replay_<PMCID>.R`).
- **`{with_direct_url} / {len(entries)}`** scripts carry machine-readable public source pointers (NCBI GEO FTP/HTTPS URLs, NCI GDC TCGA project codes, ArrayExpress/BioStudies accessions, Zenodo record APIs, or GitHub repos) in `manifest.json` & `manifest.csv`.
- **Supplementary / publisher-hosted files:** Papers whose count tables live as publisher supplementary files (`PMC_OR_REPO_SUPPLEMENT`) include their live `pmc_url` and `doi` in `manifest.json` so reviewers can fetch the exact supplementary table directly from PMC or the journal page and drop it into `reviewer_replays/cache/data/<PMCID>/`.
- **Wave 1 flagship cohorts (`14` studies):** The `14` initial Part 1 flagship cohorts (`W1_original`) were audited in the initial release (`10.5281/zenodo.24589134`) rather than standalone sweep scripts; their full genome-wide corrected DESeq2 tables are archived directly in `../corrected_tables/`.

## Environment Variables Supported by Every Portable Script

- `DESEQ2_DATA_ROOT`: Base directory containing per-study `<PMCID>/` input folders (default `./data`).
- `DESEQ2_OUT_ROOT`: Base directory for JSON replay outputs (default `./results`).
- `DESEQ2_TCGA_DIR`: Directory containing `<PROJECT>_clean.rds` files fetched via `fetch_tcga_gdc.R` (default `./data/tcga_clean_rds`).

## Verbatim Provenance

The original untouched scripts executed during the audit remain archived in `../replays/` for full forensic traceability. Regenerate this entire folder deterministically at any time with:

```bash
python3 scripts/build_reviewer_replays.py
```
"""
    (OUT_ROOT / "README.md").write_text(readme, encoding="utf-8")

    print(f"Built reviewer_replays/: {len(entries)} portable scripts, 0 /home/ paths.")
    print("Summary:", json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
