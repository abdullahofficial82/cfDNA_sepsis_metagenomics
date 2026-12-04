"""
Step 02 - Download FASTQ files from ENA and check their MD5 checksums.

Usage (from the project root):
    # Bonus dataset: all Albertsen Nanopore runs (very small, < 1 MB total)
    python scripts/02_download_reads.py --dataset albertsen_nanopore --all

    # Specific runs (used on Day 2 for the selected Karius samples)
    python scripts/02_download_reads.py --dataset karius --runs SRR8288586 SRR8288617

    # Runs listed in a file (one run accession per line, or a TSV with a run_accession column)
    python scripts/02_download_reads.py --dataset karius --runs-file data/metadata/selected_samples.tsv

Files already downloaded with a correct checksum are skipped, so it is safe to re-run.
Failed downloads are retried up to 5 times (HTTPS, then FTP), with growing pauses.
Output: data/raw/<dataset>/<run>.fastq.gz
"""
import argparse
import hashlib
import shutil
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd
import requests

from common import ROOT, load_config, project_path


def md5sum(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def _fetch_https(path: str, tmp: Path) -> None:
    with requests.get("https://" + path, stream=True, timeout=(30, 300)) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for block in r.iter_content(1 << 20):
                fh.write(block)


def _fetch_ftp(path: str, tmp: Path) -> None:
    with urllib.request.urlopen("ftp://" + path, timeout=300) as r, open(tmp, "wb") as fh:
        shutil.copyfileobj(r, fh, 1 << 20)


def download(path: str, dest: Path, attempts: int = 5) -> None:
    """Download an ENA file, retrying with growing pauses.

    ENA often refuses connections when many requests arrive quickly
    ("Connection refused" / "connection reset"), so each attempt tries HTTPS
    and then plain FTP, and waits longer before the next attempt.
    """
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err = None
    for attempt in range(1, attempts + 1):
        for fetch in (_fetch_https, _fetch_ftp):
            try:
                fetch(path, tmp)
                tmp.replace(dest)
                return
            except Exception as err:  # network errors differ between HTTPS and FTP
                last_err = err
        if attempt < attempts:
            wait = 15 * attempt
            print(f"retry in {wait}s ...", end=" ", flush=True)
            time.sleep(wait)
    raise ConnectionError(f"{type(last_err).__name__}: {last_err}")


def read_run_list(args) -> list[str] | None:
    if args.all:
        return None
    if args.runs:
        return args.runs
    path = Path(args.runs_file)
    if not path.is_absolute():
        path = ROOT / path
    if path.suffix == ".tsv":
        return pd.read_csv(path, sep="\t")["run_accession"].tolist()
    return [line.strip() for line in path.read_text().splitlines() if line.strip()]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True, help="Dataset name from config.yaml (karius / albertsen_nanopore)")
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--all", action="store_true", help="Download every run of the dataset")
    group.add_argument("--runs", nargs="+", help="Run accessions to download")
    group.add_argument("--runs-file", help="File with run accessions")
    args = ap.parse_args()

    cfg = load_config()
    meta_file = ROOT / cfg["paths"]["metadata"] / f"{args.dataset}_runs.tsv"
    if not meta_file.exists():
        sys.exit(f"Metadata not found: {meta_file}\nRun scripts/01_fetch_metadata.py first.")
    meta = pd.read_csv(meta_file, sep="\t").set_index("run_accession")

    runs = read_run_list(args)
    if runs is None:
        runs = meta.index.tolist()
    if args.dataset == "karius" and args.all:
        sys.exit("Refusing to download all ~960 Karius runs (~24 GB). Select runs with --runs or --runs-file.")

    missing = [r for r in runs if r not in meta.index]
    if missing:
        sys.exit(f"Not in metadata: {', '.join(missing)}")

    out_dir = project_path(f"{cfg['paths']['raw_reads']}/{args.dataset}")
    total_mb = meta.loc[runs, "fastq_mb"].sum()
    print(f"Downloading {len(runs)} run(s), ~{total_mb:.1f} MB, to {out_dir}")

    failed = []
    for i, run in enumerate(runs, 1):
        row = meta.loc[run]
        urls = str(row["fastq_ftp"]).split(";")
        md5s = str(row["fastq_md5"]).split(";")
        for url, expected in zip(urls, md5s):
            dest = out_dir / url.rsplit("/", 1)[-1]
            if dest.exists() and md5sum(dest) == expected:
                print(f"[{i}/{len(runs)}] {dest.name}: already present, OK")
                continue
            print(f"[{i}/{len(runs)}] {dest.name}: downloading ...", end=" ", flush=True)
            try:
                download(url, dest)
            except ConnectionError as err:
                print(f"FAILED ({err})")
                failed.append(dest.name)
                continue
            ok = md5sum(dest) == expected
            print("OK" if ok else "CHECKSUM MISMATCH")
            if not ok:
                failed.append(dest.name)
            time.sleep(1)  # be gentle with the ENA server

    if failed:
        sys.exit(f"\n{len(failed)} file(s) failed: {', '.join(failed)} - re-run the same command to retry.")
    print("\nAll downloads complete and verified.")


if __name__ == "__main__":
    main()
