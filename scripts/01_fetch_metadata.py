"""
Step 01 - Fetch run metadata for both datasets from the ENA Portal API.

Output (one table per dataset):
    data/metadata/<dataset>_runs.tsv

Run from VS Code (project root):
    python scripts\01_fetch_metadata.py
"""
import io
import sys

import pandas as pd
import requests

from common import load_config, project_path

ENA_FILEREPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS = [
    "run_accession", "sample_accession", "sample_alias", "library_name",
    "instrument_platform", "instrument_model", "library_layout",
    "read_count", "base_count", "fastq_ftp", "fastq_bytes", "fastq_md5",
]


def fetch_runs(accession: str) -> pd.DataFrame:
    params = {
        "accession": accession,
        "result": "read_run",
        "fields": ",".join(FIELDS),
        "format": "tsv",
        "limit": 0,  # 0 = return all runs
    }
    resp = requests.get(ENA_FILEREPORT, params=params, timeout=120)
    resp.raise_for_status()
    df = pd.read_csv(io.StringIO(resp.text), sep="\t")
    if df.empty:
        sys.exit(f"No runs returned for {accession}")
    # Sample-name prefix (e.g. 'SS', 'RD') helps us find septic vs healthy groups on Day 2
    df["alias_prefix"] = df["sample_alias"].astype(str).str.split("-").str[0]
    df["fastq_mb"] = df["fastq_bytes"].astype(str).apply(
        lambda s: round(sum(int(x) for x in s.split(";") if x.isdigit()) / 1e6, 2)
    )
    return df


def summarise(name: str, df: pd.DataFrame) -> None:
    print(f"\n=== {name}: {len(df)} runs, {df['sample_alias'].nunique()} samples ===")
    print(f"Platform(s): {', '.join(df['instrument_platform'].unique())}")
    print(f"Layout(s):   {', '.join(df['library_layout'].unique())}")
    print(f"Total size:  {df['fastq_mb'].sum() / 1000:.2f} GB")
    print(f"Reads/run:   min {df['read_count'].min():,}  "
          f"median {int(df['read_count'].median()):,}  max {df['read_count'].max():,}")
    print("Runs per sample-name prefix (top 10):")
    print(df["alias_prefix"].value_counts().head(10).to_string())


def main() -> None:
    cfg = load_config()
    out_dir = project_path(cfg["paths"]["metadata"])
    for name, info in cfg["datasets"].items():
        print(f"Fetching {name} ({info['accession']}) ...")
        df = fetch_runs(info["accession"])
        out_file = out_dir / f"{name}_runs.tsv"
        df.to_csv(out_file, sep="\t", index=False)
        summarise(name, df)
        print(f"Saved: {out_file}")


if __name__ == "__main__":
    main()
