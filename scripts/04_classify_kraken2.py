"""
Step 04 - Taxonomic classification with Kraken2 (run on Google Colab / Linux).

For every FASTQ file of a dataset, writes a Kraken2 report with minimizer data
(distinct minimizers help separate real taxa from spurious hits in step 06):
    results/classification/kraken2/<dataset>/<run>.k2report

and a per-sample overview:
    results/classification/<dataset>_classification_summary.tsv
        reads, % classified, % human, % bacteria, % fungi, % viruses

Usage:
    python scripts/04_classify_kraken2.py --dataset karius --threads 2
    python scripts/04_classify_kraken2.py --dataset albertsen_nanopore --threads 2
"""
import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

from common import ROOT, load_config, project_path
from kraken_report import read_report


def summarise(report: Path) -> dict:
    df = read_report(report)
    total = int(df["clade_reads"].sum() if df.empty else df.loc[df["taxid"].isin([0, 1]), "clade_reads"].sum())

    def clade(taxid: int) -> int:
        hit = df.loc[df["taxid"] == taxid, "clade_reads"]
        return int(hit.iloc[0]) if not hit.empty else 0

    unclassified = clade(0)
    pct = lambda n: round(100 * n / total, 2) if total else 0.0
    return {
        "reads": total,
        "pct_classified": pct(total - unclassified),
        "pct_human": pct(clade(9606)),
        "pct_bacteria": pct(clade(2)),
        "pct_fungi": pct(clade(4751)),
        "pct_viruses": pct(clade(10239)),
    }


def main() -> None:
    cfg = load_config()
    ccfg = cfg["classification"]
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--db", default=ccfg["kraken_db_dir"], help="Kraken2 database folder")
    ap.add_argument("--kraken2", default=ccfg["kraken2_bin"], help="Path to the kraken2 executable")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 2)
    ap.add_argument("--confidence", type=float, default=ccfg["confidence"])
    args = ap.parse_args()

    kraken2 = args.kraken2 if Path(args.kraken2).exists() else shutil.which("kraken2")
    if not kraken2:
        sys.exit("kraken2 not found. On Colab, run the install cell of colab/run_classification.ipynb first.")
    if not (Path(args.db) / "hash.k2d").exists():
        sys.exit(f"No Kraken2 database in {args.db} (hash.k2d missing).")

    files = sorted((ROOT / cfg["paths"]["raw_reads"] / args.dataset).glob("*.fastq.gz"))
    if not files:
        sys.exit("No FASTQ files found. Run scripts/02_download_reads.py first.")

    rep_dir = project_path(f"{cfg['paths']['results']}/classification/kraken2/{args.dataset}")
    rows = []
    for i, fq in enumerate(files, 1):
        run = fq.name.split(".")[0].split("_")[0]
        report = rep_dir / f"{run}.k2report"
        print(f"[{i}/{len(files)}] {run}: kraken2 ...", flush=True)
        cmd = [
            kraken2, "--db", args.db, "--threads", str(args.threads),
            "--confidence", str(args.confidence),
            "--report", str(report), "--report-minimizer-data",
            "--output", os.devnull,   # per-read output not needed; reports hold the counts
            str(fq),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            sys.exit(f"kraken2 failed for {run}:\n{res.stderr}")
        rows.append({"run_accession": run, **summarise(report)})
        print("    " + res.stderr.strip().splitlines()[-1] if res.stderr.strip() else "")

    summary = pd.DataFrame(rows)
    sel_file = ROOT / cfg["paths"]["metadata"] / "selected_samples.tsv"
    if args.dataset == "karius" and sel_file.exists():
        labels = pd.read_csv(sel_file, sep="\t")[["run_accession", "group", "pathogen"]]
        summary = labels.merge(summary, on="run_accession", how="right")
    out = project_path(f"{cfg['paths']['results']}/classification") / f"{args.dataset}_classification_summary.tsv"
    summary.to_csv(out, sep="\t", index=False)
    print("\n" + summary.to_string(index=False))
    print(f"\nReports: {rep_dir.relative_to(ROOT)}\nSummary: {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
