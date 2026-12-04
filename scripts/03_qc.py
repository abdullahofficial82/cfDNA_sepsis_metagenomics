"""
Step 03 - Read quality control in pure Python (works on Windows; no fastp/FastQC needed).

For every FASTQ file of a dataset it reports:
    reads, bases, mean/median/N50 read length, mean read quality (Phred),
    % bases >= Q20 and >= Q30, GC %, and % exact-duplicate reads.

Outputs (results/qc/):
    <dataset>_qc_summary.tsv          - one row per sample
    <dataset>_read_length.png         - read length distribution per sample
    <dataset>_read_quality.png        - mean read quality distribution per sample

Usage (from the project root):
    python scripts/03_qc.py --dataset karius
    python scripts/03_qc.py --dataset albertsen_nanopore
"""
import argparse
import gzip
import hashlib
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # write image files only, no window
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import ROOT, load_config, project_path

# Error probability for each Phred+33 character, used to average quality correctly
ERR = np.array([10 ** (-(q - 33) / 10) if q >= 33 else 1.0 for q in range(128)])


def read_fastq(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        while True:
            header = fh.readline()
            if not header:
                return
            seq = fh.readline().strip()
            fh.readline()
            qual = fh.readline().strip()
            yield seq, qual


def n50(lengths: np.ndarray) -> int:
    if lengths.size == 0:
        return 0
    s = np.sort(lengths)[::-1]
    return int(s[np.searchsorted(np.cumsum(s), s.sum() / 2)])


def qc_file(path: Path) -> tuple[dict, np.ndarray, np.ndarray]:
    lengths, read_q = [], []
    gc = q20 = q30 = 0
    seen, dups = set(), 0
    for seq, qual in read_fastq(path):
        lengths.append(len(seq))
        codes = np.frombuffer(qual.encode(), dtype=np.uint8)
        # mean quality of a read = Phred of its mean error probability (correct for Nanopore and Illumina)
        read_q.append(-10 * math.log10(max(ERR[codes].mean(), 1e-10)) if codes.size else 0.0)
        q20 += int((codes >= 33 + 20).sum())
        q30 += int((codes >= 33 + 30).sum())
        gc += seq.count("G") + seq.count("C") + seq.count("g") + seq.count("c")
        digest = hashlib.md5(seq.encode()).digest()
        if digest in seen:
            dups += 1
        else:
            seen.add(digest)

    lengths, read_q = np.array(lengths), np.array(read_q)
    bases = int(lengths.sum())
    n = len(lengths)
    stats = {
        "reads": n,
        "bases": bases,
        "mean_len": round(float(lengths.mean()), 1) if n else 0,
        "median_len": float(np.median(lengths)) if n else 0,
        "n50": n50(lengths),
        "mean_read_q": round(float(read_q.mean()), 1) if n else 0,
        "pct_q20_bases": round(100 * q20 / bases, 2) if bases else 0,
        "pct_q30_bases": round(100 * q30 / bases, 2) if bases else 0,
        "gc_pct": round(100 * gc / bases, 2) if bases else 0,
        "pct_duplicate_reads": round(100 * dups / n, 2) if n else 0,
    }
    return stats, lengths, read_q


def plot_hist(data: dict, xlabel: str, title: str, out: Path, log_x: bool = False) -> None:
    fig, ax = plt.subplots(figsize=(9, 5))
    for label, values in data.items():
        if values.size == 0:
            continue
        if log_x:
            bins = np.logspace(np.log10(max(values.min(), 1)), np.log10(values.max() + 1), 50)
        else:
            bins = 50
        ax.hist(values, bins=bins, histtype="step", linewidth=1.2, label=label, density=True)
    if log_x:
        ax.set_xscale("log")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Fraction of reads (density)")
    ax.set_title(title)
    ax.legend(fontsize=7, ncol=2, frameon=False)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True, help="karius / albertsen_nanopore")
    args = ap.parse_args()

    cfg = load_config()
    raw_dir = ROOT / cfg["paths"]["raw_reads"] / args.dataset
    files = sorted(raw_dir.glob("*.fastq.gz"))
    if not files:
        sys.exit(f"No FASTQ files in {raw_dir}\nRun scripts/02_download_reads.py first.")

    # Sample labels (Karius: septic/healthy + pathogen) to name samples in tables and plots
    labels = {}
    sel_file = ROOT / cfg["paths"]["metadata"] / "selected_samples.tsv"
    if args.dataset == "karius" and sel_file.exists():
        sel = pd.read_csv(sel_file, sep="\t")
        labels = {r.run_accession: (r.group, r.pathogen) for r in sel.itertuples()}

    out_dir = project_path(f"{cfg['paths']['results']}/qc")
    rows, len_data, q_data = [], {}, {}
    for i, path in enumerate(files, 1):
        run = path.name.split(".")[0].split("_")[0]
        print(f"[{i}/{len(files)}] {path.name} ...", end=" ", flush=True)
        stats, lengths, read_q = qc_file(path)
        group, pathogen = labels.get(run, ("", ""))
        rows.append({"run_accession": run, "group": group, "pathogen": pathogen, **stats})
        tag = f"{run} ({group}: {pathogen})" if group == "septic" else (f"{run} ({group})" if group else run)
        len_data[tag], q_data[tag] = lengths, read_q
        print(f"{stats['reads']:,} reads, mean Q{stats['mean_read_q']}")

    summary = pd.DataFrame(rows)
    if labels:
        summary = summary.sort_values(["group", "pathogen"], ascending=[False, True])
    summary_file = out_dir / f"{args.dataset}_qc_summary.tsv"
    summary.to_csv(summary_file, sep="\t", index=False)

    nanopore = "nanopore" in args.dataset
    plot_hist(len_data, "Read length (bp)", f"Read length distribution - {args.dataset}",
              out_dir / f"{args.dataset}_read_length.png", log_x=nanopore)
    plot_hist(q_data, "Mean read quality (Phred)", f"Read quality distribution - {args.dataset}",
              out_dir / f"{args.dataset}_read_quality.png")

    print("\n" + summary.drop(columns=["pathogen"]).to_string(index=False))
    print(f"\nSaved to {out_dir.relative_to(ROOT)}: {summary_file.name}, "
          f"{args.dataset}_read_length.png, {args.dataset}_read_quality.png")


if __name__ == "__main__":
    main()
