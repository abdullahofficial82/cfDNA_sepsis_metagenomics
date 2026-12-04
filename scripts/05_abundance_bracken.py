"""
Step 05 - Species abundance tables.

Karius (Illumina, 75 bp): Bracken re-estimates species read counts from the Kraken2 reports.
Albertsen Nanopore: reads are few and of variable length, so Bracken is not used; species
counts are taken directly from the Kraken2 reports (clade reads at species level).

Outputs (results/classification/):
    <dataset>_species_reads.tsv        species x samples, estimated reads
    <dataset>_species_relabund.tsv     species x samples, % of classified microbial reads
    <dataset>_species_minimizers.tsv   species x samples, distinct minimizers (for step 06)
    <dataset>_abundance_source.tsv     per sample: Bracken, or Kraken2 counts when Bracken had too few reads
    bracken/<dataset>/<run>.bracken     raw Bracken output (Karius only)

Usage:
    python scripts/05_abundance_bracken.py --dataset karius
    python scripts/05_abundance_bracken.py --dataset albertsen_nanopore
"""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

from common import ROOT, load_config, project_path
from kraken_report import species_table

HUMAN_TAXID = 9606


def run_bracken(report: Path, out: Path, est_abundance: Path, kmer_distrib: Path, min_reads: int):
    """Return Bracken species estimates, or None if Bracken cannot estimate for this sample
    (it stops with 'no reads found' when no species reaches the read threshold)."""
    cmd = [
        sys.executable, str(est_abundance), "-i", str(report), "-o", str(out),
        "-k", str(kmer_distrib), "-l", "S", "-t", str(min_reads),
        "--out-report", str(out.with_suffix(".breport")),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not out.exists():
        return None
    df = pd.read_csv(out, sep="\t")
    return df.rename(columns={"taxonomy_id": "taxid", "new_est_reads": "reads"})[["name", "taxid", "reads"]]


def main() -> None:
    cfg = load_config()
    ccfg = cfg["classification"]
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--db", default=ccfg["kraken_db_dir"])
    ap.add_argument("--bracken-dir", default=ccfg["bracken_dir"])
    ap.add_argument("--read-len", type=int, default=ccfg["bracken_read_len"])
    ap.add_argument("--min-reads", type=int, default=ccfg["bracken_min_reads"])
    args = ap.parse_args()

    res_dir = ROOT / cfg["paths"]["results"] / "classification"
    reports = sorted((res_dir / "kraken2" / args.dataset).glob("*.k2report"))
    if not reports:
        sys.exit("No Kraken2 reports found. Run scripts/04_classify_kraken2.py first.")

    use_bracken = args.dataset == "karius"
    if use_bracken:
        est_abundance = Path(args.bracken_dir) / "src" / "est_abundance.py"
        kmer_distrib = Path(args.db) / f"database{args.read_len}mers.kmer_distrib"
        for needed in (est_abundance, kmer_distrib):
            if not needed.exists():
                sys.exit(f"Missing {needed}")
        br_dir = project_path(f"{cfg['paths']['results']}/classification/bracken/{args.dataset}")

    reads, minis, sources = {}, {}, {}
    for rep in reports:
        run = rep.stem
        sp = species_table(rep)
        if "distinct_minimizers" in sp.columns:
            minis[run] = sp.set_index("name")["distinct_minimizers"]
        df, source = None, "kraken2"
        if use_bracken:
            df = run_bracken(rep, br_dir / f"{run}.bracken", est_abundance, kmer_distrib, args.min_reads)
            source = "bracken"
            if df is None:   # too few classified reads for Bracken: use Kraken2 species counts instead
                source = "kraken2 (Bracken: too few reads)"
        if df is None:
            df = sp.rename(columns={"clade_reads": "reads"})[["name", "taxid", "reads"]]
        df = df[df["taxid"] != HUMAN_TAXID]   # keep microbes only
        reads[run] = df.set_index("name")["reads"]
        sources[run] = source
        print(f"{run}: {len(df)} species, {int(df['reads'].sum()):,} microbial reads  [{source}]")

    counts = pd.DataFrame(reads).fillna(0).astype(int)
    counts = counts.loc[counts.sum(axis=1).sort_values(ascending=False).index]
    relab = (100 * counts / counts.sum(axis=0).replace(0, 1)).round(4)

    counts.to_csv(res_dir / f"{args.dataset}_species_reads.tsv", sep="\t", index_label="species")
    relab.to_csv(res_dir / f"{args.dataset}_species_relabund.tsv", sep="\t", index_label="species")
    if minis:
        pd.DataFrame(minis).fillna(0).astype(int).reindex(counts.index).fillna(0).astype(int).to_csv(
            res_dir / f"{args.dataset}_species_minimizers.tsv", sep="\t", index_label="species")

    pd.Series(sources, name="abundance_source").to_csv(
        res_dir / f"{args.dataset}_abundance_source.tsv", sep="\t", index_label="run_accession")

    labels = {}
    sel_file = ROOT / cfg["paths"]["metadata"] / "selected_samples.tsv"
    if args.dataset == "karius" and sel_file.exists():
        sel = pd.read_csv(sel_file, sep="\t")
        labels = {r.run_accession: f"{r.group}, expected: {r.pathogen}" for r in sel.itertuples()}

    print("\nTop 3 species per sample (reads, % of microbial reads):")
    for run in relab.columns:
        top = counts[run].sort_values(ascending=False).head(3)
        hits = "; ".join(f"{n} {int(c)} ({relab.at[n, run]:.0f}%)" for n, c in top.items() if c > 0)
        tag = f" [{labels[run]}]" if run in labels else ""
        print(f"  {run}{tag}: {hits or 'no species'}")
    print(f"\nSaved tables to {res_dir.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
