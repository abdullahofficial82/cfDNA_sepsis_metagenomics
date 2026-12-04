"""Read Kraken2 report files (standard 6-column or with --report-minimizer-data, 8 columns)."""
from pathlib import Path

import pandas as pd


def read_report(path: Path) -> pd.DataFrame:
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            name = parts[-1]
            row = {
                "pct": float(parts[0]),
                "clade_reads": int(parts[1]),
                "taxon_reads": int(parts[2]),
                "rank": parts[-3],
                "taxid": int(parts[-2]),
                "name": name.strip(),
                "depth": (len(name) - len(name.lstrip(" "))) // 2,
            }
            if len(parts) >= 8:  # minimizer data present
                row["minimizers"] = int(parts[3])
                row["distinct_minimizers"] = int(parts[4])
            rows.append(row)
    return pd.DataFrame(rows)


def species_table(path: Path) -> pd.DataFrame:
    """Species-level rows (rank 'S') with clade read counts and, if present, distinct minimizers."""
    df = read_report(path)
    if df.empty:
        return df
    return df[df["rank"] == "S"].copy()
