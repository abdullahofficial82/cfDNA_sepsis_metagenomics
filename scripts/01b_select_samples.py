"""
Step 01b - Attach septic/healthy labels to the Karius runs and save the selected samples.

Labels: karius_parsed_metadata.csv from the public re-analysis by Goh et al.
(github.com/cednotsed/Polymicrobial-Signature-of-Sepsis), which corresponds to
Table S5 of the Karius study (Blauwkamp et al., Nature Microbiology 2019).

Outputs:
    data/metadata/karius_labels.csv         - all 287 labelled runs (117 septic, 170 healthy)
    data/metadata/selected_samples.tsv      - the runs chosen in config.yaml, with labels

Run from the project root (after step 01):
    python scripts/01b_select_samples.py
"""
import io
import sys

import pandas as pd
import requests

from common import ROOT, load_config, project_path


def main() -> None:
    cfg = load_config()
    meta_dir = project_path(cfg["paths"]["metadata"])

    runs_file = meta_dir / "karius_runs.tsv"
    if not runs_file.exists():
        sys.exit(f"Missing {runs_file}\nRun scripts/01_fetch_metadata.py first.")
    runs = pd.read_csv(runs_file, sep="\t")

    print("Downloading septic/healthy labels ...")
    resp = requests.get(cfg["labels_url"], timeout=120)
    resp.raise_for_status()
    labels = pd.read_csv(io.StringIO(resp.text))
    labels = labels.rename(columns={"run": "run_accession", "y": "group"})
    labels["test"] = labels["test"].str.strip()
    labels = labels[["run_accession", "group", "pathogen", "test", "sample_name"]]
    labels.to_csv(meta_dir / "karius_labels.csv", index=False)
    print(f"Labelled runs: {len(labels)}  ->  {labels['group'].value_counts().to_dict()}")

    wanted = {run: grp for grp, ids in cfg["selection"].items() for run in ids}
    sel = labels[labels["run_accession"].isin(wanted)].merge(
        runs[["run_accession", "read_count", "fastq_mb"]], on="run_accession", how="left"
    )

    missing = set(wanted) - set(sel["run_accession"])
    if missing:
        sys.exit(f"Runs in config.yaml without a label: {', '.join(sorted(missing))}")
    wrong = sel[sel["group"] != sel["run_accession"].map(wanted)]
    if not wrong.empty:
        sys.exit(f"Group in config.yaml does not match the labels for: {', '.join(wrong['run_accession'])}")

    sel = sel.sort_values(["group", "pathogen"], ascending=[False, True])
    out = meta_dir / "selected_samples.tsv"
    sel.to_csv(out, sep="\t", index=False)

    print(f"\nSelected {len(sel)} runs, {sel['fastq_mb'].sum():.0f} MB in total:")
    print(sel[["run_accession", "group", "pathogen", "test", "read_count"]].to_string(index=False))
    print(f"\nSaved: {out.relative_to(ROOT)}")
    print("Next: python scripts/02_download_reads.py --dataset karius --runs-file data/metadata/selected_samples.tsv")


if __name__ == "__main__":
    main()
