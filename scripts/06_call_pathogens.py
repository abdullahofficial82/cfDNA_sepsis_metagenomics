"""
Step 06 - Call pathogens in the septic samples and score them against blood culture.

For every species in every septic sample:
  1. reads per million (RPM) = species reads / all reads in the sample x 1,000,000
  2. evidence: >= min_reads reads AND >= min_minimizers distinct minimizers (config.yaml)
  3. background: compared with the healthy controls; the species must reach
     fold_over_controls x the highest control RPM (or be absent from all controls)

Status per species: detected | background (in controls) | low evidence

Outputs (results/calls/):
    karius_species_calls.tsv   every species x septic sample with RPM, minimizers, control RPM, status
    karius_scorecard.tsv       per septic sample: blood-culture pathogen vs. detected species

Usage (local, from the project root):
    python scripts/06_call_pathogens.py
"""
import sys

import pandas as pd

from common import ROOT, load_config, project_path

DATASET = "karius"


def genus(name: str) -> str:
    return str(name).split()[0]


def main() -> None:
    cfg = load_config()
    rules = cfg["calling"]
    cls_dir = ROOT / cfg["paths"]["results"] / "classification"
    needed = {
        "reads": cls_dir / f"{DATASET}_species_reads.tsv",
        "minis": cls_dir / f"{DATASET}_species_minimizers.tsv",
        "summary": cls_dir / f"{DATASET}_classification_summary.tsv",
        "samples": ROOT / cfg["paths"]["metadata"] / "selected_samples.tsv",
    }
    for path in needed.values():
        if not path.exists():
            sys.exit(f"Missing {path}\nRun steps 01b-05 first (results from Colab go in results/).")

    reads = pd.read_csv(needed["reads"], sep="\t", index_col="species")
    minis = pd.read_csv(needed["minis"], sep="\t", index_col="species").reindex(index=reads.index, columns=reads.columns).fillna(0)
    total = pd.read_csv(needed["summary"], sep="\t").set_index("run_accession")["reads"]
    samples = pd.read_csv(needed["samples"], sep="\t").set_index("run_accession")

    rpm = reads.div(total.reindex(reads.columns), axis=1) * 1e6
    controls = [r for r in reads.columns if samples.at[r, "group"] == "healthy"]
    septic = [r for r in reads.columns if samples.at[r, "group"] == "septic"]
    max_ctrl_rpm = rpm[controls].max(axis=1)

    rows = []
    for run in septic:
        for sp in reads.index[reads[run] > 0]:
            n, m, r, c = int(reads.at[sp, run]), int(minis.at[sp, run]), rpm.at[sp, run], max_ctrl_rpm[sp]
            fold = r / c if c > 0 else float("inf")
            if n < rules["min_reads"] or m < rules["min_minimizers"]:
                status = "low evidence"
            elif fold < rules["fold_over_controls"]:
                status = "background (in controls)"
            else:
                status = "detected"
            rows.append({
                "run_accession": run, "expected_pathogen": samples.at[run, "pathogen"], "species": sp,
                "reads": n, "distinct_minimizers": m, "rpm": round(r, 2),
                "max_control_rpm": round(c, 2), "fold_over_controls": "absent in controls" if c == 0 else round(fold, 1),
                "status": status,
            })
    calls = pd.DataFrame(rows).sort_values(["run_accession", "status", "reads"], ascending=[True, True, False])

    score = []
    for run in septic:
        exp = samples.at[run, "pathogen"]
        det = calls[(calls["run_accession"] == run) & (calls["status"] == "detected")].sort_values("reads", ascending=False)
        names = det["species"].tolist()
        if exp in names:
            result = "match (species)"
        elif any(genus(s) == genus(exp) for s in names):
            result = "match (genus / species complex)"
        else:
            result = "missed"
        others = [s for s in names if s != exp and genus(s) != genus(exp)]
        score.append({
            "run_accession": run, "blood_culture": exp, "result": result,
            "top_detected": names[0] if names else "none",
            "top_reads": int(det["reads"].iloc[0]) if names else 0,
            "other_detected": "; ".join(others) or "none",
        })
    score = pd.DataFrame(score)

    out_dir = project_path(f"{cfg['paths']['results']}/calls")
    calls.to_csv(out_dir / f"{DATASET}_species_calls.tsv", sep="\t", index=False)
    score.to_csv(out_dir / f"{DATASET}_scorecard.tsv", sep="\t", index=False)

    removed = calls[calls["status"] != "detected"]
    print(f"Rules: >= {rules['min_reads']} reads, >= {rules['min_minimizers']} distinct minimizers, "
          f">= {rules['fold_over_controls']}x highest healthy-control RPM ({len(controls)} controls)\n")
    print(f"Species seen in septic samples: {len(calls)}  ->  detected: {(calls['status'] == 'detected').sum()}, "
          f"background: {(calls['status'] == 'background (in controls)').sum()}, "
          f"low evidence: {(calls['status'] == 'low evidence').sum()}")
    bg = removed[removed["status"] == "background (in controls)"]["species"].unique()
    if len(bg):
        print("Removed as background: " + ", ".join(sorted(bg)))
    print("\nScorecard vs. blood culture:")
    print(score.to_string(index=False))
    n_match = score["result"].str.startswith("match").sum()
    print(f"\n{n_match}/{len(score)} septic samples: blood-culture pathogen detected "
          f"({(score['result'] == 'match (species)').sum()} at species level)")
    print(f"Saved: {out_dir.relative_to(ROOT)}/{DATASET}_species_calls.tsv, {DATASET}_scorecard.tsv")


if __name__ == "__main__":
    main()
