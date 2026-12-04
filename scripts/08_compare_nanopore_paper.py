"""
Step 08 - Compare the Kraken2 re-analysis of the Aalborg Nanopore data with the paper.

Reference: Table 2 of Nielsen et al. 2025 (Microbiol Spectr, doi:10.1128/spectrum.03295-24),
in reference/nielsen2025_table2.tsv. The 23 SRA runs are the 23 mNGS-positive patients, but
SRA sample names (s001-s061) are not linked to patient IDs, so the comparison is cohort-level:
for each pathogen, how many patients the paper reports vs. how many runs we detect it in.

Short, error-prone Nanopore reads often stop at genus or family level in Kraken2, so each
pathogen is counted at the best level reached in each run (>= 1 read):
    species  - reads assigned to the species (or a synonym)
    genus    - reads at the genus, none at the species, and no other species of that genus in the run
    family   - reads only at the family level (ambiguous: other members of the family share it)

Outputs (results/comparison/):
    nanopore_vs_paper.tsv          per pathogen: patients in paper vs. runs detected at each level
    nanopore_run_detections.tsv    per run and pathogen: reads at species / genus / family

Usage (local, from the project root):
    python scripts/08_compare_nanopore_paper.py
"""
import sys

import pandas as pd

from common import ROOT, load_config, project_path
from kraken_report import read_report

DATASET = "albertsen_nanopore"


def clade_reads(report: pd.DataFrame, names: list[str], ranks: tuple) -> int:
    hit = report[report["name"].isin(names) & report["rank"].str.startswith(ranks)]
    return int(hit["clade_reads"].max()) if not hit.empty else 0


def species_under(report: pd.DataFrame, genus: str) -> set[str]:
    """Names of species (rank 'S') with reads inside the given genus in this report."""
    idx = report.index[(report["name"] == genus) & (report["rank"] == "G")]
    if len(idx) == 0:
        return set()
    start, depth = idx[0], report.at[idx[0], "depth"]
    found = set()
    for i in range(start + 1, len(report)):
        if report.at[i, "depth"] <= depth:
            break
        if report.at[i, "rank"] == "S" and report.at[i, "clade_reads"] > 0:
            found.add(report.at[i, "name"])
    return found


def main() -> None:
    cfg = load_config()
    ref_dir = ROOT / "reference"
    table2 = pd.read_csv(ref_dir / "nielsen2025_table2.tsv", sep="\t", comment="#")
    tax = pd.read_csv(ref_dir / "pathogen_taxonomy.tsv", sep="\t", comment="#").fillna("")
    reports = sorted((ROOT / cfg["paths"]["results"] / "classification" / "kraken2" / DATASET).glob("*.k2report"))
    if not reports:
        sys.exit("No Nanopore Kraken2 reports found in results/classification/kraken2/albertsen_nanopore/")
    missing = set(table2["pathogen"]) - set(tax["pathogen"])
    if missing:
        sys.exit(f"Add these to reference/pathogen_taxonomy.tsv: {', '.join(sorted(missing))}")

    rows = []
    for rep_file in reports:
        rep = read_report(rep_file)
        for t in tax.itertuples():
            names = t.species_names.split("|") if t.species_names else []
            species = clade_reads(rep, names, ("S",)) if names else 0
            genus = clade_reads(rep, [t.genus], ("G",))
            # A genus-level hit only counts for a species-level pathogen when no other species of
            # that genus was identified in the run (otherwise the genus reads belong to that species).
            # Genus-level pathogens in the paper (e.g. "Klebsiella spp.") count any genus reads.
            if names and genus and (species_under(rep, t.genus) - set(names)):
                genus = 0
            family = clade_reads(rep, [t.family], ("F",))
            if species:
                level = "species"
            elif genus:
                level = "genus"
            elif family:
                level = "family only"
            else:
                continue
            rows.append({"run_accession": rep_file.stem, "pathogen": t.pathogen, "level": level,
                         "species_reads": species, "genus_reads": genus, "family_reads": family})
    runs = pd.DataFrame(rows)

    summary = table2.groupby("pathogen")["patient"].nunique().rename("patients_in_paper").to_frame()
    for level in ("species", "genus", "family only"):
        col = f"runs_{level.replace(' ', '_')}"
        summary[col] = runs[runs["level"] == level].groupby("pathogen")["run_accession"].nunique()
    summary = summary.fillna(0).astype(int).sort_values(["patients_in_paper", "runs_species"], ascending=False)

    def verdict(r) -> str:
        if r.runs_species:
            return "found (species)"
        if r.runs_genus:
            return "found (genus)"
        if r.runs_family_only:
            return "family only (ambiguous)"
        return "not found"
    summary["result"] = summary.apply(verdict, axis=1)

    out = project_path(f"{cfg['paths']['results']}/comparison")
    summary.to_csv(out / "nanopore_vs_paper.tsv", sep="\t", index_label="pathogen")
    runs.to_csv(out / "nanopore_run_detections.tsv", sep="\t", index=False)

    print(f"Paper: {table2['patient'].nunique()} mNGS-positive patients, {summary.shape[0]} pathogens. "
          f"Re-analysis: {len(reports)} runs.\n")
    print(summary.to_string())
    found = summary["result"].str.startswith("found")
    print(f"\nPathogens found at species or genus level: {found.sum()}/{len(summary)}")
    ecoli = summary.loc["Escherichia coli"]
    print(f"E. coli: paper {ecoli.patients_in_paper} patients; here {ecoli.runs_species} runs at species level, "
          f"{ecoli.runs_family_only} more with Enterobacteriaceae reads only")
    print(f"\nSaved: {out.relative_to(ROOT)}/nanopore_vs_paper.tsv, nanopore_run_detections.tsv")


if __name__ == "__main__":
    main()
