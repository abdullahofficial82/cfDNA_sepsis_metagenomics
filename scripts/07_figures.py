"""
Step 07 - Figures for the README and reports.

    results/figures/karius_heatmap.png
        Species x samples, colour = log10(reads per million + 1).
        Detected calls are outlined in black; the blood-culture pathogen of each
        septic sample is marked with a star.
    results/figures/karius_filtering.png
        Species per septic sample before filtering, after the evidence rule,
        and after the healthy-control rule.

Usage (local, from the project root, after step 06):
    python scripts/07_figures.py
"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

from common import ROOT, load_config, project_path

DATASET = "karius"


def short(name: str) -> str:
    """'Escherichia coli' -> 'E. coli' (keeps 'sp.' names and single words as they are)."""
    parts = str(name).split()
    if len(parts) >= 2 and parts[1] != "sp.":
        return f"{parts[0][0]}. {' '.join(parts[1:])}"
    return str(name)


def main() -> None:
    cfg = load_config()
    res = ROOT / cfg["paths"]["results"]
    calls_file = res / "calls" / f"{DATASET}_species_calls.tsv"
    if not calls_file.exists():
        sys.exit("Run scripts/06_call_pathogens.py first.")

    reads = pd.read_csv(res / "classification" / f"{DATASET}_species_reads.tsv", sep="\t", index_col="species")
    total = pd.read_csv(res / "classification" / f"{DATASET}_classification_summary.tsv", sep="\t").set_index("run_accession")["reads"]
    samples = pd.read_csv(ROOT / cfg["paths"]["metadata"] / "selected_samples.tsv", sep="\t").set_index("run_accession")
    calls = pd.read_csv(calls_file, sep="\t")
    out_dir = project_path(f"{cfg['paths']['results']}/figures")

    septic = samples[samples["group"] == "septic"].sort_values("pathogen").index.tolist()
    healthy = samples[samples["group"] == "healthy"].index.tolist()
    cols = [c for c in septic + healthy if c in reads.columns]

    detected = calls[calls["status"] == "detected"]
    detected_sp = detected.groupby("species")["reads"].max().sort_values(ascending=False).index.tolist()
    background = [s for s in reads.index if s not in detected_sp and reads.loc[s].max() >= 3]
    rows = detected_sp + background

    rpm = reads.loc[rows, cols].div(total.reindex(cols), axis=1) * 1e6
    data = np.log10(rpm + 1)

    # ---- Heatmap -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(1.0 * len(cols) + 3.5, 0.45 * len(rows) + 2.6))
    im = ax.imshow(data.values, cmap="Blues", aspect="auto", vmin=0)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(
        [f"{short(samples.at[c, 'pathogen'])}\n{c}" if c in septic else f"healthy\n{c}" for c in cols],
        rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([short(s) for s in rows], fontsize=9, style="italic")
    for i, sp in enumerate(rows):
        for j, run in enumerate(cols):
            n = int(reads.at[sp, run])
            if n:
                ax.text(j, i, f"{n:,}", ha="center", va="center", fontsize=7,
                        color="white" if data.iat[i, j] > data.values.max() * 0.6 else "black")
            if ((detected["run_accession"] == run) & (detected["species"] == sp)).any():
                ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, lw=2, ec="black"))
            expected = samples.at[run, "pathogen"] if run in septic else None
            # star = blood-culture pathogen (same species, or same genus for species complexes such as Klebsiella)
            if expected and (sp == expected or (sp in detected_sp and sp.split()[0] == expected.split()[0])):
                ax.text(j + 0.38, i - 0.3, "*", ha="center", va="center", fontsize=13, color="#d62728", weight="bold")
    ax.axvline(len([c for c in cols if c in septic]) - 0.5, color="grey", lw=1.5, ls="--")
    if background:
        ax.axhline(len(detected_sp) - 0.5, color="grey", lw=1.5, ls="--")
    ax.set_title("Microbial cfDNA in plasma: septic patients vs. healthy donors\n"
                 "numbers = reads; black box = called pathogen; red * = blood-culture pathogen (species or genus)", fontsize=10)
    cbar = fig.colorbar(im, ax=ax, shrink=0.7)
    cbar.set_label("log10(reads per million + 1)")
    fig.tight_layout()
    fig.savefig(out_dir / f"{DATASET}_heatmap.png", dpi=200)
    plt.close(fig)

    # ---- Filtering effect ----------------------------------------------------
    steps = {
        "all species with reads": calls.groupby("run_accession").size(),
        "after evidence rule": calls[calls["status"] != "low evidence"].groupby("run_accession").size(),
        "after control rule (called)": detected.groupby("run_accession").size(),
    }
    counts = pd.DataFrame(steps).reindex(septic).fillna(0).astype(int)
    fig, ax = plt.subplots(figsize=(9, 4.5))
    x = np.arange(len(septic))
    w = 0.26
    colours = ["#c6dbef", "#6baed6", "#08519c"]
    for k, (label, colour) in enumerate(zip(counts.columns, colours)):
        bars = ax.bar(x + (k - 1) * w, counts[label], w, label=label, color=colour)
        ax.bar_label(bars, fontsize=8, padding=1)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{short(samples.at[r, 'pathogen'])}\n{r}" for r in septic], fontsize=8)
    ax.set_ylabel("Species per sample")
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.set_title("Effect of the calling rules on each septic sample (label = blood-culture pathogen)", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_dir / f"{DATASET}_filtering.png", dpi=200)
    plt.close(fig)

    print(f"Saved: {out_dir.relative_to(ROOT)}/{DATASET}_heatmap.png, {DATASET}_filtering.png")


if __name__ == "__main__":
    main()
