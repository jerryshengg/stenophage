#!/usr/bin/env python3
"""makes fig 3: A = cog category frequencies (w/ the X fixes), B = PHROG categories per phage

needs pandas, numpy, matplotlib. run from Stenophage/COGs:
    python make_cog_phrog_figure.py

reads cog_protein_master.csv (or cog_final/cog_protein_master.csv) from rebuild_cog.py
--pharokka and --cohort are optional, just double checks the phrog categories + phage list match
outputs all have "revised" in the name so the old fig 3 files dont get overwritten
"""
import argparse
from collections import Counter
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

HERE = Path(__file__).resolve().parent

# short names for each cog letter
COG_LABELS = dict(zip("ABCDEFGHIJKLMNOPQRSTUVWXYZ", [
    "RNA processing", "Chromatin structure", "Energy production",
    "Cell cycle control", "Amino acid metabolism", "Nucleotide metabolism",
    "Carbohydrate metabolism", "Coenzyme metabolism", "Lipid metabolism",
    "Translation", "Transcription", "Replication, recombination and repair",
    "Cell wall/membrane/envelope biogenesis", "Cell motility",
    "Post-translational modification, protein turnover, chaperones",
    "Inorganic ion metabolism", "Secondary metabolism",
    "General function prediction", "Function unknown", "Signal transduction",
    "Intracellular trafficking", "Defense mechanisms", "Extracellular structures",
    "Mobilome", "Nuclear structure", "Cytoskeleton"
]))
# phrog categories in the order theyre plotted (biggest first, unknown at the end)
PHROG_ORDER = [
    "DNA, RNA and nucleotide metabolism",
    "tail", "head and packaging", "other", "lysis", "connector",
    "moron, auxiliary metabolic gene and host takeover",
    "transcription regulation", "integration and excision", "unknown function"
]
# same thing but w/ line breaks so the labels fit
PHROG_LABELS = [
    "DNA, RNA and nucleotide\nmetabolism",
    "Tail", "Head and packaging", "Other", "Lysis", "Connector",
    "Moron, auxiliary metabolic gene\nand host takeover",
    "Transcription regulation", "Integration and excision", "Unknown function"
]

# like assert but w/ a real error message
def require(condition, message):
    if not condition:
        raise ValueError(message)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--master", type=Path)
    p.add_argument("--pharokka", type=Path, help="Optional original Pharokka TSV to verify")
    p.add_argument("--cohort", type=Path, help="Optional reconciled phage summary CSV")
    p.add_argument("--outdir", type=Path, default=HERE)
    p.add_argument("--expected-genomes", type=int, default=103)
    p.add_argument("--expected-cds", type=int, default=11665)
    args = p.parse_args()

    # find the master table
    master = args.master or HERE / "cog_protein_master.csv"
    if not master.exists() and args.master is None:
        master = HERE / "cog_final" / "cog_protein_master.csv"
    df = pd.read_csv(master, dtype=str, keep_default_na=False)
    # sanity checks: 103 phages, 11,665 cds, no weird cog codes or phrog categories
    require({"gene","contig","category","final_COG"} <= set(df.columns),
            "Missing gene, contig, category or final_COG column")
    require(df.gene.is_unique and df.gene.ne("").all() and df.contig.ne("").all(),
            "Missing or duplicate CDS IDs or missing contigs")
    require(df.contig.nunique() == args.expected_genomes, "Unexpected genome count")
    require(len(df) == args.expected_cds, "Unexpected CDS count")
    require(df.final_COG.str.fullmatch(r"[A-Z]+|-|").all(),
            "Unexpected final_COG code; inspect source rather than silently dropping it")
    require(set(df.category) <= set(PHROG_ORDER), "Unexpected or missing PHROG category")

    # optional: compare against the original pharokka output (same genes/contigs/categories)
    # if --pharokka isnt given it checks for the tsv next to the master table
    raw_path = args.pharokka
    if raw_path is None:
        candidate = master.parent / "pharokka_cds_final_merged_output.tsv"
        if candidate.exists():
            raw_path = candidate
    if raw_path is not None:
        raw = pd.read_csv(raw_path, sep="\t", dtype=str, keep_default_na=False)
        cols = ["gene","contig","category"]
        require(raw.gene.is_unique, "Duplicate CDS IDs in original Pharokka output")
        require(df[cols].sort_values("gene").reset_index(drop=True).equals(
            raw[cols].sort_values("gene").reset_index(drop=True)),
            "Master and original Pharokka categories/IDs differ")
        print("Original Pharokka CDS IDs, contigs and categories: verified")
    # optional: make sure its the same 103 phages as the reconciled summary
    if args.cohort is not None:
        cohort = pd.read_csv(args.cohort, dtype=str, keep_default_na=False)
        require(cohort.phage.is_unique and set(cohort.phage) == set(df.contig),
                "Annotation genomes do not match reconciled cohort")
        print("Exact reconciled cohort: verified")

    # panel A: keep the final cog calls (incl the X relabels). a protein counts once for each
    # letter it has (no S), and everything is divided by total cds
    codes = df.final_COG.map(lambda s: sorted(set(s) & (set(COG_LABELS) - {"S"})))
    counts = Counter(c for seq in codes for c in seq)
    a = pd.DataFrame({"COG": sorted(counts)})
    a["count"] = a.COG.map(counts)
    a["label"] = a.COG.map(COG_LABELS)
    a["proportion_of_cds"] = a["count"] / len(df)
    a["proportion_of_informative_assignments"] = a["count"] / a["count"].sum()

    # panel B: phrog category straight from pharokka, every cds has exactly 1.
    # proportion of each phages cds in each category (zeros included)
    b = pd.crosstab(df.contig, df.category).reindex(columns=PHROG_ORDER, fill_value=0)
    per_phage = b.div(b.sum(axis=1), axis=0)
    require(b.shape == (args.expected_genomes, len(PHROG_ORDER)), "Wrong PHROG table shape")
    require(b.to_numpy().sum() == len(df), "PHROG counts do not sum to all CDS")
    require(np.allclose(per_phage.sum(axis=1), 1), "PHROG proportions do not sum to 1")
    # totals across all phages (the % numbers in section 3.2)
    pooled = pd.DataFrame({"category": PHROG_ORDER,
                           "CDS_count": b.sum(axis=0).reindex(PHROG_ORDER).to_numpy()})
    pooled["percentage_of_all_CDS"] = pooled.CDS_count / len(df) * 100
    stats = per_phage.describe().T
    stats.index.name = "category"
    # save all the tables behind the figure
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    a.to_csv(out / "figure3_revised_panelA_cog_counts.csv", index=False)
    b.to_csv(out / "figure3_revised_panelB_phrog_per_phage_counts.csv")
    per_phage.to_csv(out / "figure3_revised_panelB_phrog_per_phage_proportions.csv")
    pooled.to_csv(out / "figure3_revised_phrog_pooled_counts.csv", index=False)
    stats.to_csv(out / "figure3_revised_phrog_per_phage_summary.csv")

    # panel A looks the same as before, only panel B changed
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.labelsize": 11, "axes.linewidth": 0.9,
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(15.5, 6.0),
                                 gridspec_kw={"width_ratios": [1,1.25]},
                                 layout="constrained")
    ax.bar(a.COG, a.proportion_of_cds,
           color=plt.cm.hsv(np.linspace(0,.94,len(a))), width=.85)
    ax.set(xlabel="COG category", ylabel="Proportion of predicted CDSs", ylim=(0,0.0135))
    ax.yaxis.set_major_locator(MultipleLocator(.002))
    ax.set_title("A", loc="left", fontsize=22, fontweight="bold", pad=8)
    ax.spines[["top","right"]].set_visible(False)

    # horizontal boxplots so the long phrog names fit. 0-1 scale, zeros + outliers kept,
    # just showing the spread, no stats
    box = bx.boxplot([per_phage[c].to_numpy() for c in PHROG_ORDER],
                     vert=False, patch_artist=True, widths=.6, showfliers=True,
                     whis=1.5,
                     medianprops={"linewidth":1.5, "color":"#193E53"},
                     whiskerprops={"linewidth":1.0, "color":"#386A82"},
                     capprops={"linewidth":1.0, "color":"#386A82"},
                     flierprops={"marker":"o", "markersize":2.6,
                                 "markerfacecolor":"#386A82",
                                 "markeredgecolor":"none", "alpha":.6})
    # unknown function in grey, everything else blue
    for cat, patch in zip(PHROG_ORDER, box["boxes"]):
        patch.set(facecolor="#D5E7EE" if cat != "unknown function" else "#DCDCDC",
                  edgecolor="#386A82" if cat != "unknown function" else "#666666",
                  linewidth=1.1)
    bx.set_yticks(range(1,len(PHROG_LABELS)+1), PHROG_LABELS)
    bx.invert_yaxis()  # so the first category is at the top
    bx.set(xlabel="Proportion of CDSs per phage", xlim=(-.015,1.015))
    bx.set_xticks(np.arange(0,1.01,.2))
    bx.set_title("B", loc="left", fontsize=22, fontweight="bold", pad=8)
    bx.grid(axis="x", color="#E5E5E5", linewidth=.7)
    bx.set_axisbelow(True)
    bx.spines[["top","right"]].set_visible(False)
    for ext in ("png","pdf"):
        fig.savefig(out / f"figure3_cog_phrog_revised.{ext}", dpi=300)
    plt.close(fig)

    # summary txt w/ all the numbers for the results section
    unknown = int(b["unknown function"].sum())
    xrows = df.loc[codes.map(lambda c: "X" in c)]
    summary = (
        f"Genomes: {len(b)}\nPredicted CDSs: {len(df)}\n"
        f"Informative COG proteins: {codes.map(bool).sum()}\n"
        f"Informative COG assignments: {sum(counts.values())}\n"
        f"Informative COG categories: {len(counts)}\n"
        f"PHROG unknown function: {unknown}\n"
        f"PHROG other than unknown: {len(df)-unknown}\n"
        f"X proteins: {len(xrows)}\n\n"
        + a.sort_values("count",ascending=False).to_string(index=False)
        + "\n\nPHROG pooled counts:\n" + pooled.to_string(index=False)
        + "\n\nPHROG per-phage proportions:\n" + stats.to_string()
        + "\n\nPHROG categories among COG X proteins:\n"
        + xrows.category.value_counts().to_string() + "\n"
    )
    (out / "figure3_revised_summary.txt").write_text(summary)
    print(summary)

if __name__ == "__main__":
    main()
