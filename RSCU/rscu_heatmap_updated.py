#!/usr/bin/env python3

"""
rscu_heatmap.py
heatmap of RSCU for every phage + the 2 hosts (supp fig S2)
codons down the right side (w/ the amino acid next to them), phages along the bottom, blue to red
pass the folder w/ codon_usage_RSCU.csv as the first arg, otherwise it uses RSCU/CDS_rebuilt
saves rscu_heatmap.png + .pdf in that same folder
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

import sys
folder = Path(sys.argv[1]) if len(sys.argv)>1 else Path.home()/"Stenophage/RSCU/CDS_rebuilt"

rscu_csv = folder / "codon_usage_RSCU.csv"
output_png = folder / "rscu_heatmap.png"

# codon -> amino acid, just for the labels
AA = {
    "TTT":"Phe","TTC":"Phe",
    "TTA":"Leu","TTG":"Leu",
    "CTT":"Leu","CTC":"Leu",
    "CTA":"Leu","CTG":"Leu",

    "ATT":"Ile","ATC":"Ile","ATA":"Ile",
    "ATG":"Met",

    "GTT":"Val","GTC":"Val",
    "GTA":"Val","GTG":"Val",

    "TCT":"Ser","TCC":"Ser",
    "TCA":"Ser","TCG":"Ser",
    "AGT":"Ser","AGC":"Ser",

    "CCT":"Pro","CCC":"Pro",
    "CCA":"Pro","CCG":"Pro",

    "ACT":"Thr","ACC":"Thr",
    "ACA":"Thr","ACG":"Thr",

    "GCT":"Ala","GCC":"Ala",
    "GCA":"Ala","GCG":"Ala",

    "TAT":"Tyr","TAC":"Tyr",

    "CAT":"His","CAC":"His",
    "CAA":"Gln","CAG":"Gln",

    "AAT":"Asn","AAC":"Asn",
    "AAA":"Lys","AAG":"Lys",

    "GAT":"Asp","GAC":"Asp",
    "GAA":"Glu","GAG":"Glu",

    "TGT":"Cys","TGC":"Cys",
    "TGG":"Trp",

    "CGT":"Arg","CGC":"Arg",
    "CGA":"Arg","CGG":"Arg",
    "AGA":"Arg","AGG":"Arg",

    "GGT":"Gly","GGC":"Gly",
    "GGA":"Gly","GGG":"Gly",

    "TAA":"Stop",
    "TAG":"Stop",
    "TGA":"Stop"
}

df = pd.read_csv(rscu_csv)

df = df.set_index("phage")
# 103 phages + K279a + D457
assert len(df)==105 and df.index.is_unique, "Expected 103 phages and two hosts"

# clean up: numbers only, drop empty codon columns (stops), fill missing w/ the codon average
df = df.apply(
    pd.to_numeric,
    errors="coerce"
)

df = df.replace(
    [np.inf, -np.inf],
    np.nan
)

df = df.dropna(
    axis=1,
    how="all"
)

df = df.fillna(
    df.mean(axis=0)
)

# flip so codons are rows
plot_df = df.T

# sort codons by avg RSCU, highest at top
mean_rscu = plot_df.mean(axis=1)

plot_df = plot_df.loc[
    mean_rscu.sort_values(
        ascending=False
    ).index
]

# relabel as "TTT (Phe)"
new_labels = []

for cod in plot_df.index:

    aa = AA.get(
        cod,
        "?"
    )

    new_labels.append(
        f"{cod} ({aa})"
    )

plot_df.index = new_labels

# width scales w/ number of phages
plt.figure(
    figsize=(
        max(
            12,
            len(plot_df.columns)*0.32
        ),
        19
    )
)

ax = sns.heatmap(
    plot_df,
    cmap="coolwarm",
    vmin=0,
    vmax=2,
    xticklabels=True,
    yticklabels=True,
    cbar_kws={
        "label":"RSCU"
    }
)

# codon labels on the right
ax.yaxis.tick_right()
ax.yaxis.set_label_position(
    "right"
)

ax.set_xlabel("")
ax.set_ylabel("")
ax.set_title(
    "RSCU Heatmap"
)

# seaborn skips labels when theres a lot, so force every phage name to show
ax.set_xticks(np.arange(len(plot_df.columns)) + 0.5)
ax.set_xticklabels(plot_df.columns, rotation=90, fontsize=8)
assert len(ax.get_xticklabels()) == 105

plt.yticks(
    rotation=0,
    fontsize=8
)

plt.tight_layout()

plt.savefig(
    output_png,
    dpi=300, bbox_inches="tight"
)

plt.savefig(output_png.with_suffix(".pdf"), bbox_inches="tight")
plt.close()

print(
    "Saved:",
    output_png
)
