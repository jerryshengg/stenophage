#!/usr/bin/env python3

"""
rscu_plots.py
codon usage fig for the steno phages. 2 panels:
  A - neutrality plot (GC12 vs GC3), ends up as fig S3 in the paper
  B - PCA of the standardized RSCU profiles (fig 5E). orange = no trna, blue = has trnas,
      green = K279a, red = D457, diamonds = group centroids, ellipses = 95% data ellipses

stats (saved to rscu_permanova_results.txt):
  PERMANOVA - do the whole RSCU profiles differ between trna+ and trna- phages
  both use 9999 permutations, seed 123
  PERMDISP - are the groups just more/less spread out (distance to centroid). want this to be ns
             so a significant permanova actually means the centroids are different
  K279a + D457 are on the PCA just for reference, theyre left out of both tests

takes the folder as the 1st arg (default RSCU/CDS_rebuilt), needs codon_usage_RSCU.csv,
codon_usage_counts.csv and trna_totals_by_phage.csv in it
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from matplotlib.patches import Ellipse
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


# ---- paths / settings ----

import sys
folder = Path(sys.argv[1]) if len(sys.argv)>1 else Path.home()/"Stenophage/RSCU/CDS_rebuilt"

rscu_csv = folder / "codon_usage_RSCU.csv"
codon_csv = folder / "codon_usage_counts.csv"
trna_csv = folder / "trna_totals_by_phage.csv"

output_png = folder / "rscu_gc_pca_combined.png"
output_stats = folder / "rscu_permanova_results.txt"

PERMUTATIONS = 9999
RANDOM_SEED = 123

HOSTS = ["K279a", "D457"]

host_colors = {
    "K279a": "green",
    "D457": "red"
}

TRNA_NO_COLOR = "tab:orange"
TRNA_YES_COLOR = "tab:blue"

# all 64 codons
CODONS = [
    a + b + c
    for a in "TCAG"
    for b in "TCAG"
    for c in "TCAG"
]


# ---- data loading ----

def load_rscu(path):
    """loads RSCU table, rows = genomes, cols = codons"""

    df = pd.read_csv(path)

    if "phage" not in df.columns:
        raise ValueError(
            f"{path.name} must contain a column named 'phage'."
        )

    df["phage"] = df["phage"].astype(str)
    df = df.set_index("phage")

    # make numeric
    df = df.apply(pd.to_numeric, errors="coerce")

    # drop empty columns
    df = df.dropna(axis=1, how="all")

    # inf -> nan
    df = df.replace([np.inf, -np.inf], np.nan)

    # fill nans w/ the column mean
    df = df.fillna(df.mean(axis=0))

    # anything still nan gets dropped
    df = df.dropna(axis=1, how="any")
    assert len(df)==105 and df.index.is_unique
    # drop columns that are the same everywhere (Met/Trp are always 1, and they break the scaling)
    df = df.loc[:, df.nunique() > 1]

    return df


def load_trna_presence(path):
    """True if the genome has at least 1 trna, False if none"""

    df = pd.read_csv(path)

    required = {"phage", "tRNA_total"}

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            f"{path.name} is missing required columns: "
            f"{', '.join(sorted(missing))}"
        )

    df["phage"] = df["phage"].astype(str)

    df["tRNA_total"] = pd.to_numeric(
        df["tRNA_total"],
        errors="coerce"
    ).fillna(0)

    presence = pd.Series(
        df["tRNA_total"].to_numpy() > 0,
        index=df["phage"]
    )

    return presence


# ---- gc12 / gc3 ----

def calc_gc12_gc3(row):
    """GC12 (1st+2nd positions) and GC3 (3rd position) from the codon counts"""

    total_12 = 0
    gc_12 = 0

    total_3 = 0
    gc_3 = 0

    for codon in CODONS:

        n = row.get(codon, 0)

        if pd.isna(n):
            n = 0

        n = int(n)

        if n == 0:
            continue

        b1, b2, b3 = codon

        # positions 1 + 2
        total_12 += 2 * n

        gc_12 += (
            int(b1 in "GC") +
            int(b2 in "GC")
        ) * n

        # position 3
        total_3 += n
        gc_3 += int(b3 in "GC") * n

    if total_12 == 0 or total_3 == 0:
        return pd.Series({
            "GC12": np.nan,
            "GC3": np.nan
        })

    return pd.Series({
        "GC12": gc_12 / total_12,
        "GC3": gc_3 / total_3
    })


def add_fit(ax, x, y):
    """regression line + text box w/ equation, R2 and r"""

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    m, b = np.polyfit(x, y, 1)

    r = np.corrcoef(x, y)[0, 1]
    r2 = r ** 2

    xs = np.linspace(x.min(), x.max(), 200)

    ax.plot(
        xs,
        m * xs + b,
        color="black",
        linestyle="--",
        linewidth=2
    )

    eq = (
        f"y = {m:.3f}x + {b:.3f}\n"
        f"R² = {r2:.3f}\n"
        f"r = {r:.3f}"
    )

    ax.text(
        0.04,
        0.96,
        eq,
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=9,
        bbox=dict(
            boxstyle="round",
            facecolor="white",
            edgecolor="black",
            alpha=0.85
        )
    )


# ---- permanova ----

def permanova_euclidean(
    X,
    groups,
    permutations=9999,
    seed=123
):
    """
    one way PERMANOVA w/ euclidean distance, just numpy (no skbio)
    tests if the group centroids are different using all the RSCU columns at once
    X = genomes x codons, groups = label for each genome
    gives back pseudo F, R2, permutation p, and the dfs
    """

    X = np.asarray(X, dtype=float)
    groups = np.asarray(groups)

    unique_groups = np.unique(groups)

    n = X.shape[0]
    k = len(unique_groups)

    if k < 2:
        raise ValueError(
            "PERMANOVA requires at least two groups."
        )

    def calculate_stats(labels):

        grand_centroid = X.mean(axis=0)

        # total SS
        ss_total = np.sum(
            (X - grand_centroid) ** 2
        )

        # within group SS
        ss_within = 0.0

        for group in np.unique(labels):

            group_X = X[labels == group]

            centroid = group_X.mean(axis=0)

            ss_within += np.sum(
                (group_X - centroid) ** 2
            )

        ss_between = ss_total - ss_within

        df_between = k - 1
        df_within = n - k

        ms_between = ss_between / df_between
        ms_within = ss_within / df_within

        pseudo_F = ms_between / ms_within

        r2 = ss_between / ss_total

        return pseudo_F, r2

    # real F
    F_obs, r2_obs = calculate_stats(groups)

    # shuffle the labels a bunch of times and see how often F is that big by chance
    rng = np.random.default_rng(seed)

    permuted_F = np.zeros(permutations)

    for i in range(permutations):

        permuted_groups = rng.permutation(groups)

        permuted_F[i], _ = calculate_stats(
            permuted_groups
        )

    # +1 so p can never be exactly 0
    p_value = (
        np.sum(permuted_F >= F_obs) + 1
    ) / (
        permutations + 1
    )

    return {
        "F": F_obs,
        "R2": r2_obs,
        "p": p_value,
        "df_between": k - 1,
        "df_within": n - k,
        "n": n
    }


# ---- permdisp ----

def permdisp_euclidean(
    X,
    groups,
    permutations=9999,
    seed=123
):
    """
    PERMDISP: distance of each genome to its own group centroid, then an anova on
    those distances w/ permutations. basically checks if one group is just more spread out
    if this is ns then a significant permanova = actual centroid difference
    """

    X = np.asarray(X, dtype=float)
    groups = np.asarray(groups)

    unique_groups = np.unique(groups)

    n = len(groups)
    k = len(unique_groups)

    def calculate_distances(labels):

        distances = np.zeros(n)

        for group in np.unique(labels):

            mask = labels == group

            group_X = X[mask]

            centroid = group_X.mean(axis=0)

            distances[mask] = np.linalg.norm(
                group_X - centroid,
                axis=1
            )

        return distances

    def calculate_F(labels):

        distances = calculate_distances(labels)

        grand_mean = distances.mean()

        ss_between = 0.0
        ss_within = 0.0

        for group in np.unique(labels):

            values = distances[labels == group]

            group_mean = values.mean()

            ss_between += (
                len(values) *
                (group_mean - grand_mean) ** 2
            )

            ss_within += np.sum(
                (values - group_mean) ** 2
            )

        df_between = k - 1
        df_within = n - k

        ms_between = ss_between / df_between
        ms_within = ss_within / df_within

        return ms_between / ms_within

    F_obs = calculate_F(groups)

    # avg distance to centroid per group
    observed_distances = calculate_distances(groups)

    mean_distances = {}

    for group in unique_groups:

        mean_distances[group] = (
            observed_distances[
                groups == group
            ].mean()
        )

    rng = np.random.default_rng(seed)

    permuted_F = np.zeros(permutations)

    for i in range(permutations):

        permuted_groups = rng.permutation(groups)

        permuted_F[i] = calculate_F(
            permuted_groups
        )

    p_value = (
        np.sum(permuted_F >= F_obs) + 1
    ) / (
        permutations + 1
    )

    return {
        "F": F_obs,
        "p": p_value,
        "mean_distances": mean_distances,
        "df_between": k - 1,
        "df_within": n - k
    }


# ---- pca ellipses ----

def add_ellipse(
    ax,
    x,
    y,
    color,
    level=0.95,
    linewidth=1.5
):
    """
    95% ellipse around a group on the PC1/PC2 plot
    just for looks, has nothing to do w/ the permanova
    """

    x = np.asarray(x)
    y = np.asarray(y)

    if len(x) < 3:
        return

    points = np.column_stack([x, y])

    covariance = np.cov(
        points,
        rowvar=False
    )

    eigenvalues, eigenvectors = np.linalg.eigh(
        covariance
    )

    order = eigenvalues.argsort()[::-1]

    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]

    # chi square cutoff for 2 df at 95% is 5.991, sqrt = 2.4477
    # (only ever use 0.95 so both branches are the same)
    if level == 0.95:
        scale = np.sqrt(5.991)
    else:
        scale = np.sqrt(5.991)

    width = (
        2 *
        scale *
        np.sqrt(max(eigenvalues[0], 0))
    )

    height = (
        2 *
        scale *
        np.sqrt(max(eigenvalues[1], 0))
    )

    angle = np.degrees(
        np.arctan2(
            eigenvectors[1, 0],
            eigenvectors[0, 0]
        )
    )

    ellipse = Ellipse(
        xy=points.mean(axis=0),
        width=width,
        height=height,
        angle=angle,
        facecolor="none",
        edgecolor=color,
        linewidth=linewidth,
        linestyle="-",
        alpha=0.8,
        zorder=2
    )

    ax.add_patch(ellipse)


# ---- panel a ----

def make_gc_plot(ax):

    df = pd.read_csv(codon_csv)

    if "phage" not in df.columns:
        raise ValueError(
            f"{codon_csv.name} must contain a 'phage' column."
        )

    df["phage"] = df["phage"].astype(str)

    gc_df = df.apply(
        calc_gc12_gc3,
        axis=1
    )

    df = pd.concat(
        [
            df[["phage"]],
            gc_df
        ],
        axis=1
    ).dropna()

    host_mask = df["phage"].isin(HOSTS)
    phage_mask = ~host_mask

    # phages
    ax.scatter(
        df.loc[phage_mask, "GC12"],
        df.loc[phage_mask, "GC3"],
        s=35,
        alpha=0.55,
        color="tab:blue",
        edgecolors="none",
        label="Phages"
    )

    # hosts
    for host, color in host_colors.items():

        h = df[df["phage"] == host]

        if not h.empty:

            ax.scatter(
                h["GC12"],
                h["GC3"],
                s=80,
                alpha=0.8,
                color=color,
                edgecolors="black",
                linewidths=0.8,
                label=host,
                zorder=5
            )

    # fit uses every genome on the plot (hosts too), same as the old figure
    add_fit(
        ax,
        df["GC12"].to_numpy(),
        df["GC3"].to_numpy()
    )

    ax.set_title(
        "D  GC12 vs GC3 content",
        loc="left"
    )

    ax.set_xlabel("GC12")
    ax.set_ylabel("GC3")

    ax.legend(
        frameon=False,
        fontsize=8
    )


# ---- panel b ----

def make_pca_plot(ax):

    # load data

    X_df = load_rscu(rscu_csv)

    trna_presence = load_trna_presence(
        trna_csv
    )

    # match trna yes/no to each row
    has_trna = (
        X_df.index
        .to_series()
        .astype(str)
        .map(trna_presence)
    )

    # every phage should have a trna status (hosts dont need one)
    missing_trna = has_trna.isna() & ~X_df.index.isin(HOSTS)
    if missing_trna.any():
        raise ValueError("Missing phage tRNA status")

    if missing_trna.any():

        missing_names = list(
            X_df.index[missing_trna]
        )

        print(
            "\nWARNING: No tRNA entry found for:"
        )

        for name in missing_names:
            print("  ", name)

        print(
            "These genomes will be treated as tRNA-negative "
            "for plotting."
        )

    has_trna = (
        has_trna
        .fillna(False)
        .astype(bool)
    )

    # z score each codon

    scaler = StandardScaler()

    X_scaled = scaler.fit_transform(
        X_df.to_numpy()
    )

    # PCA

    pca = PCA(
        n_components=2,
        random_state=0
    )

    pcs = pca.fit_transform(
        X_scaled
    )

    pc1 = pcs[:, 0]
    pc2 = pcs[:, 1]

    var1 = (
        pca.explained_variance_ratio_[0]
        * 100
    )

    var2 = (
        pca.explained_variance_ratio_[1]
        * 100
    )

    # masks for hosts / trna- / trna+

    host_mask = X_df.index.isin(HOSTS)

    yes_mask = (
        has_trna.to_numpy()
        &
        ~host_mask
    )

    no_mask = (
        ~has_trna.to_numpy()
        &
        ~host_mask
    )

    phage_mask = ~host_mask

    # phages only (no hosts), all codons, for the stats

    X_phages = X_scaled[
        phage_mask,
        :
    ]

    groups = np.where(
        has_trna.to_numpy()[phage_mask],
        "tRNA+",
        "tRNA-"
    )

    print("\n==========================================")
    print("RSCU MULTIVARIATE ANALYSIS")
    print("==========================================")

    print(
        f"Phages included: {len(groups)}"
    )

    print(
        f"tRNA-positive:    "
        f"{np.sum(groups == 'tRNA+')}"
    )

    print(
        f"tRNA-negative:    "
        f"{np.sum(groups == 'tRNA-')}"
    )

    print(
        "K279a and D457 excluded from hypothesis tests."
    )

    # permanova

    permanova_result = permanova_euclidean(
        X_phages,
        groups,
        permutations=PERMUTATIONS,
        seed=RANDOM_SEED
    )

    print("\nPERMANOVA")
    print("------------------------------------------")

    print(
        f"Pseudo-F = "
        f"{permanova_result['F']:.4f}"
    )

    print(
        f"R²       = "
        f"{permanova_result['R2']:.4f}"
    )

    print(
        f"P        = "
        f"{permanova_result['p']:.5f}"
    )

    # permdisp

    permdisp_result = permdisp_euclidean(
        X_phages,
        groups,
        permutations=PERMUTATIONS,
        seed=RANDOM_SEED
    )

    print("\nPERMDISP")
    print("------------------------------------------")

    print(
        f"F = "
        f"{permdisp_result['F']:.4f}"
    )

    print(
        f"P = "
        f"{permdisp_result['p']:.5f}"
    )

    for group, distance in (
        permdisp_result[
            "mean_distances"
        ].items()
    ):

        print(
            f"Mean centroid distance ({group}) = "
            f"{distance:.4f}"
        )

    # points

    ax.scatter(
        pc1[no_mask],
        pc2[no_mask],
        s=30,
        alpha=0.60,
        label="tRNA−",
        color=TRNA_NO_COLOR,
        edgecolors="none",
        zorder=3
    )

    ax.scatter(
        pc1[yes_mask],
        pc2[yes_mask],
        s=30,
        alpha=0.60,
        label="tRNA+",
        color=TRNA_YES_COLOR,
        edgecolors="none",
        zorder=3
    )

    # ellipses

    add_ellipse(
        ax,
        pc1[no_mask],
        pc2[no_mask],
        TRNA_NO_COLOR
    )

    add_ellipse(
        ax,
        pc1[yes_mask],
        pc2[yes_mask],
        TRNA_YES_COLOR
    )

    # group centroids (diamonds)

    no_centroid = np.array([
        np.mean(pc1[no_mask]),
        np.mean(pc2[no_mask])
    ])

    yes_centroid = np.array([
        np.mean(pc1[yes_mask]),
        np.mean(pc2[yes_mask])
    ])

    # trna- centroid
    ax.scatter(
        no_centroid[0],
        no_centroid[1],
        s=155,
        marker="D",
        color=TRNA_NO_COLOR,
        edgecolors="black",
        linewidths=1.2,
        zorder=6
    )

    # trna+ centroid
    ax.scatter(
        yes_centroid[0],
        yes_centroid[1],
        s=155,
        marker="D",
        color=TRNA_YES_COLOR,
        edgecolors="black",
        linewidths=1.2,
        zorder=6
    )

    # host reference genomes

    for host, color in host_colors.items():

        if host in X_df.index:

            i = X_df.index.get_loc(
                host
            )

            ax.scatter(
                pc1[i],
                pc2[i],
                s=85,
                alpha=0.85,
                label=host,
                color=color,
                edgecolors="black",
                linewidths=0.8,
                zorder=7
            )

    # stick the permanova result on the plot

    p = permanova_result["p"]

    if p <= 0.0001:
        p_text = "P = 0.0001"
    elif p < 0.001:
        p_text = "P < 0.001"
    else:
        p_text = f"P = {p:.3f}"

    stats_text = (
        "PERMANOVA\n"
        f"pseudo-F = "
        f"{permanova_result['F']:.2f}\n"
        f"R² = "
        f"{permanova_result['R2']:.3f}\n"
        f"{p_text}"
    )

    ax.text(
        0.98,
        0.98,
        stats_text,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=8.5,
        bbox=dict(
            boxstyle="round,pad=0.4",
            facecolor="white",
            edgecolor="black",
            alpha=0.90
        ),
        zorder=10
    )

    # labels

    ax.set_title(
        "E  PCA of RSCU profiles",
        loc="left"
    )

    ax.set_xlabel(
        f"PC1 ({var1:.1f}%)"
    )

    ax.set_ylabel(
        f"PC2 ({var2:.1f}%)"
    )

    ax.legend(
        frameon=False,
        fontsize=8
    )

    # write out the stats txt

    with open(
        output_stats,
        "w"
    ) as fh:

        fh.write(
            "RSCU multivariate analysis\n"
        )

        fh.write(
            "===========================\n\n"
        )

        fh.write(
            "Comparison: tRNA-positive vs "
            "tRNA-negative phages\n"
        )

        fh.write(
            "Host reference genomes K279a and D457 "
            "were excluded from hypothesis tests.\n\n"
        )

        fh.write(
            f"Number of phages: "
            f"{len(groups)}\n"
        )

        fh.write(
            f"tRNA-positive: "
            f"{np.sum(groups == 'tRNA+')}\n"
        )

        fh.write(
            f"tRNA-negative: "
            f"{np.sum(groups == 'tRNA-')}\n\n"
        )

        fh.write(
            f"Permutations: "
            f"{PERMUTATIONS}\n"
        )

        fh.write(
            f"Random seed: "
            f"{RANDOM_SEED}\n\n"
        )

        fh.write(
            "PERMANOVA\n"
        )

        fh.write(
            "---------\n"
        )

        fh.write(
            f"Pseudo-F = "
            f"{permanova_result['F']:.6f}\n"
        )

        fh.write(
            f"R2 = "
            f"{permanova_result['R2']:.6f}\n"
        )

        fh.write(
            f"P = "
            f"{permanova_result['p']:.6f}\n"
        )

        fh.write(
            f"df = "
            f"{permanova_result['df_between']}, "
            f"{permanova_result['df_within']}\n\n"
        )

        fh.write(
            "PERMDISP\n"
        )

        fh.write(
            "--------\n"
        )

        fh.write(
            f"F = "
            f"{permdisp_result['F']:.6f}\n"
        )

        fh.write(
            f"P = "
            f"{permdisp_result['p']:.6f}\n"
        )

        for group, distance in (
            permdisp_result[
                "mean_distances"
            ].items()
        ):

            fh.write(
                f"Mean distance to centroid "
                f"({group}) = "
                f"{distance:.6f}\n"
            )

    return permanova_result, permdisp_result


# ---- main ----

def main():

    # make sure the files are there first
    for path in [
        rscu_csv,
        codon_csv,
        trna_csv
    ]:

        if not path.exists():
            raise FileNotFoundError(
                f"Input file not found: {path}"
            )

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(12, 5)
    )

    # panel A
    make_gc_plot(
        axes[0]
    )

    # panel B + stats
    permanova_result, permdisp_result = (
        make_pca_plot(
            axes[1]
        )
    )

    # get rid of top/right borders
    for ax in axes:

        ax.spines[
            "top"
        ].set_visible(False)

        ax.spines[
            "right"
        ].set_visible(False)

    fig.tight_layout()

    fig.savefig(
        output_png,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    print("\n==========================================")
    print("DONE")
    print("==========================================")

    print(
        "Figure saved:",
        output_png
    )

    print(
        "Statistics saved:",
        output_stats
    )


if __name__ == "__main__":
    main()
