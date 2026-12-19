import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib as mpl
import os

# clustered ANI heatmap from the fastani output + a zoomed in version of the high ANI block
# zoomed one = fig 1 in the paper (43 phages w/ >75% ANI hits), the other 60 show up in the full one (fig S1)

out_dir = os.path.expanduser("~/Stenophage/ANI")
input_file = os.path.join(out_dir, "fastani.csv")

df = pd.read_csv(
    input_file,
    sep=r"\s+",
    engine="python",
    header=None
)

# fastani output has no header
df.columns = ["query", "reference", "ani", "fragments_aligned", "total_fragments"]

# get rid of the _query/_ref suffixes so names match up
df["query"] = df["query"].str.replace("_query", "", regex=False)
df["reference"] = df["reference"].str.replace("_ref", "", regex=False)

# long -> square matrix, self vs self = 100
ani_matrix = df.pivot(index="query", columns="reference", values="ani")

all_phages = sorted(set(ani_matrix.index).union(set(ani_matrix.columns)))
ani_matrix = ani_matrix.reindex(index=all_phages, columns=all_phages)

np.fill_diagonal(ani_matrix.values, 100)

# white bg
sns.set(style="white")
plt.rcParams["figure.facecolor"] = "white"

# fastani isnt perfectly symmetric (A vs B != B vs A) so fill in gaps from the other direction
ani_symmetric = ani_matrix.combine_first(ani_matrix.T)
ani_symmetric = ani_symmetric.combine_first(ani_symmetric.T)

# pairs fastani couldnt compare (too different) get 70 so they show up as low
ani_filled = ani_symmetric.fillna(70)

g = sns.clustermap(
    ani_filled,
    cmap="YlGnBu",  # yellow -> green -> blue
    vmin=75,
    vmax=100,
    figsize=(22, 22),
    linewidths=0.1,
    linecolor="gray",
    method="average",
    metric="euclidean",
    xticklabels=True,
    yticklabels=True,
    cbar_kws={"label": "ANI (%)"}
)

# force white bg again, otherwise it picks up the dark end of the colormap
g.fig.patch.set_facecolor("white")
g.ax_heatmap.set_facecolor("white")

# labels like old heatmap
g.ax_heatmap.set_title("Clustered Heatmap of Stenotrophomonas Phages (Full Figure)", pad=80)
g.ax_heatmap.set_xlabel("Reference genome")
g.ax_heatmap.set_ylabel("Query genome")

g.ax_heatmap.set_xticklabels(
    g.ax_heatmap.get_xticklabels(),
    rotation=90,
    fontsize=5
)
g.ax_heatmap.set_yticklabels(
    g.ax_heatmap.get_yticklabels(),
    rotation=0,
    fontsize=5
)

# save it
out_dir = os.path.expanduser("~/Stenophage/ANI")
os.makedirs(out_dir, exist_ok=True)

out_base = os.path.join(out_dir, "fastani_clustered_heatmap_labeled")
png_path = out_base + ".png"
g.fig.savefig(png_path, dpi=600, bbox_inches="tight")
print(f"Saved high-resolution PNG: {png_path}")

plt.show()

# ----------------------
# zoomed heatmap (top left block)
# ----------------------
# use the reordered matrix from the clustermap so the order matches
data2d = g.data2d

# the high ANI cluster ends up in the top left after clustering, 43 is about where it ends
# change block_size if the clustering changes (43 = 103 - the 60 w/ nothing above 75%)
block_size = 43
block_size = min(block_size, data2d.shape[0], data2d.shape[1])

zoom_df = data2d.iloc[:block_size, :block_size]

fig2, ax2 = plt.subplots(figsize=(10, 10))
sns.heatmap(
    zoom_df,
    ax=ax2,
    cmap="YlGnBu",
    vmin=75,
    vmax=100,
    linewidths=0.1,
    linecolor="gray",
    xticklabels=True,
    yticklabels=True,
    cbar_kws={"label": "ANI (%)"},
)

ax2.set_title(f"Clustered Heatmap of High-ANI Stenotrophomonas Phages", pad=16)
ax2.set_xlabel("Reference genome")
ax2.set_ylabel("Query genome")
ax2.set_xticklabels(ax2.get_xticklabels(), rotation=90, fontsize=6)
ax2.set_yticklabels(ax2.get_yticklabels(), rotation=0, fontsize=6)

# save zoom
out_base_zoom = os.path.join(out_dir, "fastani_clustered_heatmap_labeled_zoom")
png_zoom = out_base_zoom + ".png"

fig2.savefig(png_zoom, dpi=600, bbox_inches="tight")
print(f"Saved zoomed PNG: {png_zoom}")

plt.show()
