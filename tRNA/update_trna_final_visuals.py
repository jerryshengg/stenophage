#!/usr/bin/env python3
from __future__ import annotations

import argparse
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

# makes all the trna origin figures (01-06) from the closest bacterial hit table
# 01 is the big phage x trna grid colored by genus (fig 6 in the paper), the rest are supplemental stuff
# (Supplemental_05 identity vs coverage = fig S4)


# use --input if given, otherwise look in the usual 2 spots
def choose_input(explicit: Path | None) -> Path:
    if explicit is not None:
        if not explicit.is_file():
            raise SystemExit(f"Input table not found: {explicit}")
        return explicit
    candidates = [
        Path("trna_final/closest_bacterial_hit_per_trna.tsv"),
        Path("trna_closest_bacterial/closest_bacterial_hit_per_trna.tsv"),
    ]
    for path in candidates:
        if path.is_file():
            return path
    raise SystemExit(
        "Could not find a closest-bacterial-hit table.\nExpected one of:\n  "
        + "\n  ".join(str(x) for x in candidates)
    )


def require_columns(df: pd.DataFrame, cols: list[str]) -> None:
    missing = [x for x in cols if x not in df.columns]
    if missing:
        raise SystemExit("Input table is missing columns:\n  " + "\n  ".join(missing))


# save png + pdf
def save_figure(fig, base: Path) -> None:
    fig.savefig(str(base) + ".png", dpi=300, bbox_inches="tight")
    fig.savefig(str(base) + ".pdf", bbox_inches="tight")
    plt.close(fig)


def clean_text(x) -> str:
    if pd.isna(x):
        return ""
    return str(x).strip()


def ensure_numeric(df, cols):
    for col in cols:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")


# drop the combined cog_phages rows so trnas arent counted twice
def biological_only(df: pd.DataFrame) -> pd.DataFrame:
    normalized = (
        df["phage"].astype(str).str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
    )
    return df.loc[normalized != "cogphages"].copy()


def parse_semicolon_set(value) -> set[str]:
    text = clean_text(value)
    if not text:
        return set()
    return {x.strip() for x in text.split(";") if x.strip()}


# figures out what goes in one grid cell (one phage + one trna type)
# if a hit tied between multiple genera, all of them get included
def cell_summary(group: pd.DataFrame):
    hits = group[group["closest_hit_status"] == "bacterial_hit_found"].copy()
    if hits.empty:
        return {"status": "no_hit", "genera": []}

    genera = set()
    for _, row in hits.iterrows():
        row_tied = set()
        if "exact_best_tied_genus_count" in hits.columns and "exact_best_tied_genera" in hits.columns:
            tie_count = pd.to_numeric(
                pd.Series([row.get("exact_best_tied_genus_count", "")]),
                errors="coerce",
            ).fillna(0).iloc[0]
            if tie_count > 1:
                row_tied = parse_semicolon_set(row.get("exact_best_tied_genera", ""))

        if row_tied:
            genera.update(row_tied)
        else:
            genus = clean_text(row.get("best_bacterial_genus", ""))
            if genus:
                genera.add(genus)

    genera = sorted(genera)
    if not genera:
        return {"status": "hit_no_genus", "genera": []}
    return {"status": "genus", "genera": genera}


def draw_cell_square(ax, x, y, genera, genus_to_color, size=0.74, band_res=32):
    """draws one square. if theres more than 1 genus it gets split into diagonal color bands"""
    left = x - size / 2
    right = x + size / 2
    bottom = y - size / 2
    top = y + size / 2

    if len(genera) <= 1:
        color = genus_to_color.get(genera[0], "black") if genera else "white"
        rect = Rectangle(
            (left, bottom), size, size,
            facecolor=color, edgecolor="black", linewidth=0.35, zorder=3
        )
        ax.add_patch(rect)
        return

    # diagonal bands: make a little grid where (x+y)/2 decides which color each pixel gets
    n = len(genera)
    colors = [genus_to_color.get(g, "black") for g in genera]
    grid = np.add.outer(np.linspace(0, 1, band_res), np.linspace(0, 1, band_res)) / 2.0
    bands = np.minimum((grid * n).astype(int), n - 1)
    cmap = ListedColormap(colors)
    ax.imshow(
        bands,
        cmap=cmap,
        interpolation="nearest",
        extent=[left, right, bottom, top],
        origin="lower",
        zorder=3,
        aspect="auto",
    )
    outline = Rectangle(
        (left, bottom), size, size,
        facecolor="none", edgecolor="black", linewidth=0.35, zorder=4
    )
    ax.add_patch(outline)


# not used anymore, was for the legend
def make_diagonal_split_proxy(color1: str, color2: str):
    arr = np.array([[0, 1], [0, 0]])
    cmap = ListedColormap([color1, color2])
    return arr, cmap


# fig 01
def make_origin_map(df, outdir, top_genera):
    cell_records = []
    for (phage, aatrna), group in df.groupby(["phage", "aatrna"], sort=False):
        info = cell_summary(group)
        cell_records.append({"phage": phage, "aatrna": aatrna, **info})
    cells = pd.DataFrame(cell_records)

    # phages w/ most trnas on top, most common trna types on the left
    phage_order = df.groupby("phage").size().sort_values(ascending=False).index.tolist()
    aatrna_order = (
        cells.groupby("aatrna")["phage"].nunique().sort_values(ascending=False).index.tolist()
    )

    # count genera only from hits that werent tied, top N (--top-genera) get their own color, rest = black "other"
    # paper says genera w/ >=2 unambiguous hits get their own color, so check the top N cutoff lands on that
    unambiguous_rows = []
    for _, row in df.iterrows():
        if row.get("closest_hit_status") != "bacterial_hit_found":
            continue
        tied_genera = set()
        tie_count = 0
        if "exact_best_tied_genus_count" in df.columns:
            tie_count = pd.to_numeric(
                pd.Series([row.get("exact_best_tied_genus_count", "")]),
                errors="coerce",
            ).fillna(0).iloc[0]
        if tie_count > 1 and "exact_best_tied_genera" in df.columns:
            tied_genera = parse_semicolon_set(row.get("exact_best_tied_genera", ""))
        if len(tied_genera) > 1:
            continue
        genus = clean_text(row.get("best_bacterial_genus", ""))
        if genus:
            unambiguous_rows.append(genus)

    genus_counts = pd.Series(Counter(unambiguous_rows), dtype="int64").sort_values(ascending=False)
    named_genera = genus_counts.head(top_genera).index.tolist()
    named_set = set(named_genera)
    default_colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    genus_to_color = {genus: default_colors[i % len(default_colors)] for i, genus in enumerate(named_genera)}

    other_genus_counts = genus_counts.loc[~genus_counts.index.isin(named_genera)].sort_values(ascending=False)
    # write out which genera got lumped into other
    other_list_path = outdir / "01_other_bacterial_genera_list.txt"
    with other_list_path.open("w") as handle:
        handle.write("OTHER BACTERIAL GENERA POOLED IN FIGURE 01\n")
        handle.write("=========================================\n\n")
        handle.write(f"Top named genera shown individually: {top_genera}\n\n")
        if other_genus_counts.empty:
            handle.write("No pooled 'Other bacterial genus' entries.\n")
        else:
            handle.write("Genus\tUnambiguous_tRNA_occurrences\n")
            for genus, count in other_genus_counts.items():
                handle.write(f"{genus}\t{int(count)}\n")

    xmap = {name: i for i, name in enumerate(aatrna_order)}
    ymap = {name: i for i, name in enumerate(phage_order)}

    width = max(13, 0.42 * len(aatrna_order) + 5)
    height = max(9, 0.28 * len(phage_order) + 3)
    fig, ax = plt.subplots(figsize=(width, height))
    # leave room on the right for the legend
    fig.subplots_adjust(right=0.76)

    # square = genus, circle = hit but no genus, x = no hit
    for _, row in cells.iterrows():
        x = xmap[row["aatrna"]]
        y = ymap[row["phage"]]
        if row["status"] == "genus":
            draw_cell_square(ax, x, y, row["genera"], genus_to_color, size=0.74)
        elif row["status"] == "hit_no_genus":
            ax.scatter([x], [y], marker="o", s=48, facecolors="none", edgecolors="black", linewidths=0.8, zorder=3)
        else:
            ax.scatter([x], [y], marker="x", s=42, color="black", linewidths=1, zorder=3)

    ax.set_xlim(-0.7, len(aatrna_order) - 0.3)
    ax.set_ylim(len(phage_order) - 0.3, -0.7)
    ax.set_aspect('equal', adjustable='box')
    ax.set_xticks(range(len(aatrna_order)))
    ax.set_xticklabels(aatrna_order, rotation=60, ha="right", fontsize=8)
    ax.set_yticks(range(len(phage_order)))
    ax.set_yticklabels(phage_order, fontsize=8)
    ax.set_xlabel("AA-tRNA identity (amino acid–anticodon)")
    ax.set_ylabel("Phage")
    ax.set_title("Closest bacterial genus associated with each phage-encoded tRNA")
    ax.grid(alpha=0.10)

    # legend
    legend_handles = [
        Patch(facecolor=genus_to_color[genus], edgecolor="black", linewidth=0.25, label=genus)
        for genus in named_genera
    ]
    all_matrix_genera = {genus for genera in cells.loc[cells["status"] == "genus", "genera"] for genus in genera}
    if any(genus not in named_set for genus in all_matrix_genera):
        legend_handles.append(Patch(facecolor="black", edgecolor="black", label="Other bacterial genus"))

    legend_handles.extend([
        Patch(facecolor="lightgray", edgecolor="black", hatch='//', label="Tied/disagreeing closest genera"),
        Line2D([0], [0], marker="o", linestyle="None", markerfacecolor="none", markeredgecolor="black", label="Bacterial hit, genus unavailable"),
        Line2D([0], [0], marker="x", linestyle="None", color="black", label="No bacterial hit retrieved"),
    ])

    ax.legend(
        handles=legend_handles,
        title="Closest bacterial genus",
        bbox_to_anchor=(1.01, 1.0),
        loc="upper left",
        frameon=True,
        framealpha=0.95,
        fontsize=7.5,
        title_fontsize=9,
        borderaxespad=0.0,
    )

    # little bar chart in the bottom right showing how often each genus shows up
    inset = inset_axes(ax, width="27%", height="27%", loc="lower right", borderpad=1.0)
    named_counts = [int(genus_counts.get(genus, 0)) for genus in named_genera]
    other_count = int(other_genus_counts.sum()) if len(other_genus_counts) else 0
    bar_labels = list(named_genera)
    bar_values = list(named_counts)
    bar_colors = [genus_to_color[g] for g in named_genera]
    if other_count > 0:
        bar_labels.append("Other")
        bar_values.append(other_count)
        bar_colors.append("black")
    filtered = [(lab, val, col) for lab, val, col in zip(bar_labels, bar_values, bar_colors) if val > 0]
    if filtered:
        bar_labels, bar_values, bar_colors = zip(*filtered)
        bar_labels = list(bar_labels)[::-1]
        bar_values = list(bar_values)[::-1]
        bar_colors = list(bar_colors)[::-1]
        bars = inset.barh(bar_labels, bar_values, color=bar_colors)
        inset.set_title("Genus frequency", fontsize=8)
        inset.set_xlabel("Count", fontsize=7)
        inset.tick_params(axis="x", labelsize=6)
        inset.tick_params(axis="y", labelsize=6)
        inset.grid(axis="x", alpha=0.12)
        inset.set_facecolor("white")
        max_val = max(bar_values)
        inset.set_xlim(0, max_val * 1.18 if max_val > 0 else 1)
        for bar, value in zip(bars, bar_values):
            inset.text(value, bar.get_y() + bar.get_height() / 2, f" {value}", va="center", fontsize=6)

    fig.suptitle("Bacterial taxonomic associations of phage-encoded tRNAs", y=0.995, fontsize=13)
    save_figure(fig, outdir / "01_phage_by_aatrna_closest_genus")

    return {"named_genera": named_genera, "other_genus_counts": other_genus_counts, "other_list_path": other_list_path}


# 02: % of each phages trnas that got a bacterial hit
def make_hit_coverage(df, outdir):
    rows = []
    for phage, group in df.groupby("phage"):
        total = len(group)
        found = int((group["closest_hit_status"] == "bacterial_hit_found").sum())
        rows.append({"phage": phage, "total": total, "found": found, "percent": 100 * found / total if total else math.nan})
    plot = pd.DataFrame(rows).sort_values(["percent", "total"], ascending=[True, True])
    labels = [f"{p} ({f}/{t})" for p, f, t in zip(plot["phage"], plot["found"], plot["total"])]
    fig, ax = plt.subplots(figsize=(10, max(7, 0.28 * len(plot) + 2.5)))
    bars = ax.barh(labels, plot["percent"])
    ax.set_xlim(0, 100)
    ax.set_xlabel("tRNAs with a retrieved bacterial hit (%)")
    ax.set_ylabel("Phage (retrieved/total tRNAs)")
    ax.set_title("Coverage of closest-bacterial-hit assignments by phage")
    ax.grid(axis="x", alpha=0.18)
    for bar, value in zip(bars, plot["percent"]):
        ax.text(min(value + 1, 98), bar.get_y() + bar.get_height() / 2, f"{value:.0f}%", va="center", fontsize=8)
    save_figure(fig, outdir / "02_bacterial_hit_coverage_by_phage")


# 03: within a phage, how many of its trnas point to the same (most common) genus
def make_phage_concordance(df, outdir, min_genus):
    rows = []
    for phage, group in df.groupby("phage"):
        hits = group[(group["closest_hit_status"] == "bacterial_hit_found") & (group["best_bacterial_genus"].fillna("").astype(str).str.strip() != "")]
        if len(hits) < min_genus:
            continue
        counts = Counter(clean_text(x) for x in hits["best_bacterial_genus"] if clean_text(x))
        if not counts:
            continue
        max_n = max(counts.values())
        winners = sorted(genus for genus, count in counts.items() if count == max_n)
        rows.append({"phage": phage, "n": len(hits), "dominant_genus": "; ".join(winners), "concordance": 100 * max_n / len(hits)})
    if not rows:
        return
    plot = pd.DataFrame(rows).sort_values(["concordance", "n"])
    labels = [f"{p} (n={n})" for p, n in zip(plot["phage"], plot["n"])]
    fig, ax = plt.subplots(figsize=(10, max(7, 0.28 * len(plot) + 2.5)))
    bars = ax.barh(labels, plot["concordance"])
    ax.set_xlim(0, 100)
    ax.set_xlabel("tRNAs matching the phage's dominant closest bacterial genus (%)")
    ax.set_ylabel("Phage (n = tRNAs with genus assignment)")
    ax.set_title("Within-phage consistency of closest bacterial genus")
    ax.grid(axis="x", alpha=0.18)
    for bar, value in zip(bars, plot["concordance"]):
        ax.text(min(value + 1, 98), bar.get_y() + bar.get_height() / 2, f"{value:.0f}%", va="center", fontsize=8)
    save_figure(fig, outdir / "03_within_phage_genus_concordance")


# 04: same idea but per trna type across phages
def make_aatrna_concordance(df, outdir, min_occurrences, min_phages):
    rows = []
    for aatrna, group in df.groupby("aatrna"):
        hit_group = group[(group["closest_hit_status"] == "bacterial_hit_found") & (group["best_bacterial_genus"].fillna("").astype(str).str.strip() != "")]
        phage_count = hit_group["phage"].nunique()
        if len(hit_group) < min_occurrences or phage_count < min_phages:
            continue
        counts = Counter(clean_text(x) for x in hit_group["best_bacterial_genus"] if clean_text(x))
        if not counts:
            continue
        max_n = max(counts.values())
        winners = sorted(genus for genus, count in counts.items() if count == max_n)
        rows.append({"aatrna": aatrna, "n": len(hit_group), "phages": phage_count, "dominant_genus": "; ".join(winners), "concordance": 100 * max_n / len(hit_group)})
    if not rows:
        return
    plot = pd.DataFrame(rows).sort_values(["concordance", "phages"])
    labels = [f"{name} ({nph} phages; n={n})" for name, nph, n in zip(plot["aatrna"], plot["phages"], plot["n"])]
    fig, ax = plt.subplots(figsize=(10, max(7, 0.30 * len(plot) + 2.5)))
    bars = ax.barh(labels, plot["concordance"])
    ax.set_xlim(0, 100)
    ax.set_xlabel("Occurrences matching the AA-tRNA's dominant closest bacterial genus (%)")
    ax.set_ylabel("AA-tRNA identity")
    ax.set_title("Across-phage consistency of closest bacterial genus by AA-tRNA")
    ax.grid(axis="x", alpha=0.18)
    for bar, value in zip(bars, plot["concordance"]):
        ax.text(min(value + 1, 98), bar.get_y() + bar.get_height() / 2, f"{value:.0f}%", va="center", fontsize=8)
    save_figure(fig, outdir / "04_aatrna_genus_concordance")


def make_quality_scatter(df, outdir):
    """
    supplemental fig 05, how good the closest bacterial hits actually are
    one dot per unique (deduped) trna seq
    x = query coverage, y = % identity
    blue = one genus, orange = best hit tied across >1 genus
    """
    hits = df[
        df["closest_hit_status"] == "bacterial_hit_found"
    ].copy()

    ensure_numeric(
        hits,
        [
            "best_percent_identity",
            "best_query_coverage",
            "exact_best_tied_genus_count",
        ],
    )

    hits = hits[
        hits["best_percent_identity"].notna()
        & hits["best_query_coverage"].notna()
    ].copy()

    if hits.empty:
        return

    records = []

    # collapse to one row per unique seq
    for rep, group in hits.groupby("representative_query_id"):
        first = group.iloc[0]

        if "exact_best_tied_genus_count" in group.columns:
            max_tied_genera = pd.to_numeric(
                group["exact_best_tied_genus_count"],
                errors="coerce",
            ).fillna(0).max()
        else:
            max_tied_genera = 0

        records.append(
            {
                "representative_query_id": rep,
                "best_query_coverage": float(first["best_query_coverage"]),
                "best_percent_identity": float(first["best_percent_identity"]),
                "multi_genus_tie": bool(max_tied_genera > 1),
                "phage": str(first["phage"]),
                "aatrna": str(first["aatrna"]),
            }
        )

    quality = pd.DataFrame(records)

    # distance from 100/100 corner, bigger = worse match (not plotted, was for checking outliers)
    quality["outlier_distance"] = (
        (100 - quality["best_query_coverage"]) ** 2
        + (100 - quality["best_percent_identity"]) ** 2
    ) ** 0.5

    fig, ax = plt.subplots(figsize=(8.5, 7))

    unique = quality[~quality["multi_genus_tie"]]
    tied = quality[quality["multi_genus_tie"]]

    if not unique.empty:
        ax.scatter(
            unique["best_query_coverage"],
            unique["best_percent_identity"],
            s=46,
            marker="o",
            alpha=0.75,
            color="blue",
            label="Single closest-genus assignment",
        )

    if not tied.empty:
        ax.scatter(
            tied["best_query_coverage"],
            tied["best_percent_identity"],
            s=52,
            marker="o",
            alpha=0.80,
            color="orange",
            label="Exact-best hits span >1 genus",
        )

    ax.set_xlim(0, 102)
    ax.set_ylim(0, 102)
    ax.set_xlabel("Query coverage of closest bacterial hit (%)")
    ax.set_ylabel("Nucleotide identity of closest bacterial hit (%)")
    ax.set_title(
        "Similarity and ambiguity of closest bacterial tRNA homologs"
    )
    ax.grid(alpha=0.18)
    ax.legend(frameon=False, loc="lower left")

    save_figure(
        fig,
        outdir / "Supplemental_05_closest_hit_identity_vs_coverage",
    )

    # delete the old non supplemental named version
    for suffix in [".png", ".pdf"]:
        old = outdir / f"05_closest_hit_identity_vs_coverage{suffix}"
        if old.exists():
            old.unlink()


# 06: how often each trna type has a tied best hit across genera
def make_tie_frequency(df, outdir, min_occurrences):
    if "exact_best_tied_genus_count" not in df.columns:
        return
    temp = df.copy()
    temp["tie_count"] = pd.to_numeric(temp["exact_best_tied_genus_count"], errors="coerce").fillna(0)
    rows = []
    for aatrna, group in temp.groupby("aatrna"):
        hits = group[group["closest_hit_status"] == "bacterial_hit_found"]
        if len(hits) < min_occurrences:
            continue
        tied = int((hits["tie_count"] > 1).sum())
        rows.append({"aatrna": aatrna, "n": len(hits), "tie_percent": 100 * tied / len(hits)})
    if not rows:
        return
    plot = pd.DataFrame(rows).sort_values(["tie_percent", "n"])
    labels = [f"{name} (n={n})" for name, n in zip(plot["aatrna"], plot["n"])]
    fig, ax = plt.subplots(figsize=(10, max(7, 0.30 * len(plot) + 2.5)))
    bars = ax.barh(labels, plot["tie_percent"])
    ax.set_xlim(0, 100)
    ax.set_xlabel("Occurrences with exact-best hits spanning >1 bacterial genus (%)")
    ax.set_ylabel("AA-tRNA identity")
    ax.set_title("Ambiguity of closest bacterial genus by AA-tRNA")
    ax.grid(axis="x", alpha=0.18)
    for bar, value in zip(bars, plot["tie_percent"]):
        ax.text(min(value + 1, 98), bar.get_y() + bar.get_height() / 2, f"{value:.0f}%", va="center", fontsize=8)
    save_figure(fig, outdir / "06_best_hit_genus_tie_frequency")


# clean up an old figure that got replaced
def remove_legacy_files(outdir: Path):
    for stem in ["06_closest_bacterial_genus_counts"]:
        for suffix in [".png", ".pdf"]:
            old = outdir / f"{stem}{suffix}"
            if old.exists():
                old.unlink()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=None)
    parser.add_argument("--top-genera", type=int, default=15)
    parser.add_argument("--min-phage-genus", type=int, default=2)
    parser.add_argument("--min-aatrna-occurrences", type=int, default=2)
    parser.add_argument("--min-aatrna-phages", type=int, default=2)
    args = parser.parse_args()

    input_path = choose_input(args.input)
    outdir = input_path.parent / "visuals_updated"
    outdir.mkdir(parents=True, exist_ok=True)

    print(f"Using input: {input_path}")
    print(f"Writing visuals to: {outdir}")
    print(f"Figure 01 named genera: top {args.top_genera}")

    df = pd.read_csv(input_path, sep="\t", dtype=str, keep_default_na=False)
    require_columns(df, ["phage", "aa", "anticodon", "aatrna", "representative_query_id", "closest_hit_status", "best_bacterial_genus", "best_percent_identity", "best_query_coverage"])
    df = biological_only(df)

    # make all the figs
    fig01_info = make_origin_map(df, outdir, args.top_genera)
    make_hit_coverage(df, outdir)
    make_phage_concordance(df, outdir, args.min_phage_genus)
    make_aatrna_concordance(df, outdir, args.min_aatrna_occurrences, args.min_aatrna_phages)
    make_quality_scatter(df, outdir)
    make_tie_frequency(df, outdir, args.min_aatrna_occurrences)
    remove_legacy_files(outdir)

    # numbers for the summary txt
    total = len(df)
    found = int((df["closest_hit_status"] == "bacterial_hit_found").sum())
    no_hit = total - found
    genus_assigned = int(((df["closest_hit_status"] == "bacterial_hit_found") & (df["best_bacterial_genus"].astype(str).str.strip() != "")).sum())
    if "exact_best_tied_genus_count" in df.columns:
        tie_counts = pd.to_numeric(df["exact_best_tied_genus_count"], errors="coerce").fillna(0)
        multi_genus_ties = int((tie_counts > 1).sum())
    else:
        multi_genus_ties = 0

    other_preview = fig01_info["other_genus_counts"].head(25)
    other_preview_text = "None" if other_preview.empty else "\n".join(f"  {genus}: {int(count)}" for genus, count in other_preview.items())

    summary = f"""trna visuals

input: {input_path}
tRNAs plotted: {total}
w/ a bacterial hit: {found}
no bacterial hit: {no_hit}
w/ a closest genus: {genus_assigned}
best hits tied across >1 genus: {multi_genus_ties}

01_phage_by_aatrna_closest_genus
rows = phages, columns = aa-tRNA, color = closest genus
split square = tied genera, black = other genus, X = no hit, blank = no tRNA
inset = counts of unambiguous genus calls

genera shown: {", ".join(fig01_info["named_genera"]) if fig01_info["named_genera"] else "none"}
other genera list: {fig01_info["other_list_path"]}
{other_preview_text}
"""
    (outdir / "visual_summary.txt").write_text(summary)
    print("\n" + summary)
    print("done")


if __name__ == "__main__":
    main()
