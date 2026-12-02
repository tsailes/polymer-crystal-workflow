"""Draw the full-batch PA6 cluster evidence and cutoff sensitivity."""

import argparse
import csv
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle


SOURCE = Path(__file__).resolve().parent
INK = "#223438"
GRAY = "#829195"
TEAL = "#08796F"
LIGHT = "#DFF1EB"
ORANGE = "#AF572D"
GEOMETRY_LIMIT = 0.05
XRD_LIMIT = 0.9999
XRD_ERROR = 1 - XRD_LIMIT


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def pair_data(source):
    rows = read_csv(source / "pair_comparison.csv")
    ids = [(row["id1"], row["id2"]) for row in rows]
    endpoints = sorted({item for pair in ids for item in pair})
    if len(endpoints) != 108 or ids != list(combinations(endpoints, 2)):
        raise ValueError("The pair table must contain all 5,778 unique pairs of 108 endpoints in ID order.")
    distance = np.array([float(row["max_displacement_A"]) for row in rows])
    cosine = np.array([float(row["xrd_cosine"]) for row in rows])
    xrd_pass = cosine > XRD_LIMIT
    strict = (distance < GEOMETRY_LIMIT) & xrd_pass
    for row, geometry_ok, xrd_ok, both_ok in zip(rows, distance < GEOMETRY_LIMIT, xrd_pass, strict, strict=True):
        flags = [row[key] == "True" for key in ("geometry_pass", "xrd_pass", "both_pass")]
        if flags != [geometry_ok, xrd_ok, both_ok]:
            raise ValueError(f"Stored and calculated cutoffs disagree for {row['id1']}/{row['id2']}.")
    return ids, distance, 1 - cosine, xrd_pass, strict


def set_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "axes.linewidth": 0.7,
        "text.color": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
    })


def panel_title(ax, label, title):
    ax.set_title(f"{label}   {title}", loc="left", fontsize=9.4, weight="bold", pad=8)


def plot_pairs(ax, x, y, xrd_pass, strict, *, scale=1):
    x_min, _ = ax.get_xlim()
    y_min, _ = ax.get_ylim()
    ax.add_patch(Rectangle((x_min, y_min), GEOMETRY_LIMIT - x_min, scale * XRD_ERROR - y_min,
                           facecolor=LIGHT, edgecolor="none", zorder=0))
    ax.axvline(GEOMETRY_LIMIT, lw=0.8, ls="--", color=TEAL, zorder=1)
    ax.axhline(XRD_ERROR * scale, lw=0.8, ls="--", color=TEAL, zorder=1)
    ax.scatter(x[~xrd_pass], scale * y[~xrd_pass], s=4.5, color=GRAY,
               alpha=0.40, linewidths=0, zorder=2)
    xrd_only = xrd_pass & ~strict
    ax.scatter(x[xrd_only], scale * y[xrd_only], s=17, color=ORANGE,
               edgecolors="white", linewidths=0.35, zorder=3)
    ax.scatter(x[strict], scale * y[strict], s=29, marker="D", color=TEAL,
               edgecolors="white", linewidths=0.5, zorder=4)


def plot_sensitivity(ax, source):
    rows = read_csv(source / "threshold_sensitivity.csv")
    geometry = sorted({float(row["max_displacement_below_A"]) for row in rows})
    cosines = sorted({float(row["cosine_above"]) for row in rows}, reverse=True)
    counts = {(float(row["cosine_above"]), float(row["max_displacement_below_A"])):
              int(row["cluster_count"]) for row in rows}
    matrix = np.array([[counts[cosine, distance] for distance in geometry] for cosine in cosines])
    colors = LinearSegmentedColormap.from_list("group_count", ["#E3F2ED", "#98CCBD", TEAL])
    ax.imshow(matrix, cmap=colors, vmin=45, vmax=107, aspect="auto")
    for row, col in np.ndindex(matrix.shape):
        strict = geometry[col] == GEOMETRY_LIMIT and cosines[row] == XRD_LIMIT
        ax.text(col, row, str(matrix[row, col]), ha="center", va="center",
                color="white" if matrix[row, col] >= 100 else INK,
                weight="bold" if strict else "normal", size=10)
        if strict:
            ax.add_patch(Rectangle((col - .49, row - .49), .98, .98, fill=False,
                                   clip_on=False, edgecolor=INK, linewidth=1.2))
    ax.set(xticks=range(len(geometry)), xticklabels=[f"{distance:.2f}" for distance in geometry],
           yticks=range(len(cosines)), yticklabels=[f">{cosine:g}" for cosine in cosines],
           xlabel="Maximum-displacement cutoff (Å)", ylabel="XRD cosine")
    ax.set_xticks(np.arange(.5, len(geometry) - .5), minor=True)
    ax.set_yticks(np.arange(.5, len(cosines) - .5), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.0)
    ax.tick_params(axis="both", which="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)


def draw(source, output):
    ids, distance, error, xrd_pass, strict = pair_data(source)
    set_style()
    fig = plt.figure(figsize=(183 / 25.4, 109 / 25.4), facecolor="white")
    overview = fig.add_axes([.112, .230, .414, .667])
    zoom = fig.add_axes([.665, .574, .300, .323])
    sensitivity = fig.add_axes([.665, .166, .300, .232])

    panel_title(overview, "a", f"Joint cutoff across {len(ids):,} pairs")
    overview.set(xscale="log", yscale="log", xlim=(.038, 3.12), ylim=(1.6e-5, .050),
                 xlabel="Maximum atomic displacement (Å)", ylabel="1 − simulated XRD cosine")
    overview.set_xticks([.05, .10, .2, .5, 1, 2], ["0.05", "0.10", "0.2", "0.5", "1", "2"])
    overview.set_yticks([1e-4, 1e-3, 1e-2], [r"$10^{-4}$", r"$10^{-3}$", r"$10^{-2}$"])
    overview.minorticks_off()
    plot_pairs(overview, distance, error, xrd_pass, strict)

    panel_title(zoom, "b", "Pairs near the cutoffs")
    zoom.set(xlim=(.037, .163), ylim=(0, 141), xlabel="Maximum atomic displacement (Å)",
             ylabel=r"$(1-\mathrm{cosine})\times10^{6}$")
    zoom.set_xticks([.05, .075, .10, .125, .15], ["0.05", "0.075", "0.10", "0.125", "0.15"])
    zoom.set_yticks([0, 50, 100])
    plot_pairs(zoom, distance, error, xrd_pass, strict, scale=1e6)
    for pair, position in [(('0577', '1363'), (.055, 117)), (('2316', '4476'), (.060, 10))]:
        index = ids.index(pair)
        if not strict[index]:
            raise ValueError(f"Expected strict merge is missing for {pair}.")
        zoom.annotate(" / ".join(pair), (distance[index], 1e6 * error[index]), xytext=position,
                      color=TEAL, fontsize=7.3,
                      arrowprops={"arrowstyle": "-", "color": TEAL, "lw": .75, "shrinkB": 3})

    panel_title(sensitivity, "c", "Complete-linkage group count")
    plot_sensitivity(sensitivity, source)

    handles = [
        Line2D([], [], ls="none", marker="o", ms=4, color=GRAY, label=f"Fails XRD    {(~xrd_pass).sum():,}"),
        Line2D([], [], ls="none", marker="o", ms=4, color=ORANGE,
               label=f"Passes XRD only    {(xrd_pass & ~strict).sum():,}"),
        Line2D([], [], ls="none", marker="D", ms=4, color=TEAL, label=f"Passes both    {strict.sum():,}"),
    ]
    overview.legend(handles=handles, loc="upper left", bbox_to_anchor=(-.015, -.17),
                    frameon=False, fontsize=7.5, handletextpad=.45, borderaxespad=0,
                    ncols=2, columnspacing=.75)
    output.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf", "svg"):
        fig.savefig(output / f"PA6_clustering.{extension}", dpi=600, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--output", type=Path, default=SOURCE.parent / "figures")
    options = parser.parse_args()
    draw(options.source, options.output)
