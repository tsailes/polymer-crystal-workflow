"""Plot the actual PA6 round-1 group sizes, diameters and energy distributions."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis", type=Path, default=ROOT / "analyses/pa6_structural_round1_20261202")
    args = parser.parse_args()
    analysis = args.analysis.resolve()
    if any(analysis.is_relative_to(ROOT / p) for p in ("snapshot", "snapshot_pa6")):
        parser.error("Do not write figures into frozen snapshots")
    clusters = read_csv(analysis / "clusters.csv")
    members = read_csv(analysis / "members.csv")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "svg.fonttype": "none",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(3, 1, figsize=(15, 10), sharex=True,
                             gridspec_kw={"height_ratios": [1.0, 1.0, 1.25]})
    x = np.arange(len(clusters))
    sizes = np.array([int(row["member_count"]) for row in clusters])
    axes[0].bar(x, sizes, color="#326B71", width=.69)
    for i, size in enumerate(sizes):
        axes[0].text(i, size + .12, str(size), ha="center", va="bottom", fontsize=8.7)
    axes[0].set_ylim(0, sizes.max() + 1.4)
    axes[0].set_ylabel("Candidates per group")
    axes[0].set_title("A  Complete-link groups: every within-group pair passes", loc="left", fontweight="bold")
    rms = np.array([float(row["max_pair_rms_A"]) / .10 for row in clusters])
    maximum = np.array([float(row["max_pair_displacement_A"]) / .20 for row in clusters])
    axes[1].bar(x - .17, rms, width=.31, label="Largest pair RMSD / 0.10 Å", color="#326B71")
    axes[1].bar(x + .17, maximum, width=.31, label="Largest pair displacement / 0.20 Å", color="#A4C4C5")
    axes[1].axhline(1, color="#A95348", lw=1.2, ls="--")
    axes[1].set_ylim(0, 1.17)
    axes[1].set_ylabel("Fraction of limit")
    axes[1].set_title("B  Observed group diameters relative to the declared geometry limits", loc="left", fontweight="bold")
    axes[1].legend(loc="upper right", bbox_to_anchor=(1, 1.05), ncol=2, frameon=False, fontsize=9)
    group_members = {row["group_id"]: [] for row in clusters}
    for row in members:
        group_members[row["group_id"]].append(row)
    for i, cluster in enumerate(clusters):
        points = sorted(group_members[cluster["group_id"]], key=lambda row: float(row["relative_energy_meV_per_repeat"]))
        energies = [float(row["relative_energy_meV_per_repeat"]) for row in points]
        axes[2].plot([i, i], [min(energies), max(energies)], color="#AAB2B7", lw=1.4, zorder=1)
        offsets = np.linspace(-.16, .16, len(points)) if len(points) > 1 else np.array([0.])
        axes[2].scatter(i + offsets, energies, color="#7B8C97", s=20, alpha=.85, zorder=2)
        axes[2].scatter(i + offsets[0], energies[0], color="#CC713A", marker="D", s=31, zorder=3)
    axes[2].scatter([], [], color="#7B8C97", s=20, label="All 108 endpoints")
    axes[2].scatter([], [], color="#CC713A", marker="D", s=31, label="Lowest-energy group representatives")
    axes[2].set_ylabel("Relative energy\n(meV / C₆H₁₁NO)")
    axes[2].set_title("C  Energy ranks representatives; it is not a group-membership cutoff", loc="left", fontweight="bold")
    axes[2].legend(loc="upper left", ncol=2, frameon=False, fontsize=9)
    axes[2].set_ylim(bottom=-1)
    axes[2].set_xticks(x, [row["group_id"] for row in clusters], rotation=90)
    axes[2].set_xlabel("Groups ordered by representative energy; four-digit candidate IDs are in clusters.csv")
    for ax in axes:
        ax.grid(axis="y", alpha=.16)
        ax.set_axisbelow(True)
        ax.set_xlim(-.7, len(clusters) - .3)
    fig.suptitle(f"PA6: 108 endpoints → {len(clusters)} small structural groups", x=.065, y=.985,
                 ha="left", fontsize=18, fontweight="bold")
    fig.text(.065, .95, "Same periodic covalent and H-bond graphs + one whole-crystal alignment: RMSD ≤ 0.10 Å; max ≤ 0.20 Å.",
             ha="left", fontsize=11, color="#47545C")
    fig.text(.065, .018, "All candidates retain 4 covalent chains, 8 H-bond contacts and 2 periodic ac sheets. "
             "Singleton group diameters are shown as zero. No quantum optimization rerun.", fontsize=9, color="#47545C")
    fig.subplots_adjust(left=.065, right=.985, top=.90, bottom=.12, hspace=.43)
    figures = analysis / "figures"
    figures.mkdir(exist_ok=True)
    for extension in ("png", "svg"):
        path = figures / f"pa6_structural_round1_overview.{extension}"
        fig.savefig(path, dpi=200, facecolor="white")
        if extension == "svg":
            path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines()) + "\n")
    plt.close(fig)
    print(figures / "pa6_structural_round1_overview.png")


if __name__ == "__main__":
    main()
