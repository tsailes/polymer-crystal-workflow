"""Export the PA6 energy and endpoint verification figure from its source CSV."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from math import isclose
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "PA6_energy_source.csv"
FIGURES = HERE.parent / "figures"
INK = "#223438"
SLATE = "#526B74"
GRAY = "#9CAEB4"
TEAL = "#08796F"
BLUE = "#446D94"
PAIR_COLORS = {16: BLUE, 43: TEAL}


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def refresh(calculations):
    campaign = calculations / "nylon6_external_108_gfn2" / "results"
    cluster = calculations / "nylon6_first_round_clustering" / "results"
    cluster_summary = json.loads((cluster / "summary.json").read_bytes())
    manifest = json.loads((campaign / "manifest.json").read_bytes())
    checks = json.loads((campaign / "verification_summary.json").read_bytes())
    input_csv = campaign / "candidates.csv"
    if hashlib.sha256(input_csv.read_bytes()).hexdigest() != cluster_summary["input_manifest_sha256"]:
        raise ValueError("Candidate input differs from the clustering input manifest.")

    candidates = read_csv(input_csv)
    endpoints = {row["id"]: row for row in read_csv(cluster / "endpoints.csv")}
    members = {row["id"]: row for row in read_csv(cluster / "clusters.csv")}
    identifiers = {row["candidate"].removeprefix("nylon6_") for row in candidates}
    if len(candidates) != 108 or len(identifiers) != 108 or identifiers != endpoints.keys() or identifiers != members.keys():
        raise ValueError("Candidates, endpoints, and assignments must contain the same 108 unique IDs.")

    n_repeat = cluster_summary["repeat_units_per_cell"]
    n_atoms = sum(cluster_summary["composition"].values())
    limits = {
        "projected_force_limit_eV_A": manifest["fmax_projected_eV_A_lt"],
        "energy_delta_limit_meV_atom": manifest["energy_delta_meV_atom_lt"],
        "raw_force_delta_limit_eV_A": manifest["raw_force_delta_eV_A_lt"],
    }
    ordered = sorted(candidates, key=lambda row: (float(row["energy_eV_cell"]), row["candidate"]))
    zero_a = float(ordered[0]["energy_eV_cell"])
    zero_d = min(record["reference_energy_eV_cell"] for record in checks.values())
    counts = Counter(int(member["cluster"]) for member in members.values())
    first_member = set()
    records = []
    for rank, row in enumerate(ordered, start=1):
        candidate = row["candidate"]
        identifier = candidate.removeprefix("nylon6_")
        check = checks[candidate]
        if (row["optimization"], row["verification"], check["status"], check["common_grade"], check["reference_grade"]) != (
            "converged", "accepted", "accepted", "A", "D"
        ):
            raise ValueError(f"Unexpected optimization or verification status for {candidate}.")
        energy_a = float(row["energy_eV_cell"])
        energy_d = check["reference_energy_eV_cell"]
        delta_energy = abs(energy_d - energy_a) * 1000 / n_atoms
        if energy_a != check["common_energy_eV_cell"] or energy_a != float(endpoints[identifier]["energy_eV_cell"]):
            raise ValueError(f"A-grade energy mismatch for {candidate}.")
        if not isclose(delta_energy, check["delta_energy_meV_atom"], abs_tol=1e-13):
            raise ValueError(f"A–D energy difference mismatch for {candidate}.")
        relative = (energy_a - zero_a) * 1000 / n_repeat
        comparison = (
            row["relative_meV_C6H11NO_among_accepted"],
            endpoints[identifier]["relative_energy_meV_per_repeat"],
            members[identifier]["relative_energy_meV_per_repeat"],
        )
        if not all(isclose(relative, float(value), abs_tol=1e-10) for value in comparison):
            raise ValueError(f"Relative energy mismatch for {candidate}.")

        cluster_id = int(members[identifier]["cluster"])
        force_a = check["common_projected_fmax_eV_A"]
        force_d = check["reference_projected_fmax_eV_A"]
        raw_force_delta = check["max_raw_force_vector_delta_eV_A"]
        force_max = max(force_a, force_d)
        if (force_max >= limits["projected_force_limit_eV_A"]
                or delta_energy >= limits["energy_delta_limit_meV_atom"]
                or raw_force_delta >= limits["raw_force_delta_limit_eV_A"]):
            raise ValueError(f"An endpoint failed the recorded acceptance limits for {candidate}.")
        records.append({
            "rank_A": rank,
            "candidate_id": identifier,
            "cluster": cluster_id,
            "cluster_size": counts[cluster_id],
            "lowest_energy_member": cluster_id not in first_member,
            "ionic_steps": int(row["ionic_steps"]),
            "energy_A_eV_cell": energy_a,
            "energy_D_eV_cell": energy_d,
            "relative_A_meV_repeat": relative,
            "relative_D_meV_repeat": (energy_d - zero_d) * 1000 / n_repeat,
            "projected_force_A_eV_A": force_a,
            "projected_force_D_eV_A": force_d,
            "max_projected_force_eV_A": force_max,
            "abs_delta_energy_meV_atom": delta_energy,
            "max_raw_force_delta_eV_A": raw_force_delta,
            **limits,
            "energy_delta_over_limit": delta_energy / limits["energy_delta_limit_meV_atom"],
            "raw_force_delta_over_limit": raw_force_delta / limits["raw_force_delta_limit_eV_A"],
        })
        first_member.add(cluster_id)

    for rank_d, record in enumerate(sorted(records, key=lambda row: row["energy_D_eV_cell"]), start=1):
        record["rank_D"] = rank_d
    with SOURCE.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def panel_label(ax, letter, title):
    ax.text(0, 1.064, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="baseline")
    ax.text(0.075, 1.064, title, transform=ax.transAxes, fontsize=8.3, fontweight="bold", va="baseline")


def plot_energy(ax, rows, singleton_size):
    for row in rows:
        cluster_id = int(row["cluster"])
        color = PAIR_COLORS.get(cluster_id, GRAY)
        singleton = int(row["cluster_size"]) == 1
        if singleton:
            marker, facecolor, size, zorder = "o", color, singleton_size, 3
        elif row["lowest_energy_member"] == "True":
            marker, facecolor, size, zorder = "D", color, 33, 5
        else:
            marker, facecolor, size, zorder = "o", "white", 26, 5
        ax.scatter(int(row["rank_A"]), float(row["relative_A_meV_repeat"]), marker=marker,
                   s=size, facecolors=facecolor, edgecolors=color, linewidths=0 if singleton else 0.9, zorder=zorder)
    ax.grid(axis="y", color="#DFE6E7", lw=0.55)
    ax.set_axisbelow(True)
    ax.set_xlabel("A-grade energy rank")
    ax.set_ylabel(r"Relative energy (meV per C$_6$H$_{11}$NO)")


def draw():
    rows = read_csv(SOURCE)
    if [int(row["rank_A"]) for row in rows] != list(range(1, 109)):
        raise ValueError("Expected 108 source rows in A-grade energy order.")
    if {int(row["cluster"]) for row in rows if int(row["cluster_size"]) > 1} != PAIR_COLORS.keys():
        raise ValueError("Update the cluster color key for the current assignments.")

    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
        "mathtext.fontset": "dejavusans", "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none",
        "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#72848A", "axes.linewidth": 0.7,
        "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK, "ytick.color": INK,
        "xtick.major.size": 3, "ytick.major.size": 3, "legend.frameon": False, "savefig.facecolor": "white",
    })
    fig, ((all_ranks, forces), (low_ranks, precision)) = plt.subplots(
        2, 2, figsize=(183 / 25.4, 112 / 25.4), gridspec_kw={"width_ratios": [1.08, 1.0]}
    )
    fig.subplots_adjust(left=0.10, right=0.973, top=0.91, bottom=0.13, hspace=0.64, wspace=0.37)

    panel_label(all_ranks, "a", "Relative energy of 108 endpoints")
    plot_energy(all_ranks, rows, singleton_size=2.6)
    all_ranks.set(xlim=(-2, 111), ylim=(-14, 258), xticks=[1, 25, 50, 75, 108], yticks=[0, 60, 120, 180, 240])
    symbols = [
        Line2D([], [], ls="", marker="o", color=GRAY, ms=4, label="Singleton"),
        Line2D([], [], ls="", marker="o", color=TEAL, markerfacecolor="white", ms=4, label="Cluster 43"),
        Line2D([], [], ls="", marker="o", color=BLUE, markerfacecolor="white", ms=4, label="Cluster 16"),
        Line2D([], [], ls="", marker="D", color=SLATE, ms=4, label="Pair representative"),
    ]
    all_ranks.legend(handles=symbols, loc="upper left", bbox_to_anchor=(0.02, 0.97), ncol=2,
                     handletextpad=0.4, columnspacing=1.1, fontsize=6.5)
    for row in (row for row in rows if int(row["cluster"]) == 16):
        dx = -12 if row["lowest_energy_member"] == "True" else 14
        all_ranks.annotate(row["candidate_id"], (int(row["rank_A"]), float(row["relative_A_meV_repeat"])),
                           xytext=(dx, 18), textcoords="offset points", size=6.4, ha="center",
                           arrowprops={"arrowstyle": "-", "linewidth": 0.5, "color": SLATE})

    panel_label(low_ranks, "c", "Lowest 30 endpoints")
    plot_energy(low_ranks, rows[:30], singleton_size=11)
    low_ranks.set(xlim=(-1, 31), ylim=(-0.45, 7.6), xticks=[1, 5, 10, 15, 20, 25, 30])
    for idx, dx, dy in [(0, 15, 2), (1, 16, 3), (2, 17, 4), (14, -9, 14), (28, -23, 10)]:
        row = rows[idx]
        low_ranks.annotate(row["candidate_id"], (int(row["rank_A"]), float(row["relative_A_meV_repeat"])),
                           xytext=(dx, dy), textcoords="offset points", size=6.4, va="center",
                           arrowprops={"arrowstyle": "-", "linewidth": 0.5, "color": SLATE})

    panel_label(forces, "b", "Maximum projected endpoint force")
    force_limit = float(rows[0]["projected_force_limit_eV_A"])
    forces.scatter([int(row["rank_A"]) for row in rows], [float(row["max_projected_force_eV_A"]) for row in rows],
                   s=8, color=SLATE, edgecolors="none", alpha=0.86, zorder=3)
    forces.axhline(force_limit, color=INK, ls=(0, (3, 2)), lw=0.8, zorder=2)
    forces.text(108, force_limit + 0.0009, "Acceptance limit", ha="right", size=6.5)
    forces.set(xlabel="A-grade energy rank", ylabel=r"Max. of A and D (eV Å$^{-1}$)", xlim=(-2, 111),
               ylim=(0.032, 0.0528), xticks=[1, 25, 50, 75, 108], yticks=[0.035, 0.04, 0.045, 0.05])
    forces.set_axisbelow(True)
    forces.grid(axis="y", color="#DFE6E7", lw=0.55)

    panel_label(precision, "d", "A–D agreement on identical coordinates")
    rng = np.random.default_rng(2)
    for level, field, color in ((1, "energy_delta_over_limit", TEAL), (0, "raw_force_delta_over_limit", SLATE)):
        ratios = [float(row[field]) for row in rows]
        jitter = rng.uniform(-0.16, 0.16, size=len(ratios))
        precision.scatter(ratios, level + jitter, color=color, s=9, alpha=0.54, edgecolors="none", zorder=3)
        mantissa, exponent = f"{max(ratios):.1e}".split("e")
        precision.text(max(ratios) * 1.9, level, rf"Max. ${mantissa} \times 10^{{{int(exponent)}}}$", va="center", size=6.5)
    precision.axvline(1, color=INK, ls=(0, (3, 2)), lw=0.8, zorder=2)
    precision.set(xscale="log", xlim=(1.5e-5, 2.8), ylim=(-0.50, 1.50),
                  xlabel="Observed difference / acceptance limit", yticks=[0, 1],
                  yticklabels=[r"Max. $|\Delta\mathbf{F}|$", r"$|\Delta E|$ per atom"],
                  xticks=[1e-4, 1e-3, 1e-2, 1e-1, 1])
    precision.text(1, 1.25, "Limit", ha="center", size=6.5, bbox={"fc": "white", "ec": "none", "pad": 0.8})
    precision.tick_params(axis="y", length=0, pad=3)
    precision.tick_params(axis="x", which="minor", length=0)
    precision.set_axisbelow(True)
    precision.grid(axis="x", which="major", color="#DFE6E7", lw=0.55)
    fig.align_ylabels([all_ranks, low_ranks])

    FIGURES.mkdir(exist_ok=True)
    for extension in ("png", "pdf", "svg"):
        fig.savefig(FIGURES / f"PA6_energy.{extension}", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh", type=Path, metavar="PA6_CALCULATIONS", help="Rebuild the source CSV from the calculation archive.")
    args = parser.parse_args()
    if args.refresh is not None:
        refresh(args.refresh)
    draw()
