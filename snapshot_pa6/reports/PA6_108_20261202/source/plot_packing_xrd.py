"""Rebuild the packing and simulated diffraction figure from the four adjacent CSVs."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
REGISTER = HERE / "PA6_packing_registers.csv"
PROJECTIONS = HERE / "PA6_packing_ac_projections.csv"
PROFILES = HERE / "PA6_packing_xrd_profiles.csv"
PAIRS = HERE / "PA6_packing_example_pairs.csv"
WITHIN = "antiparallel_chains_same_sheet_axial_register_A"
BETWEEN = "parallel_chains_different_sheets_axial_register_A"
SHEET_IDS = ("0211", "0217")
XRD_IDS = ("3745", "3756")

INK = "#263432"
GREY = "#78908D"
TEAL = "#18776F"
ORANGE = "#B66137"
LIGHT = "#E1E8E6"
ELEMENT_COLORS = {"C": "#A1ADAB", "N": TEAL, "O": ORANGE, "Carbonyl C": INK}


def extract_projections(endpoints, registers, input_root, legacy_packing):
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location("pa6_packing", legacy_packing)
    packing = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(packing)
    records = []
    for identifier in SHEET_IDS:
        endpoint = endpoints.loc[identifier]
        cif = input_root / endpoint.final_cif
        if hashlib.sha256(cif.read_bytes()).hexdigest() != endpoint.final_sha256:
            raise ValueError(f"Endpoint checksum mismatch for {identifier}")
        cell, elements, labels, fractional = packing.read_cif(cif)
        _, graph, errors, _ = packing.geom.infer_graph(elements, fractional, cell)
        topology, membership = packing.geom.periodic_components(graph)
        if errors or not topology["passed"]:
            raise ValueError(f"Invalid covalent topology for {identifier}")
        anchor = np.flatnonzero(labels[:38] == "UC2").item()
        partner = np.flatnonzero(labels[:38] == "DC2").item()
        if membership[anchor] == membership[partner] or abs(fractional[anchor, 1] - fractional[partner, 1]) >= 0.12:
            raise ValueError(f"Cannot locate an antiparallel pair in one sheet for {identifier}")
        carbonyl_offset = packing.separation(fractional[anchor, 2], fractional[partner, 2], 0.5) * cell[2, 2]
        if not np.isclose(carbonyl_offset, registers.loc[identifier, WITHIN]):
            raise ValueError(f"Projection and folded register disagree for {identifier}")
        origin = fractional[anchor] @ cell
        for component in topology["components"]:
            if anchor not in component["indices"] and partner not in component["indices"]:
                continue
            for index in component["indices"]:
                if elements[index] == "H":
                    continue
                element = "Carbonyl C" if labels[index][1:] == "C2" else elements[index]
                for copy in (-1, 0, 1):
                    periodic_shift = np.array([0, 0, copy])
                    x, _, z = (fractional[index] + periodic_shift) @ cell - origin
                    if not -7 < z < 8:
                        continue
                    point = dict(id=identifier, source_index=index, atom_label=labels[index],
                                 c_image=copy, x_A=x, z_A=z, element=element)
                    records.append(dict(**point, kind="atom"))
                    for neighbor, cell_shift in graph[index]:
                        if neighbor <= index or elements[neighbor] == "H":
                            continue
                        to_x, _, to_z = (fractional[neighbor] + cell_shift + periodic_shift) @ cell - origin
                        records.append(dict(**point, kind="bond", to_index=neighbor, to_x_A=to_x, to_z_A=to_z))
    return pd.DataFrame(records)


def refresh(replay, input_root, legacy_packing):
    summary = json.loads((replay / "summary.json").read_bytes())
    registers = pd.read_csv(replay / "packing/packing_summary.csv", dtype={"id": str}).set_index("id")
    endpoints = pd.read_csv(replay / "endpoints.csv", dtype={"id": str}).set_index("id")
    if len(registers) != summary["candidate_count"] or set(registers.index) != set(endpoints.index):
        raise ValueError("Register data must cover all verified endpoints")
    if not registers["two_periodic_ac_hbond_sheets"].all():
        raise ValueError("Register figure expects two periodic sheets for each endpoint")
    all_pairs = pd.read_csv(replay / "pair_comparison.csv", dtype={"id1": str, "id2": str})
    diffraction_only = all_pairs[all_pairs.xrd_pass & ~all_pairs.geometry_pass]
    excluded_example = diffraction_only.loc[diffraction_only.max_displacement_A.idxmax()]
    if (excluded_example.id1, excluded_example.id2) != XRD_IDS:
        raise ValueError("Example is no longer the largest geometry displacement among diffraction-only pairs")
    example_pairs = all_pairs.set_index(["id1", "id2"]).loc[[SHEET_IDS, XRD_IDS]].reset_index()
    profiles = pd.read_csv(replay / "xrd/profiles.csv", usecols=["two_theta_deg", *XRD_IDS])
    intensity = profiles[list(XRD_IDS)].to_numpy().T
    cosine = np.dot(*intensity) / np.prod(np.linalg.norm(intensity, axis=1))
    if not np.isclose(cosine, excluded_example.xrd_cosine, rtol=0, atol=1e-10):
        raise ValueError("Profiles do not reproduce the saved cosine")
    projections = extract_projections(endpoints, registers, input_root, legacy_packing)
    registers.to_csv(REGISTER)
    projections.to_csv(PROJECTIONS, index=False)
    profiles.to_csv(PROFILES, index=False)
    example_pairs.to_csv(PAIRS, index=False)


def panel_title(fig, x, y, letter, text):
    fig.text(x, y, letter, weight="bold", fontsize=10.5, va="baseline")
    fig.text(x + 0.033, y, text, weight="bold", fontsize=8.8, va="baseline")


def plot_registers(fig, registers):
    ax = fig.add_axes([0.106, 0.557, 0.385, 0.328])
    ax.set(xlabel="Within-sheet carbonyl offset (Å)",
           ylabel="Between-sheet carbonyl offset (Å)",
           xlim=(0.2, 2.04), ylim=(3.57, 4.03),
           xticks=[0.4, 0.8, 1.2, 1.6, 2.0], yticks=[3.6, 3.7, 3.8, 3.9, 4.0])
    ax.grid(axis="y", color=LIGHT, lw=0.5)
    ax.set_axisbelow(True)
    ax.scatter(registers[WITHIN], registers[BETWEEN], color=GREY, s=14, alpha=0.70,
               linewidths=0.30, edgecolors="white", zorder=2)
    for identifier, position in zip(SHEET_IDS, ((1.49, 3.87), (0.38, 3.91)), strict=True):
        point = registers.loc[identifier]
        ax.scatter(point[WITHIN], point[BETWEEN], color=ORANGE, marker="D", s=29,
                   linewidths=0.65, edgecolors="white", zorder=3)
        ax.annotate(identifier, (point[WITHIN], point[BETWEEN]), xytext=position,
                    ha="center", va="bottom", color=ORANGE, fontsize=6.8,
                    arrowprops={"arrowstyle": "-", "lw": 0.6, "color": ORANGE,
                                "shrinkA": 2, "shrinkB": 3})
    fig.text(0.106, 0.899, f"{len(registers)} endpoints · two hydrogen-bonded sheets per endpoint",
             fontsize=6.8)


def plot_projection(fig, registers, projections):
    for identifier, left in zip(SHEET_IDS, (0.551, 0.763), strict=True):
        ax = fig.add_axes([left, 0.576, 0.209, 0.305])
        ax.set_aspect("equal", adjustable="box")
        view = projections[projections.id == identifier]
        for row in view[view.kind == "bond"].itertuples():
            ax.plot([row.x_A, row.to_x_A], [row.z_A, row.to_z_A], color="#9EA9A7",
                    lw=1.3, solid_capstyle="round", zorder=1)
        atoms = view[view.kind == "atom"]
        for element, color in ELEMENT_COLORS.items():
            subset = atoms[atoms.element == element]
            ax.scatter(subset.x_A, subset.z_A, s=23 if element != "C" else 12,
                       c=color, edgecolors="white", linewidths=0.45, zorder=3)
        carbonyls = atoms[(atoms.element == "Carbonyl C") & (atoms.z_A.abs() < 2)].sort_values("x_A")
        offset = registers.loc[identifier, WITHIN]
        if len(carbonyls) != 2 or not np.isclose(abs(np.diff(carbonyls.z_A)).item(), offset):
            raise ValueError(f"Carbonyl dimension does not reproduce the folded register for {identifier}")
        dimension = 7.15
        for row in carbonyls.itertuples():
            ax.plot([row.x_A, dimension], [row.z_A, row.z_A], color=INK, lw=0.62,
                    ls=(0, (2, 2)), zorder=0)
            ax.plot([dimension - 0.19, dimension + 0.19], [row.z_A, row.z_A], color=INK, lw=0.9)
        ax.plot([dimension, dimension], carbonyls.z_A, color=INK, lw=0.95, zorder=4)
        ax.set(xlim=(-1.8, 7.7), ylim=(-4.5, 5.3))
        ax.set_axis_off()
        center = left + 0.1045
        fig.text(center, 0.882, identifier, ha="center", color=ORANGE, fontsize=8.0, weight="bold")
        fig.text(center, 0.565, f"{offset:.3f} Å", ha="center", fontsize=7.8, weight="bold")
    fig.text(0.561, 0.533, "Projection on ac with c vertical · offsets folded modulo c/2", fontsize=6.6)
    handles = [Line2D([], [], marker="o", ms=4.3, color=color, lw=0, label=element)
               for element, color in ELEMENT_COLORS.items()]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.544, 0.489), ncol=4,
               fontsize=6.8, handletextpad=0.25, columnspacing=0.95)


def plot_diffraction(fig, profiles, pairs):
    left, width, lower = 0.106, 0.847, 0.105
    ax = fig.add_axes([left, 0.226, width, 0.169])
    residual = fig.add_axes([left, lower, width, 0.105], sharex=ax)
    degrees = profiles["two_theta_deg"]
    curves = profiles[list(XRD_IDS)].divide(profiles[list(XRD_IDS)].max()) * 100
    for identifier, color, style in zip(XRD_IDS, (TEAL, ORANGE), ("solid", (0, (3, 2))), strict=True):
        ax.plot(degrees, curves[identifier], lw=1, color=color, ls=style, label=identifier)
    ax.set(ylabel="Intensity (% of peak)", ylim=(-2, 107), yticks=[0, 50, 100])
    ax.tick_params(axis="x", labelbottom=False, bottom=False)
    ax.spines["bottom"].set_visible(False)
    ax.legend(loc="upper right", ncol=2, handlelength=1.7, columnspacing=1.0)
    delta = curves[XRD_IDS[1]] - curves[XRD_IDS[0]]
    peak_delta = delta.abs().max()
    residual.axhline(0, color=GREY, alpha=0.55, lw=0.6)
    residual.plot(degrees, delta, lw=0.75, color=INK)
    residual.set(xlim=(5, 90), ylim=(-peak_delta * 1.17, peak_delta * 1.17),
                 yticks=[-0.5, 0, 0.5], xticks=[5, 15, 30, 45, 60, 75, 90],
                 xlabel="2θ (°)", ylabel="Δ (pp)")
    example = pairs.loc[XRD_IDS]
    fig.text(left, 0.407,
             f"Cosine similarity {example.xrd_cosine:.6f} · maximum mapped displacement "
             f"{example.max_displacement_A:.3f} Å",
             fontsize=7.1)
    fig.text(left, 0.019, f"λ = 1.5406 Å · FWHM = 0.20° · Δ = {XRD_IDS[1]} − {XRD_IDS[0]} after peak normalization",
             fontsize=6.8)


def draw():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 7.2,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "axes.linewidth": 0.65,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "legend.frameon": False,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
    })
    registers = pd.read_csv(REGISTER, dtype={"id": str}).set_index("id")
    projections = pd.read_csv(PROJECTIONS, dtype={"id": str})
    profiles = pd.read_csv(PROFILES)
    pairs = pd.read_csv(PAIRS, dtype={"id1": str, "id2": str}).set_index(["id1", "id2"])
    fig = plt.figure(figsize=(183 / 25.4, 140 / 25.4))
    panel_title(fig, 0.027, 0.951, "a", "Carbonyl offsets in the relaxed structures")
    panel_title(fig, 0.526, 0.951, "b", "Antiparallel chains in one sheet")
    panel_title(fig, 0.027, 0.457, "c", "Simulated powder XRD for a pair retained as separate structures")
    plot_registers(fig, registers)
    plot_projection(fig, registers, projections)
    plot_diffraction(fig, profiles, pairs)
    target = HERE.parent / "figures" / "PA6_packing_xrd"
    for extension in (".svg", ".pdf", ".png"):
        fig.savefig(target.with_suffix(extension), dpi=600, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh", nargs=3, type=Path, metavar=("CLUSTER_RESULTS", "RUN_RESULTS", "PACKING_SCRIPT"),
                        help="Re-extract source data from the checked clustering, endpoint CIFs and packing reader")
    args = parser.parse_args()
    if args.refresh:
        refresh(*args.refresh)
    draw()
