"""Combine all-atom periodic matching, powder-pattern similarity and GFN2 energies.

Run with --help for input column names; identifiers retain their leading zeros.
"""
import argparse
import csv
import itertools
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform


HERE = Path(__file__).resolve().parent
ENERGIES = HERE.parent / "nylon6_first16_delivery/report/tables/endpoint_summary.csv"


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def pair_table(spec):
    path, left, right, column = spec
    values = {}
    for row in read_table(HERE / path):
        pair = tuple(sorted(row[k].removeprefix("nylon6_").zfill(4) for k in (left, right)))
        if pair in values:
            raise ValueError(f"Duplicate pair in {path}: {pair}")
        values[pair] = float(row[column])
    return values


def write_table(filename, rows):
    with (HERE / filename).open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def groups(ids, distance, valid):
    """Complete linkage uses the largest pair distance when two groups merge."""
    labels = fcluster(linkage(squareform(distance), method="complete"),
                      np.nextafter(1., 0.), criterion="distance")
    clusters = sorted([sorted(i for i, label in zip(ids, labels) if label == c)
                       for c in set(labels)])
    for members in clusters:
        assert all(valid[ids.index(i), ids.index(j)] for i,j in itertools.combinations(members, 2))
    return clusters


def plot(ids, energy, g, x):
    plt.rcParams.update({"font.sans-serif": ["Microsoft YaHei", "DejaVu Sans"],
                         "font.size": 9, "axes.unicode_minus": False})
    order = np.argsort([energy[i] for i in ids])
    names = [ids[i] for i in order]
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 5.1),
                             gridspec_kw={"width_ratios": [1, 1.35, 1.35]}, layout="constrained")
    ax = axes[0]
    ax.barh(range(len(ids)), [energy[i] for i in names], color="#317e83", height=.65)
    ax.set(yticks=range(len(ids)), yticklabels=names, ylim=(15.7, -.7),
           xlabel="meV / 重复单元", title="相对能量（以 0211 为零点）")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", alpha=.18)
    for ax, matrix, threshold, title, unit in [
        (axes[1], g, .05, "全原子几何差异", "配准后最大原子偏差 / Å"),
        (axes[2], 1-x, .0001, "模拟粉末衍射差异", "1 − 余弦相似度")
    ]:
        matrix = matrix[np.ix_(order, order)]
        display = matrix.copy()
        np.fill_diagonal(display, np.nan)
        im = ax.imshow(display, cmap="magma_r", interpolation="nearest", vmin=0)
        for row, col in zip(*np.where(display < threshold)):
            ax.add_patch(Rectangle((col-.46,row-.46),.92,.92,fill=False,
                                   edgecolor="#23a58c",linewidth=.85))
        ax.set(xticks=range(len(ids)), yticks=range(len(ids)), xticklabels=names,
               yticklabels=names, title=title)
        ax.tick_params(axis="x", rotation=90, labelsize=7, length=2)
        ax.tick_params(axis="y", labelsize=7, length=2)
        fig.colorbar(im, ax=ax, orientation="horizontal", shrink=.82, pad=.04, label=unit)
    fig.savefig(HERE / "energy_and_structure.png", dpi=190, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("geom", "xrd"):
        parser.add_argument("--"+key, nargs=4, metavar=("CSV", "ID1", "ID2", "VALUE"), required=True)
    parser.add_argument("--rmsd-column", default="rmsd_A")
    args = parser.parse_args()
    energies = {r["id"]: float(r["relative_meV_repeat"]) for r in read_table(ENERGIES)}
    ids = sorted(energies)
    geom, xrd = pair_table(args.geom), pair_table(args.xrd)
    rmsd = pair_table([*args.geom[:3], args.rmsd_column])
    pairs = list(itertools.combinations(ids, 2))
    assert len(ids) == 16 and set(geom) == set(xrd) == set(pairs)
    assert all(np.isfinite(list(geom.values()))) and min(geom.values()) >= 0
    assert all(np.isfinite(list(xrd.values()))) and all(-1<=v<=1+1e-10 for v in xrd.values())
    gs = np.zeros((len(ids), len(ids)))
    xs = np.ones_like(gs)
    rows = []
    for i,j in pairs:
        g, x = geom[i,j], xrd[i,j]
        a,b = ids.index(i), ids.index(j)
        gs[a,b] = gs[b,a] = g
        xs[a,b] = xs[b,a] = min(x,1.)
        rows.append(dict(id1=i, id2=j, max_displacement_A=g, rmsd_A=rmsd[i,j], xrd_cosine=x,
                         energy_gap_meV_per_repeat=abs(energies[i]-energies[j]),
                         geometry_pass=g<.05, xrd_pass=x>.9999, both_pass=g<.05 and x>.9999))
    write_table("pair_comparison.csv", rows)
    sensitivity = []
    for tol, score in [(.05,.9999),(.10,.9999),(.15,.9999),(.05,.999),(.10,.999),(.15,.999)]:
        valid = (gs < tol) & (xs > score)
        dist = np.maximum(gs/tol, (1-xs)/(1-score))
        dist[~valid] = np.maximum(1.,dist[~valid])
        dist[valid] = np.minimum(np.nextafter(1.,0.),dist[valid])
        clusters = groups(ids,dist,valid)
        sensitivity.append(dict(max_displacement_below_A=tol, cosine_above=score,
                                geometry_pairs=int(np.triu(gs<tol,1).sum()),
                                xrd_pairs=int(np.triu(xs>score,1).sum()),
                                joint_pairs=int(np.triu(valid,1).sum()), cluster_count=len(clusters),
                                groups=" | ".join(" ".join(c) for c in clusters)))
    write_table("threshold_sensitivity.csv", sensitivity)
    plot(ids,energies,gs,xs)
    for row in sensitivity:
        print(row)


if __name__ == "__main__":
    main()
