"""Group 108 PA6 endpoints by periodic connectivity and small geometry changes.

Round 1 uses complete linkage, RMSD <= 0.10 A and maximum displacement <=
0.20 A under one whole-crystal mapping. Covalent and directed hydrogen-bond
edges, including periodic images, must survive that same mapping. Energy is
only used to select and order representatives. No quantum calculation runs.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import hashlib
from importlib.metadata import version
from itertools import combinations
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from pymatgen.io.cif import CifParser
from scipy.cluster.hierarchy import fcluster, linkage

from periodic_pe_match import compare

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "snapshot_pa6/scripts"))
import validate_ordered as geom

STRICT = ROOT / "analyses/pa6_pe_clustering_20261202"
RMS_LIMIT = .10
MAX_LIMIT = .20
PAIR_BOUND = 2 * MAX_LIMIT + 1e-8


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def dump(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def key(a, b):
    return tuple(sorted((a, b)))


def topology(structure):
    symbols = np.asarray([str(s) for s in structure.species])
    edges, adjacency, errors, _ = geom.infer_graph(symbols, structure.frac_coords, structure.lattice.matrix)
    chemistry = geom.check_chemistry(symbols, adjacency)
    chains, membership = geom.periodic_components(adjacency)
    hbonds = geom.hydrogen_bonds(symbols, structure.frac_coords, structure.lattice.matrix, adjacency, membership)
    sheets = geom.hydrogen_bond_sheet_topology(adjacency, hbonds)
    require(not errors and chemistry["passed"] and chains["passed"], "Invalid PA6 covalent topology")
    require(hbonds["complete_donor_acceptor_coverage"] and len(hbonds["bonds"]) == 8 and sheets["passed"],
            "Expected eight hydrogen bonds and two periodic ac sheets")
    require(len(edges) == 152, "Expected 152 periodic covalent edges")
    return dict(edges=edges, hbonds=hbonds["bonds"], chains=chains, sheets=sheets,
                chemistry=chemistry, species=symbols.tolist())


def mapped_graph_keys(first, second, witness):
    """Transform both periodic graphs into the first structure's atom frame.

    First coordinates are f1 @ M + t. Mapped second coordinates are
    f2[mapping] + images. Thus a second edge i->j gains images[i]-images[j];
    origin shifts cancel. Counts alone are deliberately insufficient.
    """
    operation = np.asarray(witness["fractional_isometry_matrix"], dtype=int)
    mapping = np.asarray(witness["atom_mapping"], dtype=int)
    images = np.asarray(witness["periodic_image_shifts"], dtype=int)
    require(sorted(mapping.tolist()) == list(range(len(mapping))), "Mapping is not a permutation")
    inverse = np.argsort(mapping)
    first_edges = {geom.canonical_edge(e["i"], e["j"], np.asarray(e["shift"]) @ operation) for e in first["edges"]}
    second_edges = set()
    for edge in second["edges"]:
        i, j = int(inverse[edge["i"]]), int(inverse[edge["j"]])
        shift = np.asarray(edge["shift"]) + images[i] - images[j]
        second_edges.add(geom.canonical_edge(i, j, shift))
    first_hbonds = {(h["N"], h["H"], h["O"], *(np.asarray(h["oxygen_image_from_H"]) @ operation).tolist())
                    for h in first["hbonds"]}
    second_hbonds = set()
    for bond in second["hbonds"]:
        n, h, o = (int(inverse[bond[k]]) for k in ("N", "H", "O"))
        shift = np.asarray(bond["oxygen_image_from_H"]) + images[h] - images[o]
        second_hbonds.add((n, h, o, *shift.tolist()))
    return first_edges, second_edges, first_hbonds, second_hbonds


def fresh_pair(job):
    first_id, second_id, first, second, topo1, topo2 = job
    comparison = compare(first, second, rms_tol=RMS_LIMIT, max_tol=MAX_LIMIT)
    best = comparison["origin_optimized_best"]
    feasible = comparison["origin_optimized_match"]
    row = dict(id1=min(first_id, second_id), id2=max(first_id, second_id),
               moving_id=first_id, reference_id=second_id,
               best_rms_A=best["rms_A"], max_at_best_rms_A=best["max_A"],
               geometry_pass=feasible is not None, covalent_graph_same="", hbond_graph_same="",
               pair_pass=False, rms_A="", max_A="", heavy_rms_A="", heavy_max_A="",
               normalized_distance=2., anchor_isometry_starts=comparison["number_of_anchor_isometry_starts"])
    witness = None
    if feasible:
        c1, c2, h1, h2 = mapped_graph_keys(topo1, topo2, feasible)
        row.update(covalent_graph_same=c1 == c2, hbond_graph_same=h1 == h2)
        if c1 == c2 and h1 == h2:
            operation = np.asarray(feasible["fractional_isometry_matrix"])
            mapping = np.asarray(feasible["atom_mapping"])
            residual = (first.frac_coords @ operation + feasible["origin_shift_fractional"]
                        - second.frac_coords[mapping] - feasible["periodic_image_shifts"]) @ first.lattice.matrix
            heavy = np.asarray(topo1["species"]) != "H"
            distances = np.linalg.norm(residual[heavy], axis=1)
            row.update(pair_pass=True, rms_A=feasible["rms_A"], max_A=feasible["max_A"],
                       heavy_rms_A=float(np.sqrt(np.mean(distances ** 2))), heavy_max_A=float(distances.max()),
                       normalized_distance=max(feasible["rms_A"] / RMS_LIMIT, feasible["max_A"] / MAX_LIMIT))
            witness = dict(moving_id=first_id, reference_id=second_id, mapping=feasible,
                           covalent_graph_same=True, hbond_graph_same=True)
    return row, witness


def complete_groups(ids, pair_rows, endpoints):
    distances = [pair_rows[a, b]["normalized_distance"] for a, b in combinations(ids, 2)]
    labels = fcluster(linkage(np.asarray(distances), method="complete"), 1., criterion="distance")
    groups = {}
    for identifier, label in zip(ids, labels, strict=True):
        groups.setdefault(int(label), []).append(identifier)
    order = lambda identifier: (endpoints[identifier]["energy_eV_cell"], identifier)
    result = sorted((sorted(group, key=order) for group in groups.values()), key=lambda group: order(group[0]))
    require(all(pair_rows[key(a, b)]["pair_pass"] for group in result for a, b in combinations(group, 2)),
            "A complete-link group contains a nonpassing pair")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "work/pa6-structural-round1")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    output = args.output.resolve()
    require(args.workers >= 1, "Workers must be positive")
    require(not any(output.is_relative_to(ROOT / p) for p in
                    ("snapshot", "snapshot_pa6", "analyses/pa6_pe_clustering_20261202", "analyses/pa6_relaxed_clustering_20261202")),
            "Do not overwrite frozen or historical analyses")
    owned = ["summary.json", "protocol.json", "provenance.json", "endpoint_topologies.json.gz", "endpoints.csv",
             "pair_comparison.csv", "matching_witnesses.json.gz", "groups.json", "clusters.csv", "members.csv",
             "representatives.csv", "representatives", "pair_checkpoint.jsonl"]
    require(not any((output / name).exists() for name in owned), "Analysis output already exists; choose a new directory")
    output.mkdir(parents=True, exist_ok=True)
    cached_path = ROOT / "analyses/pa6_relaxed_clustering_20261202/cached_groupings.json"
    cached = next(row for row in json.loads(cached_path.read_text())["configurations"]
                  if row["rms_limit_A"] == RMS_LIMIT and row["max_limit_A"] == MAX_LIMIT
                  and row["energy_limit_meV_per_repeat"] == "disabled")
    endpoints = {row["id"]: row for row in read_csv(STRICT / "endpoints.csv")}
    require(len(endpoints) == 108, "Expected 108 endpoints")
    ids = sorted(endpoints)
    structures, topologies, manifest = {}, {}, []
    for identifier in ids:
        row = endpoints[identifier]
        row["energy_eV_cell"] = float(row["energy_eV_cell"])
        row["relative_energy_meV_per_repeat"] = float(row["relative_energy_meV_per_repeat"])
        path = ROOT / row["final_cif"]
        require(sha(path) == row["final_sha256"], f"Endpoint checksum failed: {identifier}")
        structure, = CifParser(path, frac_tolerance=0).parse_structures(primitive=False, on_error="raise")
        require(structure.composition.get_el_amt_dict() == {"C": 48, "H": 88, "N": 8, "O": 8}, "Composition changed")
        require(np.allclose(structure.lattice.parameters, (9.43, 7.62, 17.46, 90, 90, 67), rtol=0, atol=1e-8), "Cell changed")
        structures[identifier] = structure
        topologies[identifier] = topology(structure)
        manifest.append(dict(path=row["final_cif"], size_bytes=path.stat().st_size, sha256=row["final_sha256"]))
    print("Reconstructed 108 PA6 covalent graphs, periodic H-bond networks and sheets", flush=True)
    descriptor_rows = read_csv(STRICT / "pair_comparison.csv")
    require({(r["id1"], r["id2"]) for r in descriptor_rows} == set(combinations(ids, 2)), "Descriptor coverage differs")
    pair_rows, jobs = {}, []
    for source in descriptor_rows:
        a, b = source["id1"], source["id2"]
        bound = float(source["pair_distance_difference_max_A"])
        row = dict(id1=a, id2=b, pair_distance_difference_max_A=bound, fresh_matching=bound <= PAIR_BOUND,
                   moving_id="", reference_id="", best_rms_A="", max_at_best_rms_A="", geometry_pass=False,
                   covalent_graph_same="", hbond_graph_same="", pair_pass=False, rms_A="", max_A="",
                   heavy_rms_A="", heavy_max_A="", normalized_distance=2., anchor_isometry_starts=0,
                   energy_gap_meV_per_repeat=abs(endpoints[a]["energy_eV_cell"] - endpoints[b]["energy_eV_cell"]) * 1000 / 8)
        pair_rows[a, b] = row
        if bound <= PAIR_BOUND:
            low, high = sorted((a, b), key=lambda i: (endpoints[i]["energy_eV_cell"], i))
            jobs.append((high, low, structures[high], structures[low], topologies[high], topologies[low]))
    print(f"Fresh matching of {len(jobs)} necessary-condition eligible pairs; no energy filter", flush=True)
    witnesses = []
    checkpoint = output / "pair_checkpoint.jsonl"
    with checkpoint.open("w", encoding="utf-8") as stream, ProcessPoolExecutor(max_workers=args.workers) as pool:
        for number, (row, witness) in enumerate(pool.map(fresh_pair, jobs, chunksize=1), start=1):
            pair_rows[row["id1"], row["id2"]].update(row)
            if witness:
                witnesses.append(witness)
            stream.write(json.dumps(dict(row=row, witness=witness), separators=(",", ":"), allow_nan=False) + "\n")
            stream.flush()
            if number % 50 == 0 or number == len(jobs):
                print(f"Fresh matched {number}/{len(jobs)}; {len(witnesses)} same-topology passing pairs", flush=True)
    groups = complete_groups(ids, pair_rows, endpoints)
    clusters, members, representatives = [], [], []
    (output / "representatives").mkdir()
    for index, group in enumerate(groups, start=1):
        cluster = f"G{index:02d}"
        representative = group[0]
        data = endpoints[representative]
        internal = [pair_rows[key(a, b)] for a, b in combinations(group, 2)]
        destination = output / "representatives" / f"{cluster}_nylon6_{representative}.cif"
        shutil.copyfile(ROOT / data["final_cif"], destination)
        require(sha(destination) == data["final_sha256"], "Representative bytes changed")
        max_metric = lambda name: max((r[name] for r in internal), default=0.)
        cluster_row = dict(group_id=cluster, representative_id=representative, member_count=len(group),
                           members=";".join(group), relative_energy_meV_per_repeat=data["relative_energy_meV_per_repeat"],
                           energy_span_meV_per_repeat=(max(endpoints[i]["energy_eV_cell"] for i in group)
                                                      - data["energy_eV_cell"]) * 1000 / 8,
                           intragroup_pair_count=len(internal), max_pair_rms_A=max_metric("rms_A"),
                           max_pair_displacement_A=max_metric("max_A"), max_pair_heavy_rms_A=max_metric("heavy_rms_A"),
                           max_pair_heavy_displacement_A=max_metric("heavy_max_A"),
                           max_pair_normalized_distance=max_metric("normalized_distance"))
        clusters.append(cluster_row)
        representatives.append(dict(group_id=cluster, id=representative, member_count=len(group),
                                     relative_energy_meV_per_repeat=data["relative_energy_meV_per_repeat"],
                                     representative_cif=destination.relative_to(output).as_posix(),
                                     source_cif=data["final_cif"], sha256=data["final_sha256"]))
        for identifier in group:
            source = endpoints[identifier]
            pair = pair_rows[key(identifier, representative)] if identifier != representative else None
            members.append(dict(group_id=cluster, id=identifier, representative_id=representative,
                                is_representative=identifier == representative,
                                relative_energy_meV_per_repeat=source["relative_energy_meV_per_repeat"],
                                energy_gap_to_representative_meV_per_repeat=(source["energy_eV_cell"] - data["energy_eV_cell"]) * 1000 / 8,
                                rms_to_representative_A=pair["rms_A"] if pair else 0.,
                                max_to_representative_A=pair["max_A"] if pair else 0.,
                                final_cif=source["final_cif"], final_sha256=source["final_sha256"]))
    rows = [pair_rows[pair] for pair in combinations(ids, 2)]
    write_csv(output / "endpoints.csv", [endpoints[i] for i in ids])
    write_csv(output / "pair_comparison.csv", rows)
    write_csv(output / "clusters.csv", clusters)
    write_csv(output / "members.csv", members)
    write_csv(output / "representatives.csv", representatives)
    dump(output / "groups.json", {row["group_id"]: group for row, group in zip(clusters, groups, strict=True)})
    for filename, value in (("matching_witnesses.json.gz", witnesses), ("endpoint_topologies.json.gz", topologies)):
        with (output / filename).open("wb") as target, gzip.GzipFile(filename="", mode="wb", fileobj=target, mtime=0) as compressed:
            compressed.write((json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n").encode("utf-8"))
    protocol = dict(name="PA6 structural small-group round 1", version=1,
                    topology_priority="Same PA6 covalent edges and directed N-H...O periodic edges under the same global geometry mapping; two ac sheets",
                    covalent_bond_bounds_A=geom.BOND_LIMITS,
                    hydrogen_bond_criterion=dict(max_N_O_A=3.5, max_H_O_A=2.6, min_N_H_O_deg=120),
                    hydrogen_bond_role="Operational geometric contact definition inherited from the archive; not experimental bond evidence",
                    rms_limit_A=RMS_LIMIT, maximum_displacement_limit_A=MAX_LIMIT,
                    geometry_scope="All 152 atoms; one global origin shift, 4 metric-preserving lattice isometries, element-preserving assignment and periodic images; no independent chain fitting",
                    alignment_selection="Minimum-RMS feasible mapping among 192 local multistart refinements, followed by exact mapped periodic graph comparison",
                    descriptor_necessary_bound_A=PAIR_BOUND,
                    clustering="SciPy complete linkage, inclusive cut at 1, lexicographically sorted four-digit IDs",
                    dissimilarity="For a passing mapping max(RMS/0.10, maximum/0.20); rejected pairs assigned 2, which cannot merge below cut 1",
                    representative="Lowest archived A-grade energy_eV_cell in the group; IDs break exact ties",
                    energy_gate=None, energy_units="meV/C6H11NO = delta energy_eV_cell * 1000 / 8",
                    threshold_status="Declared operational first-round family grouping, not an independently calibrated identity threshold",
                    limitations=["Not a proof of a shared minimum, energy basin, or crystallographic polymorph",
                                 "192-start local matching does not prove a globally optimal atom mapping",
                                 "Complete linkage ensures all within-group pairs pass; some passing pairs can lie in different groups",
                                 "Hydrogen-bond and covalent connectivity are required for grouping but do not replace relative packing geometry"])
    dump(output / "protocol.json", protocol)
    summary = dict(candidate_count=len(ids), total_pair_count=len(rows), freshly_matched_pair_count=len(jobs),
                   descriptor_rejected_pair_count=len(rows) - len(jobs), geometry_passing_pair_count=sum(r["geometry_pass"] for r in rows),
                   topology_rejected_geometry_passing_pairs=sum(r["geometry_pass"] and not r["pair_pass"] for r in rows),
                   passing_pair_count=len(witnesses), group_count=len(groups), group_size_distribution=dict(sorted(Counter(map(len, groups)).items())),
                   multi_member_group_count=sum(len(g) > 1 for g in groups), singleton_count=sum(len(g) == 1 for g in groups),
                   total_intragroup_pairs=sum(r["intragroup_pair_count"] for r in clusters),
                   cached_complete_link_group_count=cached["cached_complete_link_group_count"],
                   same_membership_as_cached_geometry_only=groups == cached["complete_link_groups"],
                   largest_group=max(clusters, key=lambda r: r["member_count"]),
                   maximum_group_energy_span_meV_per_repeat=max(r["energy_span_meV_per_repeat"] for r in clusters),
                   all_within_group_pairs_pass=True, quantum_calculations_rerun=False,
                   source_git_revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip())
    dump(output / "summary.json", summary)
    direct = [Path(__file__), Path(__file__).with_name("periodic_pe_match.py"),
              ROOT / "snapshot_pa6/scripts/validate_ordered.py", STRICT / "endpoints.csv", STRICT / "pair_comparison.csv", cached_path]
    dump(output / "provenance.json", dict(source_git_revision=summary["source_git_revision"],
         direct_inputs=[dict(path=p.relative_to(ROOT).as_posix(), size_bytes=p.stat().st_size, sha256=sha(p)) for p in direct],
         endpoint_inputs=manifest, libraries={name: version(name) for name in ("numpy", "scipy", "pymatgen", "pymatgen-core")},
         checkpoint_role="pair_checkpoint.jsonl is an incremental scratch checkpoint and not part of the published result"))
    checkpoint.unlink()
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
