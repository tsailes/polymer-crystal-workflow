"""Verify the PA6 fixed-cell endpoint and pair evidence, then export cluster tables."""

import argparse
import csv
import hashlib
import json
import math
import re
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from pymatgen.io.cif import CifParser
from scipy.cluster.hierarchy import fcluster, linkage


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_json(path):
    return json.loads(path.read_bytes())


def unique_index(rows, *columns):
    indexed = {tuple(row[column] for column in columns): row for row in rows}
    require(len(indexed) == len(rows), f"Duplicate key for {columns}")
    return indexed


def verify_raw_endpoints(raw_dir, clustering):
    manifest = raw_dir / "candidates.csv"
    records = unique_index(read_csv(manifest), "candidate")
    checks = read_json(raw_dir / "verification_summary.json")
    metadata = read_json(clustering / "summary.json")
    endpoints = {row["id"]: row for row in read_csv(clustering / "endpoints.csv")}
    require(len(records) == metadata["candidate_count"] == len(endpoints) == 108,
            "The 108 expected candidates are not present")
    require({(candidate,) for candidate in checks} == set(records), "A/D record IDs differ from manifest IDs")
    require(hashlib.sha256(manifest.read_bytes()).hexdigest() == metadata["input_manifest_sha256"],
            "Manifest signature differs from the clustering input signature")

    metrics = []
    energies = {}
    for candidate, in sorted(records):
        row = records[candidate,]
        check = checks[candidate]
        require(re.fullmatch(r"nylon6_\d{4}", candidate), f"Invalid candidate ID {candidate}")
        identifier = candidate[-4:]
        endpoint = endpoints[identifier]
        require(row["optimization"] == "converged" and row["verification"] == check["status"] == "accepted"
                and check["within_tolerances"] and check["candidate_id"] == endpoint["candidate"] == candidate,
                f"Candidate state fails acceptance for {candidate}")
        opt_summary = read_json(raw_dir / row["optimization_attempt"] / candidate / "summary.json")
        require(opt_summary["status"] == "converged" and opt_summary["candidate_id"] == candidate
                and opt_summary["ionic_steps"] == int(row["ionic_steps"])
                and 0 <= opt_summary["final_max_force_eV_A"] < 0.05,
                f"Raw optimization summary differs or exceeds the force threshold for {candidate}")

        cif = (raw_dir / row["final_cif"]).resolve()
        require(cif.is_relative_to(raw_dir) and row["final_cif"] == check["final_structure"] == endpoint["final_cif"],
                f"CIF path differs for {candidate}")
        signature = hashlib.sha256(cif.read_bytes()).hexdigest()
        require(signature == check["final_sha256"] == endpoint["final_sha256"], f"CIF hash differs for {candidate}")
        structure, = CifParser(cif, frac_tolerance=0).parse_structures(primitive=False, on_error="raise")
        require(structure.composition.get_el_amt_dict() == {"C": 48, "H": 88, "N": 8, "O": 8}
                and np.allclose(structure.lattice.parameters, (9.43, 7.62, 17.46, 90, 90, 67), rtol=0, atol=1e-8),
                f"Expanded composition or lattice differs for {candidate}")

        points = []
        for status, grade in (("common", "A"), ("reference", "D")):
            pointer = f"{status}_point"
            require(row[pointer] == check[pointer], f"{grade} point differs for {candidate}")
            point = read_json(raw_dir / row[pointer] / "point.json")
            key = point["key"]
            require(key["grade"] == check[f"{status}_grade"] == grade and key["candidate"] == candidate
                    and key["source_sha256"] == signature and point["attempt"] == row[pointer]
                    and point["energy_eV_cell"] == check[f"{status}_energy_eV_cell"]
                    and point["max_projected_force_eV_A"] == check[f"{status}_projected_fmax_eV_A"],
                    f"Raw {grade} point differs for {candidate}")
            points.append(point)
        common, reference = points
        energies[identifier] = common["energy_eV_cell"]
        require(energies[identifier] == float(row["energy_eV_cell"]) == float(endpoint["energy_eV_cell"])
                and row["common_grade"] == "A", f"A-grade energy differs for {candidate}")
        common_forces = np.asarray(common["raw_forces_eV_A"])
        reference_forces = np.asarray(reference["raw_forces_eV_A"])
        require(common_forces.shape == reference_forces.shape == (152, 3), f"Raw force dimensions differ for {candidate}")
        energy_delta = abs(common["energy_eV_cell"] - reference["energy_eV_cell"]) * 1000 / 152
        force_delta = float(np.max(np.linalg.norm(common_forces - reference_forces, axis=1)))
        require(math.isclose(energy_delta, check["delta_energy_meV_atom"], rel_tol=1e-12, abs_tol=1e-12)
                and math.isclose(force_delta, check["max_raw_force_vector_delta_eV_A"], rel_tol=1e-12, abs_tol=1e-12)
                and max(common["max_projected_force_eV_A"], reference["max_projected_force_eV_A"]) < 0.05
                and energy_delta < 0.1 and force_delta < 0.002, f"Raw A/D tolerance audit failed for {candidate}")
        metrics.append((common["max_projected_force_eV_A"], reference["max_projected_force_eV_A"], energy_delta, force_delta))

    minimum = min(energies.values())
    relative = {identifier: (energy - minimum) * 1000 / 8 for identifier, energy in energies.items()}
    for identifier, energy in relative.items():
        row = records[f"nylon6_{identifier}",]
        require(energy == float(endpoints[identifier]["relative_energy_meV_per_repeat"])
                == float(row["relative_meV_C6H11NO_among_accepted"]), f"Relative energy differs for {identifier}")
    return endpoints, relative, np.max(metrics, axis=0).tolist()


def verify_pairs(clustering, relative):
    ids = sorted(relative)
    pairs = list(combinations(ids, 2))
    combined = unique_index(read_csv(clustering / "pair_comparison.csv"), "id1", "id2")
    geometry = unique_index(read_csv(clustering / "structure_pairs.csv"), "id1", "id2")
    xrd = unique_index(read_csv(clustering / "xrd" / "xrd_pairs.csv"), "id1", "id2")
    require(set(combined) == set(geometry) == set(xrd) == set(pairs), "The three pair tables have differing IDs")
    g = np.array([float(geometry[pair]["max_displacement_A"]) for pair in pairs])
    x = np.array([float(xrd[pair]["cosine"]) for pair in pairs])
    require(np.isfinite(g).all() and np.all(g >= 0) and np.all((x >= 0) & (x <= 1)), "Pair metrics are out of bounds")

    profile_path = clustering / "xrd" / "profiles.csv"
    with profile_path.open(encoding="utf-8-sig", newline="") as handle:
        require(next(csv.reader(handle)) == ["two_theta_deg", *ids], "XRD profile IDs differ")
    profiles = np.loadtxt(profile_path, delimiter=",", skiprows=1)
    require(profiles.shape == (8501, 109) and np.allclose(profiles[:, 0], np.linspace(5, 90, 8501), rtol=0, atol=1e-8),
            "The XRD profile angular grid differs")
    normalized = profiles[:, 1:] / np.linalg.norm(profiles[:, 1:], axis=0)
    recomputed_x = (normalized.T @ normalized)[np.triu_indices(len(ids), 1)]
    require(np.allclose(recomputed_x, x, rtol=0, atol=1e-9), "Cosines recomputed from XRD profiles differ")

    for pair, distance, cosine in zip(pairs, g, x, strict=True):
        row = combined[pair]
        g_pass, x_pass = distance < 0.05, cosine > 0.9999
        require(float(row["max_displacement_A"]) == distance and float(row["xrd_cosine"]) == cosine
                and row["rmsd_A"] == geometry[pair]["rmsd_A"] and row["geometry_pass"] == str(bool(g_pass))
                and row["xrd_pass"] == str(bool(x_pass)) and row["both_pass"] == str(bool(g_pass and x_pass))
                and float(row["energy_gap_meV_per_repeat"]) == abs(relative[pair[0]] - relative[pair[1]]),
                f"Joined pair metrics or threshold decision differ for {pair}")

    summary = []
    strict_groups = None
    configurations = read_csv(clustering / "threshold_sensitivity.csv")
    require({(float(row["max_displacement_below_A"]), float(row["cosine_above"])) for row in configurations}
            == {(g_limit, x_limit) for g_limit in (0.05, 0.10, 0.15) for x_limit in (0.9999, 0.999)}
            and len(configurations) == 6, "Threshold sensitivity settings differ")
    for config in configurations:
        g_limit = float(config["max_displacement_below_A"])
        x_limit = float(config["cosine_above"])
        g_pass, x_pass = g < g_limit, x > x_limit
        joint = g_pass & x_pass
        dissimilarity = np.maximum(g / g_limit, (1 - x) / (1 - x_limit))
        cut = np.nextafter(1.0, 0.0)
        dissimilarity[joint] = np.minimum(dissimilarity[joint], cut)
        dissimilarity[~joint] = np.maximum(dissimilarity[~joint], 1.0)
        groups_by_label = defaultdict(list)
        labels = fcluster(linkage(dissimilarity, method="complete"), cut, criterion="distance")
        for identifier, label in zip(ids, labels, strict=True):
            groups_by_label[label].append(identifier)
        groups = sorted(groups_by_label.values())
        require(" | ".join(" ".join(group) for group in groups) == config["groups"],
                f"Complete-linkage membership differs at {g_limit}, {x_limit}")
        computed = [int(g_pass.sum()), int(x_pass.sum()), int(joint.sum()), len(groups)]
        reported = [int(config[name]) for name in ("geometry_pairs", "xrd_pairs", "joint_pairs", "cluster_count")]
        require(computed == reported, f"Threshold sensitivity counts differ at {g_limit}, {x_limit}")
        accepted_pairs = {pair for pair, passed in zip(pairs, joint, strict=True) if passed}
        require(all(pair in accepted_pairs for group in groups for pair in combinations(group, 2)),
                "A within-cluster pair fails a threshold")
        summary.append([g_limit, x_limit, *computed])
        if (g_limit, x_limit) == (0.05, 0.9999):
            strict_groups = groups

    existing = unique_index(read_csv(clustering / "clusters.csv"), "id")
    require(set(existing) == {(identifier,) for identifier in ids}, "The stable membership table has differing IDs")
    for cluster, group in enumerate(strict_groups, 1):
        for identifier in group:
            row = existing[identifier,]
            require(cluster == int(row["cluster"]) and relative[identifier] == float(row["relative_energy_meV_per_repeat"]),
                    f"Cluster ID or relative energy differs for {identifier}")
    return strict_groups, summary, [row for row in combined.values() if row["both_pass"] == "True"]


def make_tables(groups, endpoints, relative):
    members, representatives = [], []
    for cluster, group in enumerate(groups, 1):
        representative = min(group, key=lambda identifier: (relative[identifier], identifier))
        for identifier in group:
            endpoint = endpoints[identifier]
            member = {"cluster": cluster, "cluster_size": len(group), "id": identifier,
                      "candidate": endpoint["candidate"], "representative_id": representative,
                      "is_representative": identifier == representative, "energy_grade": "A",
                      "energy_eV_cell": endpoint["energy_eV_cell"],
                      "relative_energy_meV_per_repeat": endpoint["relative_energy_meV_per_repeat"],
                      "final_cif": endpoint["final_cif"], "final_sha256": endpoint["final_sha256"]}
            members.append(member)
            if identifier == representative:
                representatives.append({**member, "member_ids": " ".join(group)})
    return members, representatives


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pa6-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    calculations = args.pa6_root.resolve() / "calculations"
    raw_dir = calculations / "nylon6_external_108_gfn2" / "results"
    clustering = calculations / "nylon6_first_round_clustering" / "results"

    endpoints, relative, maxima = verify_raw_endpoints(raw_dir, clustering)
    groups, sensitivity, joint = verify_pairs(clustering, relative)
    members, representatives = make_tables(groups, endpoints, relative)
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "cluster_members.csv", members)
    write_csv(args.output / "cluster_representatives.csv", representatives)
    print(json.dumps({"endpoints": len(members), "clusters": len(representatives),
                      "max_A_and_D_projected_force_eV_A_and_A_D_deltas_meV_atom_eV_A": maxima,
                      "threshold_sensitivity": sensitivity, "strict_joint_pairs": joint}, indent=2))


if __name__ == "__main__":
    main()
