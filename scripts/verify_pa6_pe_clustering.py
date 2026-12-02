"""Independently verify the archived PA6 PE-policy result and saved mappings.

This fixed-batch verifier imports neither the production CLI nor its matcher.
It reconstructs descriptors by exhaustive periodic images and checks every
saved coordinate-mapping witness. It does not repeat the multistart search.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path
import numpy as np
from pymatgen.io.cif import CifParser

ROOT = Path(__file__).resolve().parents[1]

def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def close(a, b, atol=2e-11):
    assert math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=atol), (a, b)

def minimum_squared_distances(differences, cell):
    """Exhaustive 125-image reference; independently certify excluded images."""
    minimum = np.full(len(differences), np.inf)
    for image in itertools.product(range(-2, 3), repeat=3):
        xyz = (differences - image) @ cell
        minimum = np.minimum(minimum, np.einsum("ij,ij->i", xyz, xyz))
    # Any excluded image has a coordinate of magnitude >= 3. A singular-value
    # bound proves all excluded-image distances exceed the minima found here.
    lower_bound = (3 - np.max(np.abs(differences), axis=1)) * np.linalg.svd(cell, compute_uv=False)[-1]
    assert np.all(lower_bound > 0) and np.all(np.sqrt(minimum) < lower_bound)
    return minimum

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis", type=Path,
                        default=ROOT / "analyses/pa6_pe_clustering_20261202",
                        help="Analysis directory (default: repository archived PA6 PE result)")
    parser.add_argument("--output", type=Path,
                        help="Optional JSON report; otherwise print only")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires Python assertions; do not use -O or PYTHONOPTIMIZE")
    OUT = args.analysis.resolve()
    if not OUT.is_dir():
        parser.error(f"Analysis directory does not exist: {OUT}")
    output = args.output.resolve() if args.output is not None else None
    if output is not None and any(output.is_relative_to(ROOT / archive)
                                  for archive in ("snapshot", "snapshot_pa6")):
        parser.error("Write reports outside the frozen snapshots")

    manifest = json.loads((OUT / "input_manifest.json").read_bytes())
    for row in manifest:
        path = ROOT / row["path"]
        assert path.stat().st_size == row["size_bytes"]
        assert digest(path) == row["sha256"], row["path"]

    endpoint_rows = csv_rows(OUT / "endpoints.csv")
    endpoints = {row["id"]: row for row in endpoint_rows}
    assert len(endpoint_rows) == len(endpoints) == 108
    assert endpoint_rows == sorted(endpoint_rows, key=lambda row: (float(row["energy_eV_cell"]), row["id"]))
    structures = {}
    descriptors = {}
    descriptor_vs_pymatgen_max = 0.0
    for identifier, row in endpoints.items():
        path = ROOT / row["final_cif"]
        assert digest(path) == row["final_sha256"]
        structure, = CifParser(path, frac_tolerance=0).parse_structures(primitive=False, on_error="raise")
        assert len(structure) == 152
        assert structure.composition.get_el_amt_dict() == {"C": 48, "H": 88, "N": 8, "O": 8}
        structures[identifier] = structure
        symbols = np.array([str(site.specie) for site in structure])
        left, right = np.triu_indices(152, 1)
        differences = structure.frac_coords[left] - structure.frac_coords[right]
        distances = np.sqrt(minimum_squared_distances(differences, structure.lattice.matrix))
        descriptor_vs_pymatgen_max = max(descriptor_vs_pymatgen_max, float(np.max(np.abs(distances - structure.distance_matrix[left, right]))))
        kinds = np.array(["-".join(sorted((a, b))) for a, b in zip(symbols[left], symbols[right])])
        descriptors[identifier] = {kind: np.sort(distances[kinds == kind]) for kind in set(kinds)}

    pairs = csv_rows(OUT / "pair_comparison.csv")
    pair_index = {(row["id1"], row["id2"]): row for row in pairs}
    assert len(pairs) == len(pair_index) == 5778
    assert set(pair_index) == set(itertools.combinations(sorted(endpoints), 2))
    pair_counts = Counter()
    for (left, right), row in pair_index.items():
        gap = abs(float(endpoints[left]["energy_eV_cell"]) - float(endpoints[right]["energy_eV_cell"])) * 125
        bound = max(float(np.max(np.abs(descriptors[left][kind] - descriptors[right][kind]))) for kind in descriptors[left])
        close(gap, row["energy_gap_meV_per_repeat"])
        close(bound, row["pair_distance_difference_max_A"])
        assert (row["energy_pass"] == "True") == (gap <= 1)
        assert (row["pair_distance_pass"] == "True") == (bound <= 0.10000001)
        assert (row["geometry_recomputed"] == "True") == (bound <= 0.10000001)
        pair_counts["energy_eligible"] += gap <= 1
        pair_counts["pair_distance_eligible"] += bound <= 0.10000001
        pair_counts["joint_prefilter_eligible"] += gap <= 1 and bound <= 0.10000001

    witnesses = json.loads((OUT / "matching_witnesses.json").read_bytes())
    assert len(witnesses) == 53
    assert {tuple(sorted((w["first_id"], w["second_id"]))) for w in witnesses} == {key for key, row in pair_index.items() if row["pair_distance_pass"] == "True"}
    records_verified = 0
    max_record_error = 0.0
    min_rms = math.inf
    for witness in witnesses:
        first = structures[witness["first_id"]]
        second = structures[witness["second_id"]]
        assert float(endpoints[witness["first_id"]]["energy_eV_cell"]) >= float(endpoints[witness["second_id"]]["energy_eV_cell"])
        cell = first.lattice.matrix
        assert np.allclose(cell, second.lattice.matrix, atol=1e-12, rtol=0)
        metric = cell @ cell.T
        numbers1 = np.array([site.specie.Z for site in first])
        numbers2 = np.array([site.specie.Z for site in second])
        operations = witness["cell_lattice_isometries"]
        assert len(operations) == 4 and len({tuple(np.ravel(op)) for op in operations}) == 4
        assert witness["number_of_anchor_isometry_starts"] == 192
        for operation in operations:
            operation = np.array(operation)
            assert np.array_equal(operation, operation.astype(int))
            assert abs(round(np.linalg.det(operation))) == 1
            assert np.allclose(operation @ metric @ operation.T, metric, rtol=0, atol=1e-9)
        for name in ("anchor_only_squared_assignment_best", "origin_optimized_best", "origin_optimized_match"):
            record = witness[name]
            if record is None:
                continue
            mapping = np.array(record["atom_mapping"])
            images = np.array(record["periodic_image_shifts"])
            operation = np.array(record["fractional_isometry_matrix"])
            shift = np.array(record["origin_shift_fractional"])
            assert mapping.shape == (152,) and set(mapping.tolist()) == set(range(152))
            assert np.array_equal(numbers1, numbers2[mapping])
            assert images.shape == (152, 3) and np.array_equal(images, images.astype(int))
            assert operation.tolist() in operations
            # NumPy modulo can round a negative sub-ulp origin to exactly 1.0.
            assert np.all((shift >= 0) & (shift <= 1))
            residual_frac = first.frac_coords @ operation + shift - second.frac_coords[mapping] - images
            residual = residual_frac @ cell
            lengths = np.linalg.norm(residual, axis=1)
            rms = float(np.sqrt(np.mean(lengths**2)))
            maximum = float(lengths.max())
            close(rms, record["rms_A"])
            close(maximum, record["max_A"])
            assert np.allclose(residual.mean(axis=0), record["mean_residual_cartesian_A"], atol=1e-12, rtol=0)
            # The reconstructed image displacement itself must be the exact MIC.
            local_min = np.sqrt(minimum_squared_distances(residual_frac, cell))
            assert np.allclose(local_min, lengths, atol=2e-11, rtol=0)
            if name != "anchor_only_squared_assignment_best":
                assert np.linalg.norm(residual.mean(axis=0)) < 1e-11
            records_verified += 1
            max_record_error = max(max_record_error, abs(rms-record["rms_A"]), abs(maximum-record["max_A"]))
        record = witness["origin_optimized_best"]
        min_rms = min(min_rms, record["rms_A"])
        row = pair_index[tuple(sorted((witness["first_id"], witness["second_id"]))) ]
        close(record["rms_A"], row["best_rms_A"])
        close(record["max_A"], row["max_at_best_rms_A"])
        assert witness["origin_optimized_match"] is None and witness["origin_optimized_passes"] is False
        assert row["geometry_pass"] == "False" and row["all_criteria_pass"] == "False"
    assert min_rms > .02

    clusters = csv_rows(OUT / "clusters.csv")
    representatives = csv_rows(OUT / "representatives.csv")
    assert len(clusters) == len(representatives) == 108
    assert {row["id"] for row in clusters} == {row["id"] for row in representatives} == set(endpoints)
    assert len({row["cluster_id"] for row in representatives}) == 108
    for index, (cluster, representative, endpoint) in enumerate(zip(clusters, representatives, endpoint_rows), start=1):
        expected_group = f"group_{index:03d}"
        assert cluster["cluster_id"] == representative["cluster_id"] == expected_group
        assert cluster["id"] == representative["id"] == endpoint["id"] == representative["representative_id"]
        assert representative["member_count"] == "1"
        assert float(cluster["delta_to_representative_meV_per_repeat"]) == 0
        assert digest(OUT / representative["representative_cif"]) == endpoint["final_sha256"]
    sensitivities = csv_rows(OUT / "energy_sensitivity.csv")
    assert [row["energy_limit_meV_per_repeat"] for row in sensitivities] == ["0.1", "0.5", "1.0", "2.0", str(19/3), "disabled"]
    assert all(row["passing_pairs"] == "0" and row["cluster_count"] == "108" for row in sensitivities)
    assert len(csv_rows(OUT / "legacy_comparison.csv")) == 2

    legacy_geometry = {(row["id1"], row["id2"]): row for row in csv_rows(ROOT / "snapshot_pa6/calculations/nylon6_first_round_clustering/results/structure_pairs.csv")}
    legacy_rms_differences = [abs(float(row["best_rms_A"]) - float(legacy_geometry[key]["rmsd_A"])) for key, row in pair_index.items() if row["geometry_recomputed"] == "True"]
    assert len(legacy_rms_differences) == 53 and max(legacy_rms_differences) < 1e-12

    report = {
        "passed": True,
        "validator_sha256": digest(Path(__file__)),
        "input_manifest_sha256": digest(OUT / "input_manifest.json"),
        "input_files_verified": len(manifest),
        "endpoint_cifs_verified": 108,
        "descriptor_pairs_recomputed": 5778,
        "descriptor_minimum_image_reference": "Exhaustive 125 images; singular-value lower bound excludes all omitted images for every distance",
        "descriptor_max_difference_from_pymatgen_A": descriptor_vs_pymatgen_max,
        "prefilter_counts": dict(pair_counts),
        "witness_pairs_verified": len(witnesses),
        "saved_mapping_records_reconstructed": records_verified,
        "witness_checks": ["bijective atom map", "element preservation", "integer image shifts", "metric-preserving unimodular operation", "exact MIC by independent 125-image reference", "RMS/max from same reconstructed mapping", "optimized-origin zero mean", "192 starts per pair", "energy ordering"],
        "maximum_mapping_metric_reconstruction_error_A": max_record_error,
        "minimum_recomputed_RMS_A": min_rms,
        "geometry_eligible_pairs": 0,
        "clusters_verified": 108,
        "representative_cif_checksums_verified": 108,
        "energy_sensitivity_rows_verified": len(sensitivities),
        "quantum_calculations_rerun": False,
        "matching_search_reexecuted": False,
        "limitations": ["Reconstructs all saved witnesses but does not rerun all 192 starts or claim a global-optimum proof"],
        "fresh_vs_archived_RMS_comparisons": len(legacy_rms_differences),
        "fresh_vs_archived_RMS_max_difference_A": max(legacy_rms_differences),
    }
    rendered = json.dumps(report, indent=2) + "\n"
    if output is not None:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(rendered, encoding="utf-8")
    print(rendered, end="")


if __name__ == "__main__":
    main()
