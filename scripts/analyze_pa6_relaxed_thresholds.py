"""Explore PA6 clustering tolerances and freshly validate the 0.05/0.10 A tier.

The 42-tier scan uses two archived same-mapping diagnostics per pair. It does
not claim to search every possible alignment. The moderate tier is separately
recomputed from CIFs with the PE-style multistart matcher; neither the strict
default nor any frozen input is modified, and no quantum calculation is run.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
from importlib.metadata import version
from itertools import combinations
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

sys.dont_write_bytecode = True
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from pymatgen.io.cif import CifParser
from scipy.cluster.hierarchy import fcluster, linkage

from periodic_pe_match import compare

ROOT = Path(__file__).resolve().parents[1]
STRICT = ROOT / "analyses/pa6_pe_clustering_20261202"
ARCHIVED = ROOT / "snapshot_pa6/calculations/nylon6_first_round_clustering/results"
CONFIGURATIONS = ((.02, .05), (.03, .05), (.035, .05), (.04, .075), (.05, .10), (.075, .15), (.10, .20))
ENERGY_LIMITS = (1., 2., 5., 19 / 3, 10., None)
MODERATE_RMS = .05
MODERATE_MAX = .10
MODERATE_ENERGY = 5.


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


def key(first, second):
    return tuple(sorted((first, second)))


def gap(first, second, endpoints):
    return abs(endpoints[first]["energy_eV_cell"] - endpoints[second]["energy_eV_cell"]) * 1000 / 8


def verify_manifest(path):
    data = json.loads(path.read_bytes())
    rows = data["files"] if isinstance(data, dict) else data
    for record in rows:
        source = (ROOT / record["path"]).resolve()
        require(source.is_relative_to(ROOT), "Manifest path escapes repository")
        require(source.stat().st_size == record["size_bytes"] and sha(source) == record["sha256"],
                f"Manifest verification failed: {record['path']}")
    return len(rows)


def same_mapping_score(row, rms, maximum):
    # Each max/RMS pair belongs to one actual archived alignment. Do not
    # combine an independently minimized RMS with an independently minimized max.
    return min(max(row["rmsd_A"] / rms, row["max_at_rms_alignment_A"] / maximum),
               max(row["rms_at_max_alignment_A"] / rms, row["max_displacement_A"] / maximum))


def greedy_groups(ordered, allowed):
    groups = []
    for identifier in ordered:
        for group in groups:
            if key(identifier, group[0]) in allowed:
                group.append(identifier)
                break
        else:
            groups.append([identifier])
    return groups


def cached_scan(ids, ordered, endpoints, geometry):
    records, grouping_records = [], []
    for rms, maximum in CONFIGURATIONS:
        geometry_allowed = {pair for pair, row in geometry.items() if same_mapping_score(row, rms, maximum) <= 1}
        for energy in ENERGY_LIMITS:
            allowed = {pair for pair in geometry_allowed if energy is None or gap(*pair, endpoints) <= energy}
            representative = greedy_groups(ordered, allowed)
            dissimilarity = []
            for first, second in combinations(ids, 2):
                score = same_mapping_score(geometry[first, second], rms, maximum)
                dissimilarity.append(score if energy is None else max(score, gap(first, second, endpoints) / energy))
            labels = fcluster(linkage(np.asarray(dissimilarity), method="complete"), 1., criterion="distance")
            linked = {}
            for identifier, label in zip(ids, labels, strict=True):
                linked.setdefault(int(label), []).append(identifier)
            rank = {identifier: i for i, identifier in enumerate(ordered)}
            complete = sorted((sorted(group, key=rank.get) for group in linked.values()), key=lambda group: rank[group[0]])
            require(all(key(a, b) in allowed for group in complete for a, b in combinations(group, 2)),
                    "A complete-link group contains a nonpassing pair")
            nonpassing = [list(key(a, b)) for group in representative for a, b in combinations(group, 2) if key(a, b) not in allowed]
            row = dict(rms_limit_A=rms, max_limit_A=maximum,
                       energy_limit_meV_per_repeat="disabled" if energy is None else energy,
                       cached_geometry_passing_pairs=len(geometry_allowed), cached_all_criteria_passing_pairs=len(allowed),
                       cached_representative_group_count=len(representative), cached_complete_link_group_count=len(complete),
                       representative_largest_group=max(map(len, representative)),
                       representative_within_group_nonpassing_pair_count=len(nonpassing),
                       fresh_representative_group_count="", fresh_all_criteria_passing_pairs="")
            records.append(row)
            grouping_records.append(dict(**row, representative_groups=representative, complete_link_groups=complete,
                                         representative_within_group_nonpassing_pairs=nonpassing))
    return records, grouping_records


def fresh_job(job):
    first, second, first_structure, second_structure, energy_delta, descriptor = job
    result = compare(first_structure, second_structure, rms_tol=MODERATE_RMS, max_tol=MODERATE_MAX)
    best, feasible = result["origin_optimized_best"], result["origin_optimized_match"]
    row = dict(id1=min(first, second), id2=max(first, second), moving_id=first, reference_id=second,
               energy_gap_meV_per_repeat=energy_delta, pair_distance_difference_max_A=descriptor,
               best_rms_A=best["rms_A"], max_at_best_rms_A=best["max_A"],
               feasible_rms_A=feasible["rms_A"] if feasible else "",
               feasible_max_A=feasible["max_A"] if feasible else "", geometry_pass=feasible is not None,
               starts=result["number_of_anchor_isometry_starts"],
               maximum_origin_refinement_steps=result["max_origin_refinement_steps"])
    witness = None
    if feasible:
        witness = dict(moving_id=first, reference_id=second, thresholds_A=result["thresholds_A"],
                       starts=result["number_of_anchor_isometry_starts"],
                       cell_lattice_isometries=result["cell_lattice_isometries"], mapping=feasible)
    return row, witness


def run(output, workers):
    manifest_paths = (STRICT / "input_manifest.json", ROOT / "provenance/pa6_source_manifest.json")
    verified_counts = {path.relative_to(ROOT).as_posix(): verify_manifest(path) for path in manifest_paths}
    endpoints = {row["id"]: dict(row, energy_eV_cell=float(row["energy_eV_cell"]),
                                 relative_energy_meV_per_repeat=float(row["relative_energy_meV_per_repeat"]))
                 for row in read_csv(STRICT / "endpoints.csv")}
    ids = sorted(endpoints)
    require(len(ids) == 108, "Expected 108 endpoints")
    ordered = sorted(ids, key=lambda identifier: (endpoints[identifier]["energy_eV_cell"], identifier))
    geometry = {(row["id1"], row["id2"]): {field: float(row[field]) for field in
                ("rmsd_A", "max_at_rms_alignment_A", "rms_at_max_alignment_A", "max_displacement_A")}
                for row in read_csv(ARCHIVED / "structure_pairs.csv")}
    require(set(geometry) == set(combinations(ids, 2)), "Archived geometry pairs do not cover all endpoints")
    table, cached_groups = cached_scan(ids, ordered, endpoints, geometry)
    print("Completed 42 cached same-mapping threshold configurations", flush=True)

    structures = {}
    for identifier in ids:
        row = endpoints[identifier]
        source = ROOT / row["final_cif"]
        require(sha(source) == row["final_sha256"], f"Endpoint checksum differs: {identifier}")
        structure, = CifParser(source, frac_tolerance=0).parse_structures(primitive=False, on_error="raise")
        require(structure.composition.get_el_amt_dict() == {"C": 48, "H": 88, "N": 8, "O": 8}, "Composition differs")
        require(np.allclose(structure.lattice.parameters, (9.43, 7.62, 17.46, 90, 90, 67), rtol=0, atol=1e-8), "Cell differs")
        structures[identifier] = structure
    strict_pairs = read_csv(STRICT / "pair_comparison.csv")
    require({(row["id1"], row["id2"]) for row in strict_pairs} == set(geometry), "Descriptor pair IDs differ")
    jobs = []
    for row in strict_pairs:
        first, second = row["id1"], row["id2"]
        energy_delta = gap(first, second, endpoints)
        require(abs(energy_delta - float(row["energy_gap_meV_per_repeat"])) < 1e-10, "Energy gap differs")
        descriptor = float(row["pair_distance_difference_max_A"])
        if energy_delta <= MODERATE_ENERGY and descriptor <= 2 * MODERATE_MAX + 1e-8:
            low, high = sorted((first, second), key=lambda identifier: (endpoints[identifier]["energy_eV_cell"], identifier))
            jobs.append((high, low, structures[high], structures[low], energy_delta, descriptor))
    require(len(jobs) == 400, f"Expected 400 energy-and-descriptor-eligible pairs, got {len(jobs)}")
    print(f"Fresh moderate-tier matching: 0/{len(jobs)} pairs; all 192 starts per pair", flush=True)
    matches, witnesses = [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for number, (row, witness) in enumerate(pool.map(fresh_job, jobs, chunksize=1), start=1):
            pair = row["id1"], row["id2"]
            row["cached_same_mapping_geometry_pass"] = same_mapping_score(geometry[pair], MODERATE_RMS, MODERATE_MAX) <= 1
            row["fresh_minus_cached_best_rms_A"] = row["best_rms_A"] - geometry[pair]["rmsd_A"]
            matches.append(row)
            if witness:
                witnesses.append(witness)
            if number % 50 == 0 or number == len(jobs):
                print(f"Fresh moderate-tier matching: {number}/{len(jobs)}", flush=True)
    matches.sort(key=lambda row: (row["id1"], row["id2"]))
    witnesses.sort(key=lambda witness: key(witness["moving_id"], witness["reference_id"]))
    allowed_geometry = {(row["id1"], row["id2"]) for row in matches if row["geometry_pass"]}
    fresh_groups, summaries = {}, []
    for energy in (1., 2., 5.):
        allowed = {pair for pair in allowed_geometry if gap(*pair, endpoints) <= energy}
        groups = greedy_groups(ordered, allowed)
        cached = next(row for row in cached_groups if row["rms_limit_A"] == MODERATE_RMS
                      and row["max_limit_A"] == MODERATE_MAX and row["energy_limit_meV_per_repeat"] == energy)
        fresh_groups[str(energy)] = groups
        summary = dict(energy_limit_meV_per_repeat=energy, freshly_confirmed_passing_pairs=len(allowed),
                       representative_group_count=len(groups), cached_group_count=cached["cached_representative_group_count"],
                       same_membership_as_cached=groups == cached["representative_groups"])
        summaries.append(summary)
        for row in table:
            if (row["rms_limit_A"], row["max_limit_A"], row["energy_limit_meV_per_repeat"]) == (MODERATE_RMS, MODERATE_MAX, energy):
                row["fresh_representative_group_count"] = len(groups)
                row["fresh_all_criteria_passing_pairs"] = len(allowed)
    main_groups = fresh_groups["5.0"]
    members, representatives = [], []
    for number, group in enumerate(main_groups, start=1):
        representative = group[0]
        rep_row = endpoints[representative]
        group_id = f"group_{number:03d}"
        representatives.append(dict(cluster_id=group_id, representative_id=representative, member_count=len(group),
                                    relative_energy_meV_per_repeat=rep_row["relative_energy_meV_per_repeat"],
                                    final_cif=rep_row["final_cif"], final_sha256=rep_row["final_sha256"]))
        for identifier in group:
            members.append(dict(cluster_id=group_id, id=identifier, representative_id=representative,
                                relative_energy_meV_per_repeat=endpoints[identifier]["relative_energy_meV_per_repeat"],
                                energy_gap_to_representative_meV_per_repeat=gap(identifier, representative, endpoints),
                                final_cif=endpoints[identifier]["final_cif"], final_sha256=endpoints[identifier]["final_sha256"]))
    require(len(members) == 108 and {row["id"] for row in members} == set(ids), "Member coverage differs")
    disagreements = [{field: row[field] for field in ("id1", "id2", "geometry_pass", "cached_same_mapping_geometry_pass")}
                     for row in matches if row["geometry_pass"] != row["cached_same_mapping_geometry_pass"]]
    summary = dict(candidate_count=108, total_pair_count=5778, fresh_pair_count=len(matches),
                   fresh_rms_limit_A=MODERATE_RMS, fresh_max_limit_A=MODERATE_MAX,
                   fresh_energy_prefilter_meV_per_repeat=MODERATE_ENERGY,
                   fresh_element_pair_distance_bound_A=2 * MODERATE_MAX + 1e-8,
                   pair_count_with_saved_feasible_witness=len(witnesses), energy_tiers=summaries,
                   cached_vs_fresh_decision_disagreements=disagreements,
                   max_abs_fresh_vs_cached_best_rms_A=max(abs(row["fresh_minus_cached_best_rms_A"]) for row in matches),
                   quantum_calculations_rerun=False, strict_default_changed=False,
                   search_limitation="192-start local assignment/origin refinement; not a general proof of global matching optimality")
    source_paths = [*manifest_paths, STRICT / "endpoints.csv", STRICT / "pair_comparison.csv",
                    ARCHIVED / "structure_pairs.csv", Path(__file__), Path(__file__).with_name("periodic_pe_match.py")]
    provenance = dict(verified_manifest_file_counts=verified_counts,
                      source_git_revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                      direct_inputs=[dict(path=path.relative_to(ROOT).as_posix(), size_bytes=path.stat().st_size, sha256=sha(path)) for path in source_paths],
                      endpoint_count=108, endpoint_hash_source="Strict analysis endpoints.csv; each CIF hash rechecked before parsing",
                      cached_scope="42 configurations using the two archived same-mapping diagnostics per pair; not a search over all mappings",
                      cached_complete_link_definition="Min over saved alignments of max(RMS/rms_limit, max_displacement/max_limit), then max with normalized energy gap; SciPy complete linkage at inclusive cutoff 1",
                      fresh_scope="All 400 pairs satisfying energy <=5 meV/repeat and sorted element-pair-distance bound <=0.20000001 A are freshly matched from CIFs; all other pairs fail a necessary condition for this tier",
                      energy_definition="abs(archived A-grade energy_eV_cell difference) * 1000 / 8; meV/C6H11NO",
                      grouping="Energy-sorted greedy first-matching representative; complete-link results are a separately labeled diagnostic",
                      libraries={name: version(name) for name in ("numpy", "scipy", "pymatgen", "pymatgen-core")},
                      quantum_calculations_rerun=False)
    write_csv(output / "threshold_sensitivity.csv", table)
    dump(output / "cached_groupings.json", dict(scope=provenance["cached_scope"], configurations=cached_groups))
    write_csv(output / "fresh_moderate_pair_comparison.csv", matches)
    dump(output / "fresh_moderate_witnesses.json", witnesses)
    dump(output / "fresh_moderate_groups.json", fresh_groups)
    write_csv(output / "fresh_moderate_members.csv", members)
    write_csv(output / "fresh_moderate_representatives.csv", representatives)
    dump(output / "fresh_moderate_summary.json", summary)
    dump(output / "provenance.json", provenance)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "work/pa6-relaxed-thresholds")
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    args = parser.parse_args()
    output = args.output.resolve()
    if args.workers < 1:
        parser.error("workers must be positive")
    if any(output.is_relative_to(ROOT / name) for name in ("snapshot", "snapshot_pa6")):
        parser.error("Output must be outside frozen snapshots")
    owned_names = ("threshold_sensitivity.csv", "cached_groupings.json", "fresh_moderate_pair_comparison.csv",
                   "fresh_moderate_witnesses.json", "fresh_moderate_groups.json", "fresh_moderate_members.csv",
                   "fresh_moderate_representatives.csv", "fresh_moderate_summary.json", "provenance.json")
    if any((output / name).exists() for name in owned_names):
        parser.error("One or more analysis output files already exist")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".pa6-relaxed-", dir=output.parent) as temporary:
        staging = Path(temporary)
        summary = run(staging, args.workers)
        output.mkdir(parents=True, exist_ok=True)
        for name in owned_names:
            (staging / name).rename(output / name)
    print(json.dumps(summary, indent=2))
    print(f"Results: {output}")


if __name__ == "__main__":
    main()
