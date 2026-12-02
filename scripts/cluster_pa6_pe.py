"""Apply the historical PE GFN2 representative-clustering policy to PA6 endpoints.

Reads the frozen 108-candidate archive without running a quantum calculation.
The PA6 lattice, space-group setting and repeat unit replace their PE-specific
counterparts. The historical energy-sorted representative policy and inclusive
RMS/max/energy thresholds are retained. Outputs never overwrite an existing run.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import importlib.util
from importlib.metadata import version
from itertools import combinations
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from pymatgen.core.operations import SymmOp
from pymatgen.io.cif import CifParser
from scipy.optimize import linear_sum_assignment

from periodic_pe_match import compare

ROOT = Path(__file__).resolve().parents[1]
PA6 = ROOT / "snapshot_pa6"
RAW = PA6 / "calculations/nylon6_external_108_gfn2/results"
LEGACY = PA6 / "calculations/nylon6_first_round_clustering/results"
AUDIT = PA6 / "reports/PA6_108_20261202/source/audit_clusters.py"
PE_METHOD = ROOT / "snapshot/calculations/pe_pnam_candidates_20261020/assess_candidates.py"
PE_MATCHER = PE_METHOD.parent / "audits/approx_match_check.py"
REPEATS = 8
RMS_LIMIT = 0.02
MAX_LIMIT = 0.05
ENERGY_LIMIT = 1.0
PAIR_BOUND = 2 * MAX_LIMIT + 1e-8
TARGET_OPERATIONS = ("x,y,z", "-x+1/2,-y+1/2,z+1/2", "-x,-y,-z", "x+1/2,y+1/2,-z+1/2")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def relative(path):
    return path.resolve().relative_to(ROOT).as_posix()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    require(bool(rows), f"No rows for {path}")
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def pair_key(first, second):
    return tuple(sorted((first, second)))


def energy_gap(first_eV_cell, second_eV_cell):
    return abs(first_eV_cell - second_eV_cell) * 1000 / REPEATS


def representative_groups(endpoints, geometry_passes, energy_limit=ENERGY_LIMIT):
    """The PE first-matching-representative policy; this is not complete linkage."""
    groups = []
    for row in sorted(endpoints, key=lambda r: (r["energy_eV_cell"], r["id"])):
        for group in groups:
            representative = group["representative"]
            if energy_limit is not None and energy_gap(row["energy_eV_cell"], representative["energy_eV_cell"]) > energy_limit:
                continue
            if pair_key(row["id"], representative["id"]) in geometry_passes:
                group["members"].append(row)
                break
        else:
            groups.append(dict(cluster_id=f"group_{len(groups) + 1:03d}", representative=row, members=[row]))
    return groups


def fingerprint(structure):
    """Element-pair sorted MIC distances and the PA6 target-symmetry check."""
    species = np.asarray([str(site.specie) for site in structure])
    mismatch = species[:, None] != species[None, :]
    symmetry_max = 0.0
    for xyz in TARGET_OPERATIONS:
        transformed = SymmOp.from_xyz_str(xyz).operate_multi(structure.frac_coords)
        distances = structure.lattice.get_all_distances(transformed, structure.frac_coords)
        rows, cols = linear_sum_assignment(np.where(mismatch, 1e30, distances ** 2))
        require(not mismatch[rows, cols].any(), "Target-symmetry atom assignment changes elements")
        symmetry_max = max(symmetry_max, float(distances[rows, cols].max()))
    require(symmetry_max < 1e-5, "PA6 target space-group operations are not contained")
    indices = np.triu_indices(len(structure), 1)
    kinds = np.asarray(["-".join(sorted((a, b))) for a, b in zip(species[indices[0]], species[indices[1]], strict=True)])
    distances = structure.distance_matrix[indices]
    return {kind: np.sort(distances[kinds == kind]) for kind in sorted(set(kinds))}, symmetry_max


def load_inputs():
    spec = importlib.util.spec_from_file_location("pa6_frozen_endpoint_audit", AUDIT)
    audit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit)
    frozen_endpoints, relative_energies, audit_maxima = audit.verify_raw_endpoints(RAW, LEGACY)
    manifest = read_csv(RAW / "candidates.csv")
    structures, endpoints, files, settings = {}, [], set(), {}
    files.update((RAW / "candidates.csv", RAW / "verification_summary.json", LEGACY / "endpoints.csv",
                  LEGACY / "summary.json", LEGACY / "pair_comparison.csv"))
    for record in sorted(manifest, key=lambda r: r["candidate"]):
        identifier = record["candidate"][-4:]
        source = RAW / record["final_cif"]
        structure, = CifParser(source, frac_tolerance=0).parse_structures(primitive=False, on_error="raise")
        structures[identifier] = structure
        endpoints.append(dict(id=identifier, candidate=record["candidate"],
                              energy_eV_cell=float(record["energy_eV_cell"]),
                              relative_energy_meV_per_repeat=relative_energies[identifier],
                              final_cif=relative(source), final_sha256=frozen_endpoints[identifier]["final_sha256"],
                              max_projected_force_eV_A=max(float(record["max_projected_force_common_eV_A"]),
                                                          float(record["max_projected_force_reference_eV_A"]))))
        files.update((source, RAW / record["optimization_attempt"] / record["candidate"] / "summary.json"))
        for field, grade in (("common_point", "A"), ("reference_point", "D")):
            point_file = RAW / record[field] / "point.json"
            point = json.loads(point_file.read_bytes())
            this_settings = point["key"]["settings"]
            require(grade not in settings or settings[grade] == this_settings, f"Inconsistent {grade} settings")
            settings[grade] = this_settings
            files.add(point_file)
    files.update((AUDIT, PE_METHOD, PE_MATCHER, Path(__file__), Path(__file__).with_name("periodic_pe_match.py")))
    inputs_manifest = [dict(path=relative(path), size_bytes=path.stat().st_size, sha256=sha(path)) for path in sorted(files)]
    return structures, endpoints, inputs_manifest, audit_maxima, settings


def compare_job(job):
    first_id, second_id, first, second = job
    result = compare(first, second, rms_tol=RMS_LIMIT, max_tol=MAX_LIMIT)
    return dict(first_id=first_id, second_id=second_id, **result)


def run(output, workers):
    structures, endpoints, inputs_manifest, audit_maxima, settings = load_inputs()
    indexed = {row["id"]: row for row in endpoints}
    print(f"Verified {len(endpoints)} CIFs, final optimization attempts and 216 A/D single points", flush=True)
    fingerprints, symmetry_errors = {}, {}
    for identifier, structure in structures.items():
        fingerprints[identifier], symmetry_errors[identifier] = fingerprint(structure)
    pairs, jobs = [], []
    for first, second in combinations(sorted(indexed), 2):
        gap = energy_gap(indexed[first]["energy_eV_cell"], indexed[second]["energy_eV_cell"])
        bound = max(float(np.max(np.abs(fingerprints[first][kind] - fingerprints[second][kind])))
                    for kind in fingerprints[first])
        passed = bound <= PAIR_BOUND
        pairs.append(dict(id1=first, id2=second, energy_gap_meV_per_repeat=gap, energy_pass=gap <= ENERGY_LIMIT,
                          pair_distance_difference_max_A=bound, pair_distance_bound_A=PAIR_BOUND,
                          pair_distance_pass=passed))
        if passed:
            # PE compares the later, higher-energy candidate to the existing lower-energy representative.
            low, high = sorted((first, second), key=lambda key: (indexed[key]["energy_eV_cell"], key))
            jobs.append((high, low, structures[high], structures[low]))
    print(f"Screened {len(pairs)} pairs; {len(jobs)} require explicit periodic matching", flush=True)
    witnesses = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for n, result in enumerate(pool.map(compare_job, jobs, chunksize=1), start=1):
            witnesses[pair_key(result["first_id"], result["second_id"])] = result
            if n % 5 == 0 or n == len(jobs):
                print(f"Periodic matching: {n}/{len(jobs)}", flush=True)
    geometry_passes = set()
    for pair in pairs:
        key = pair_key(pair["id1"], pair["id2"])
        witness = witnesses.get(key)
        best = witness["origin_optimized_best"] if witness else None
        feasible = witness["origin_optimized_match"] if witness else None
        geometry_pass = feasible is not None
        if geometry_pass:
            require(feasible["rms_A"] <= RMS_LIMIT and feasible["max_A"] <= MAX_LIMIT,
                    f"A single mapping must pass both geometry bounds: {key}")
            geometry_passes.add(key)
        pair.update(geometry_recomputed=witness is not None,
                    best_rms_A=best["rms_A"] if best else "",
                    max_at_best_rms_A=best["max_A"] if best else "",
                    feasible_rms_A=feasible["rms_A"] if feasible else "",
                    feasible_max_A=feasible["max_A"] if feasible else "",
                    geometry_pass=geometry_pass, all_criteria_pass=geometry_pass and pair["energy_pass"],
                    first_rejection=("energy" if not pair["energy_pass"] else
                                     "necessary_pair_distance_bound" if not pair["pair_distance_pass"] else
                                     "same_mapping_geometry" if not geometry_pass else ""))
    groups = representative_groups(endpoints, geometry_passes)
    members, representatives = [], []
    rep_dir = output / "representatives"
    rep_dir.mkdir()
    for group in groups:
        rep = group["representative"]
        rep_file = rep_dir / f"{group['cluster_id']}_{rep['candidate']}.cif"
        shutil.copyfile(ROOT / rep["final_cif"], rep_file)
        require(sha(rep_file) == rep["final_sha256"], "Representative copy checksum differs")
        representatives.append(dict(cluster_id=group["cluster_id"], representative_id=rep["id"],
                                    member_count=len(group["members"]), **rep,
                                    representative_cif=rep_file.relative_to(output).as_posix()))
        for member in group["members"]:
            members.append(dict(cluster_id=group["cluster_id"], representative_id=rep["id"], **member,
                                delta_to_representative_meV_per_repeat=energy_gap(member["energy_eV_cell"], rep["energy_eV_cell"])))
    require(len(members) == len(indexed) == len({row["id"] for row in members}), "Candidate coverage is not one-to-one")
    sensitivities = []
    for limit in (0.1, 0.5, 1.0, 2.0, 19 / 3, None):
        grouped = representative_groups(endpoints, geometry_passes, limit)
        sensitivities.append(dict(energy_limit_meV_per_repeat="disabled" if limit is None else limit,
                                  rms_limit_A=RMS_LIMIT, max_limit_A=MAX_LIMIT,
                                  passing_pairs=sum(row["geometry_pass"] and (limit is None or row["energy_gap_meV_per_repeat"] <= limit) for row in pairs),
                                  cluster_count=len(grouped)))
    old_pairs = {(row["id1"], row["id2"]): row for row in read_csv(LEGACY / "pair_comparison.csv")}
    legacy_comparison = []
    for pair in pairs:
        old = old_pairs[pair["id1"], pair["id2"]]
        if old["both_pass"] == "True":
            legacy_comparison.append(dict(id1=pair["id1"], id2=pair["id2"],
                                          old_max_displacement_A=float(old["max_displacement_A"]),
                                          old_xrd_cosine=float(old["xrd_cosine"]),
                                          fresh_rms_A=pair["best_rms_A"], fresh_max_at_same_mapping_A=pair["max_at_best_rms_A"],
                                          energy_gap_meV_per_repeat=pair["energy_gap_meV_per_repeat"],
                                          pe_geometry_pass=pair["geometry_pass"], pe_energy_pass=pair["energy_pass"],
                                          pe_same_cluster=pair["all_criteria_pass"]))
    protocol = dict(material="ordered alpha-PA6", atom_count=152, composition="C48 H88 N8 O8",
                    chemical_repeat="C6H11NO", repeat_units_per_cell=REPEATS,
                    fixed_cell_A_deg=list(next(iter(structures.values())).lattice.parameters),
                    target_spacegroup_number=14, target_setting="P 1 1 21/n", target_operations=list(TARGET_OPERATIONS),
                    grouping="energy-sorted greedy first matching representative (historical PE GFN2 policy)",
                    energy_source="archived A-grade energy_eV_cell; no inference about E versus F(T)",
                    energy_tolerance_meV_per_repeat=ENERGY_LIMIT,
                    energy_normalization_note="1 meV/C6H11NO is a per-chemical-repeat transfer of the PE 1 meV/CH2 rule, not a PA6-calibrated physical tolerance",
                    rms_tolerance_A=RMS_LIMIT, maximum_displacement_tolerance_A=MAX_LIMIT,
                    inclusive_thresholds=True, same_mapping_required=True, xrd_used_for_clustering=False,
                    pair_distance_prefilter="Sorted periodic distances for each element-pair type; max difference <= 2*maximum_displacement + 1e-8 A",
                    periodic_matching="Exact nonorthogonal minimum images; lattice-metric-preserving integer isometries; all carbon anchors; alternating element-preserving Hungarian assignment and mean-residual origin refinement",
                    search_limitation="Multistart local assignment/translation refinement; not a general global matching proof",
                    raw_endpoint_force_limit_eV_A=0.05,
                    force_limit_note="Existing PA6 acceptance retained; PE's finer <0.01 eV/A optimization was not rerun",
                    numerical_settings=settings,
                    libraries={name: version(name) for name in ("numpy", "scipy", "pymatgen", "pymatgen-core")},
                    source_git_revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                    source_pe_method=relative(PE_METHOD), source_pe_matcher=relative(PE_MATCHER))
    summary = dict(candidate_count=len(endpoints), pair_count=len(pairs),
                   energy_eligible_pairs=sum(row["energy_pass"] for row in pairs),
                   pair_distance_eligible_pairs=len(jobs),
                   energy_and_pair_distance_eligible_pairs=sum(row["energy_pass"] and row["pair_distance_pass"] for row in pairs),
                   freshly_matched_pairs=len(witnesses), geometry_passing_pairs=len(geometry_passes),
                   all_criteria_passing_pairs=sum(row["all_criteria_pass"] for row in pairs),
                   cluster_count=len(groups), cluster_size_distribution=dict(sorted(Counter(len(group["members"]) for group in groups).items())),
                   lowest_energy_candidate=min(endpoints, key=lambda row: row["energy_eV_cell"])["candidate"],
                   first_rejection_counts=dict(Counter(row["first_rejection"] for row in pairs)),
                   maximum_target_symmetry_displacement_A=max(symmetry_errors.values()),
                   archived_AD_audit_maxima=dict(zip(("A_projected_fmax_eV_A", "D_projected_fmax_eV_A", "delta_energy_meV_atom", "raw_force_vector_delta_eV_A"), audit_maxima, strict=True)),
                   quantum_calculations_performed=False,
                   scientific_scope="Tolerance groups of the archived 0.05 eV/A fixed-cell GFN2 endpoints, not confirmed polymorphs or independently verified local minima")
    write_csv(output / "endpoints.csv", sorted(endpoints, key=lambda row: (row["energy_eV_cell"], row["id"])))
    write_csv(output / "clusters.csv", members)
    write_csv(output / "representatives.csv", representatives)
    write_csv(output / "pair_comparison.csv", pairs)
    write_csv(output / "energy_sensitivity.csv", sensitivities)
    write_csv(output / "legacy_comparison.csv", legacy_comparison)
    dump(output / "matching_witnesses.json", list(witnesses.values()))
    dump(output / "input_manifest.json", inputs_manifest)
    dump(output / "protocol.json", protocol)
    dump(output / "summary.json", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "work/pa6-pe-clustering")
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    args = parser.parse_args()
    output = args.output.resolve()
    if args.workers < 1:
        parser.error("workers must be positive")
    if output.exists():
        parser.error(f"Output already exists: {output}")
    if any(output.is_relative_to(ROOT / archive) for archive in ("snapshot", "snapshot_pa6")):
        parser.error("Write new analyses outside the frozen snapshots")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".pa6-pe-", dir=output.parent) as temporary:
        staging = Path(temporary) / "results"
        staging.mkdir()
        summary = run(staging, args.workers)
        staging.rename(output)
    print(json.dumps(summary, indent=2))
    print(f"Results: {output}")


if __name__ == "__main__":
    main()
