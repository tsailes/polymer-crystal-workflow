"""Cluster all accepted fixed-cell Nylon 6 endpoints by geometry and simulated XRD."""

import argparse
import csv
import hashlib
import json
import os
import re
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from itertools import combinations
from pathlib import Path

sys.dont_write_bytecode = True
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from pymatgen.analysis.diffraction.xrd import XRDCalculator
from pymatgen.io.cif import CifParser

HERE = Path(__file__).resolve().parent
CALCULATIONS = HERE.parent
RESULTS = CALCULATIONS / "nylon6_external_108_gfn2" / "results"
LEGACY = CALCULATIONS / "nylon6_first16_clustering"
sys.path.insert(0, str(LEGACY))

from compare_endpoints import groups
from compare_structures import SEARCH_STOL, compare, save_csv
from packing.analyze_packing import analyze as analyze_packing
from xrd.compare_xrd import ANGLE, LAMBDA, MAIN_WIDTH, WIDTHS, profile, write_csv

CELL = (9.43, 7.62, 17.46, 90, 90, 67)
COMPOSITION = {"C": 48, "H": 88, "N": 8, "O": 8}
REPEATS = 8
GEOMETRY_LIMIT = 0.05
XRD_LIMIT = 0.9999


def inputs(results, manifest, expected_count):
    manifest_bytes = manifest.read_bytes()
    records = list(csv.DictReader(manifest_bytes.decode("utf-8-sig").splitlines()))
    candidates = [row["candidate"] for row in records]
    if len(candidates) != expected_count or len(set(candidates)) != expected_count:
        raise ValueError(f"Expected {expected_count} unique candidates in {manifest}; got {len(set(candidates))}.")
    checks = json.loads((results / "verification_summary.json").read_bytes())
    incomplete = [row["candidate"] for row in records
                  if row["optimization"] != "converged" or row["verification"] != "accepted"
                  or checks.get(row["candidate"], {}).get("status") != "accepted"]
    if incomplete:
        examples = ", ".join(incomplete[:8])
        raise ValueError(f"{len(incomplete)}/{expected_count} endpoints are awaiting acceptance (first IDs: {examples})")

    structures, endpoint_rows = {}, []
    for row in sorted(records, key=lambda r: r["candidate"]):
        candidate = row["candidate"]
        if not re.fullmatch(r"nylon6_\d{4}", candidate):
            raise ValueError(f"Invalid candidate ID: {candidate}")
        identifier = candidate.removeprefix("nylon6_")
        check = checks[candidate]
        energy = float(row["energy_eV_cell"])
        if (row["common_grade"] != "A" or check["common_grade"] != "A"
                or check["reference_grade"] != "D" or not check["within_tolerances"]
                or not np.isfinite(energy) or energy != check["common_energy_eV_cell"]):
            raise ValueError(f"Inconsistent endpoint verification: {candidate}")
        metrics = (check["common_projected_fmax_eV_A"], check["reference_projected_fmax_eV_A"],
                   check["delta_energy_meV_atom"], check["max_raw_force_vector_delta_eV_A"])
        if not all(0 <= value < limit for value, limit in zip(metrics, (0.05, 0.05, 0.1, 0.002), strict=True)):
            raise ValueError(f"Endpoint verification exceeds the tolerances: {candidate}")

        cif = (results / row["final_cif"]).resolve()
        if not cif.is_relative_to(results) or row["final_cif"] != check["final_structure"]:
            raise ValueError(f"Invalid endpoint path: {candidate}")
        if hashlib.sha256(cif.read_bytes()).hexdigest() != check["final_sha256"]:
            raise ValueError(f"Endpoint CIF checksum mismatch: {candidate}")
        structure, = CifParser(cif, frac_tolerance=0).parse_structures(primitive=False, on_error="raise")
        if structure.composition.get_el_amt_dict() != COMPOSITION:
            raise ValueError(f"Unexpected expanded composition: {candidate}")
        if not np.allclose(structure.lattice.parameters, CELL, rtol=0, atol=1e-8):
            raise ValueError(f"Unexpected fixed cell: {candidate}")
        structures[identifier] = structure
        endpoint_rows.append(dict(id=identifier, candidate=candidate, energy_eV_cell=energy,
                                  final_cif=row["final_cif"], final_sha256=check["final_sha256"]))

    minimum = min(row["energy_eV_cell"] for row in endpoint_rows)
    for row in endpoint_rows:
        row["relative_energy_meV_per_repeat"] = (row["energy_eV_cell"] - minimum) * 1000 / REPEATS
    return structures, endpoint_rows, hashlib.sha256(manifest_bytes).hexdigest()


def simulate_xrd(structures, output):
    ids = list(structures)
    pairs = list(combinations(range(len(ids)), 2))
    calculator = XRDCalculator(wavelength=LAMBDA, symprec=0)
    spectra = {width: [] for width in WIDTHS}
    peaks = []
    for identifier, structure in structures.items():
        pattern = calculator.get_pattern(structure, scaled=False, two_theta_range=(4, 91))
        peaks.extend((identifier, x, y) for x, y in zip(pattern.x, pattern.y, strict=True))
        for width in WIDTHS:
            spectra[width].append(profile(pattern, width))
    similarities = {}
    for width, profiles in spectra.items():
        array = np.asarray(profiles)
        unit = array / np.linalg.norm(array, axis=1, keepdims=True)
        cosines = unit @ unit.T
        if not np.allclose(np.diag(cosines), 1) or not np.all(cosines >= 0):
            raise ValueError(f"Invalid powder pattern cosine matrix at FWHM {width}")
        upper = np.triu(np.clip(cosines, 0, 1), k=1)
        symmetric = upper + upper.T
        np.fill_diagonal(symmetric, 1.0)
        similarities[width] = symmetric
    main = similarities[MAIN_WIDTH]
    output.mkdir()
    write_csv(output / "xrd_pairs.csv", ("id1", "id2", "cosine"),
              ((ids[i], ids[j], main[i, j]) for i, j in pairs))
    write_csv(output / "width_sensitivity.csv", ("id1", "id2", *(f"cos_{w:.1f}_deg" for w in WIDTHS)),
              ((ids[i], ids[j], *(similarities[w][i, j] for w in WIDTHS)) for i, j in pairs))
    write_csv(output / "powder_peaks.csv", ("id", "two_theta_deg", "integrated_intensity_arb"), peaks)
    np.savetxt(output / "profiles.csv", np.column_stack([ANGLE, *spectra[MAIN_WIDTH]]),
               delimiter=",", fmt="%.10g", header="two_theta_deg," + ",".join(ids), comments="")
    return main


def compare_geometry(structures, workers):
    ids = list(structures)
    indexed_pairs = list(combinations(range(len(ids)), 2))
    jobs = ((ids[i], ids[j], structures[ids[i]], structures[ids[j]]) for i, j in indexed_pairs)
    distances = np.zeros((len(ids), len(ids)))
    rows = []
    total = len(indexed_pairs)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        comparisons = pool.map(compare, jobs, chunksize=4)
        for n, ((i, j), row) in enumerate(zip(indexed_pairs, comparisons, strict=True), start=1):
            distances[i, j] = distances[j, i] = row["max_displacement_A"]
            rows.append(row)
            if n % 100 == 0 or n == total:
                print(f"Geometry comparisons: {n}/{total}", flush=True)
    if not np.isfinite(distances).all() or np.min(distances) < 0:
        raise ValueError("Invalid geometry distance matrix")
    return distances, rows


def combine(output, endpoints, geom_rows, distances, cosines):
    ids = [row["id"] for row in endpoints]
    energies = {row["id"]: row["relative_energy_meV_per_repeat"] for row in endpoints}
    rows = []
    for (i, j), row in zip(combinations(range(len(ids)), 2), geom_rows, strict=True):
        g, x = distances[i, j], cosines[i, j]
        left, right = ids[i], ids[j]
        rows.append(dict(id1=left, id2=right, max_displacement_A=g, rmsd_A=row["rmsd_A"], xrd_cosine=x,
                         energy_gap_meV_per_repeat=abs(energies[left] - energies[right]),
                         geometry_pass=g < GEOMETRY_LIMIT, xrd_pass=x > XRD_LIMIT,
                         both_pass=(g < GEOMETRY_LIMIT and x > XRD_LIMIT)))
    save_csv(output / "pair_comparison.csv", rows)
    sensitivity = []
    for tolerance, cosine in ((g, x) for x in (XRD_LIMIT, 0.999) for g in (GEOMETRY_LIMIT, 0.10, 0.15)):
        valid = (distances < tolerance) & (cosines > cosine)
        distance = np.maximum(distances / tolerance, (1 - cosines) / (1 - cosine))
        distance[~valid] = np.maximum(1.0, distance[~valid])
        distance[valid] = np.minimum(np.nextafter(1.0, 0.0), distance[valid])
        clusters = groups(ids, distance, valid)
        sensitivity.append(dict(max_displacement_below_A=tolerance, cosine_above=cosine,
                                geometry_pairs=int(np.triu(distances < tolerance, 1).sum()),
                                xrd_pairs=int(np.triu(cosines > cosine, 1).sum()),
                                joint_pairs=int(np.triu(valid, 1).sum()), cluster_count=len(clusters),
                                groups=" | ".join(" ".join(cluster) for cluster in clusters)))
        if tolerance == GEOMETRY_LIMIT and cosine == XRD_LIMIT:
            strict_clusters = clusters
    save_csv(output / "threshold_sensitivity.csv", sensitivity)
    members = [{"cluster": cluster_id, "id": identifier, "relative_energy_meV_per_repeat": energies[identifier]}
               for cluster_id, cluster in enumerate(strict_clusters, start=1) for identifier in cluster]
    save_csv(output / "clusters.csv", members)
    return sensitivity[0]


def packing_diagnostics(output, results, endpoints):
    summaries, contacts, review = [], [], []
    for endpoint in endpoints:
        identifier = endpoint["id"]
        try:
            summary, bonds = analyze_packing(results / endpoint["final_cif"], identifier)
        except (AssertionError, ValueError):
            review.append((identifier, "Legacy hydrogen-bond and axial-register assumptions require review"))
            continue
        summary["relative_energy_meV_per_repeat"] = endpoint["relative_energy_meV_per_repeat"]
        summaries.append(summary)
        contacts.extend(bonds)
    output.mkdir()
    if summaries:
        save_csv(output / "packing_summary.csv", summaries)
        save_csv(output / "hbond_contacts.csv", contacts)
    write_csv(output / "packing_review.csv", ("id", "reason"), review)
    return len(review)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS, help="GFN2 results directory")
    parser.add_argument("--manifest", type=Path, help="Override the input CSV (default: results/candidates.csv)")
    parser.add_argument("--expected-count", type=int, default=108)
    parser.add_argument("--output", type=Path, default=HERE / "results", help="New output directory")
    parser.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 1))
    args = parser.parse_args()
    if args.expected_count < 2 or args.workers < 1:
        parser.error("expected-count must be at least 2 and workers must be positive")
    results = args.results.resolve()
    manifest = (args.manifest or results / "candidates.csv").resolve()
    output = args.output.resolve()
    if output.exists():
        parser.error(f"Output directory already exists: {output}")
    structures, endpoints, manifest_hash = inputs(results, manifest, args.expected_count)
    print(f"Loaded {len(structures)} verified endpoint CIFs", flush=True)

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".clustering-", dir=output.parent) as scratch:
        staging = Path(scratch) / "results"
        staging.mkdir()
        save_csv(staging / "endpoints.csv", endpoints)
        cosines = simulate_xrd(structures, staging / "xrd")
        print("Simulated powder diffraction for all endpoints", flush=True)
        distances, geom_rows = compare_geometry(structures, args.workers)
        save_csv(staging / "structure_pairs.csv", geom_rows)
        strict = combine(staging, endpoints, geom_rows, distances, cosines)
        review_count = packing_diagnostics(staging / "packing", results, endpoints)
        metadata = dict(candidate_count=len(endpoints), pair_count=len(geom_rows), input_manifest=str(manifest),
                        input_manifest_sha256=manifest_hash, search_stol=SEARCH_STOL,
                        grouping="complete linkage", strict_result=strict, composition=COMPOSITION,
                        cell_A_deg=CELL, repeat_units_per_cell=REPEATS, packing_review_count=review_count,
                        xrd=dict(wavelength_A=LAMBDA, two_theta_deg=(5, 90), spacing_deg=0.01,
                                 fwhm_deg=MAIN_WIDTH, sensitivity_widths_deg=WIDTHS, symprec=0,
                                 comparison="uncentered cosine of Gaussian-broadened powder profiles"),
                        libraries={name: version(name) for name in ("numpy", "scipy", "pymatgen", "pymatgen-core")})
        (staging / "summary.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
        staging.rename(output)
    print(f"Complete: {len(geom_rows)} pairs, {strict['cluster_count']} groups. Results: {output}", flush=True)


if __name__ == "__main__":
    main()
