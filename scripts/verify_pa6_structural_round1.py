"""Independently verify the topology-first PA6 round-1 clustering.

This verifier does not import the production matcher or clustering script.
It reconstructs the supplied periodic maps from raw CIF coordinates, rebuilds
both mapped chemical graphs geometrically, and checks every within-group pair.
It also independently recomputes the descriptor prescreen and carbonyl chain
registers. Detailed intragroup bond and backbone-torsion changes are diagnostic
observations, not extra clustering criteria.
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
import sys

sys.dont_write_bytecode = True
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from pymatgen.io.cif import CifParser
from scipy.cluster.hierarchy import fcluster, linkage

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "snapshot_pa6/scripts"))
import validate_ordered as geom

STRICT = ROOT / "analyses/pa6_pe_clustering_20261202"
DEFAULT = ROOT / "analyses/pa6_structural_round1_20261202"
RMS_LIMIT, MAX_LIMIT = .10, .20
REGISTER_FIELDS = ("parallel_chains_different_sheets_axial_register_A",
                   "antiparallel_chains_same_sheet_axial_register_A")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def load_json(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as stream:
            return json.load(stream)
    return json.loads(path.read_text(encoding="utf-8"))


def key(a, b):
    return tuple(sorted((a, b)))


def truth(value):
    require(value in ("True", "False"), f"Invalid Boolean cell: {value!r}")
    return value == "True"


def close(actual, expected, message, tolerance=3e-12):
    require(abs(float(actual) - float(expected)) <= tolerance, message)


def geometry(symbols, fractional, cell):
    edges, graph, errors, pairs = geom.infer_graph(symbols, fractional, cell)
    chemistry = geom.check_chemistry(symbols, graph)
    chains, membership = geom.periodic_components(graph)
    hb = geom.hydrogen_bonds(symbols, fractional, cell, graph, membership)
    sheets = geom.hydrogen_bond_sheet_topology(graph, hb)
    require(not errors and chemistry["passed"] and chains["passed"], "Invalid PA6 covalent graph")
    require(len(edges) == 152 and len(hb["bonds"]) == 8 and hb["complete_donor_acceptor_coverage"]
            and sheets["passed"], "Periodic covalent, hydrogen-bond or sheet topology changed")
    covalent = {geom.canonical_edge(e["i"], e["j"], e["shift"]): e["distance_A"] for e in edges}
    contacts = {(b["N"], b["H"], b["O"], *b["oxygen_image_from_H"]): b for b in hb["bonds"]}
    return dict(edges=covalent, contacts=contacts, graph=graph, chains=chains,
                sheets=sheets, pairs=pairs, chemistry=chemistry, hb=hb)


def circle(values, period):
    mean = np.mean(np.exp(2j * np.pi * np.asarray(values) / period))
    require(abs(mean) > .9, "Carbonyl positions do not define one axial register")
    return float(np.angle(mean) * period / (2 * np.pi))


def register_metrics(symbols, frac, cell, data):
    """Find carbonyls from connectivity, independent of CIF atom-role labels."""
    graph = data["graph"]
    sheet_index = {atom: sheet for sheet, component in enumerate(data["sheets"]["components"])
                   for atom in component["indices"]}
    chains = []
    for chain in data["chains"]["components"]:
        carbonyls = [i for i in chain["indices"] if symbols[i] == "C"
                     and any(symbols[j] == "O" for j, _ in graph[i])]
        require(len(carbonyls) == 2, "Expected two carbonyl carbons per chain")
        poles = []
        for carbon in carbonyls:
            neighbors = [(j, shift) for j, shift in graph[carbon] if symbols[j] == "N"]
            require(len(neighbors) == 1, "Carbonyl carbon lacks its amide nitrogen")
            nitrogen, image = neighbors[0]
            poles.append(int(np.sign((frac[nitrogen] + image - frac[carbon])[2])))
        require(poles[0] == poles[1] != 0, "Chain amide polarity is inconsistent")
        require(len({sheet_index[i] for i in chain["indices"]}) == 1, "A chain spans distinct sheets")
        chains.append((poles[0], sheet_index[carbonyls[0]], circle(frac[carbonyls, 2], .5)))
    values = {field: [] for field in REGISTER_FIELDS}
    for (p1, s1, z1), (p2, s2, z2) in combinations(chains, 2):
        field = REGISTER_FIELDS[0] if p1 == p2 and s1 != s2 else (
            REGISTER_FIELDS[1] if p1 != p2 and s1 == s2 else None)
        if field:
            values[field].append(abs((z1 - z2 + .25) % .5 - .25) * np.linalg.norm(cell[2]))
    for samples in values.values():
        require(len(samples) == 2 and np.ptp(samples) < 1e-7, "Symmetry-related chain registers differ")
    return {field: float(np.mean(samples)) for field, samples in values.items()}


def torsion(points):
    p0, p1, p2, p3 = points
    b0, b1, b2 = -(p1 - p0), p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    v = v / np.linalg.norm(v)
    z = b2 - np.dot(b2, b1) * b1
    z = z / np.linalg.norm(z)
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), z), np.dot(v, z))))


def inspect_mapping(job):
    """Re-infer graphs from mapped coordinates instead of remapping edges."""
    witness, source1, source2, detailed = job
    w = witness["mapping"]
    cell = np.asarray(source1["cell"])
    species = np.asarray(source1["species"])
    species2 = np.asarray(source2["species"])
    matrix = np.asarray(w["fractional_isometry_matrix"])
    mapping = np.asarray(w["atom_mapping"])
    images = np.asarray(w["periodic_image_shifts"])
    shift = np.asarray(w["origin_shift_fractional"])
    require(matrix.shape == (3, 3) and np.array_equal(matrix, np.rint(matrix)), "Noninteger lattice map")
    require(abs(round(float(np.linalg.det(matrix)))) == 1, "Nonunimodular lattice map")
    metric = cell @ cell.T
    require(np.allclose(matrix @ metric @ matrix.T, metric, atol=1e-9, rtol=1e-10), "Map distorts lattice")
    require(mapping.shape == (152,) and sorted(mapping.tolist()) == list(range(152)), "Map is not bijective")
    require(np.array_equal(species, species2[mapping]), "Map changes atomic elements")
    require(images.shape == (152, 3) and np.array_equal(images, np.rint(images)), "Noninteger periodic image")
    require(shift.shape == (3,) and np.isfinite(shift).all(), "Invalid origin shift")
    require(np.allclose(cell, source2["cell"], atol=1e-12, rtol=0), "Paired cell differs")
    f1 = np.asarray(source1["frac"]) @ matrix + shift
    f2 = np.asarray(source2["frac"])[mapping] + images
    delta = (f1 - f2) @ cell
    distances = np.linalg.norm(delta, axis=1)
    rms, maximum = float(np.sqrt(np.mean(distances ** 2))), float(distances.max())
    close(rms, w["rms_A"], "RMS witness reconstruction mismatch")
    close(maximum, w["max_A"], "Maximum witness reconstruction mismatch")
    require(rms <= RMS_LIMIT + 3e-12 and maximum <= MAX_LIMIT + 3e-12, "Witness violates geometric bounds")
    singular_min = float(np.linalg.svd(cell, compute_uv=False).min())
    # Every other image differs by a nonzero integer n. Its Cartesian length
    # is at least sigma_min*||n|| - ||delta|| >= sigma_min - ||delta||.
    require(2 * maximum < singular_min, "Cannot certify the supplied image is uniquely shortest")
    one, two = (geometry(species, frac, cell) for frac in (f1, f2))
    require(set(one["edges"]) == set(two["edges"]), "Mapped covalent edge/image graph differs")
    require(set(one["contacts"]) == set(two["contacts"]), "Mapped directed N-H...O image graph differs")
    require(witness["covalent_graph_same"] and witness["hbond_graph_same"], "Saved topology flag differs")
    heavy = distances[species != "H"]
    result = dict(id1=min(witness["moving_id"], witness["reference_id"]),
                  id2=max(witness["moving_id"], witness["reference_id"]),
                  rms_A=rms, max_A=maximum, heavy_rms_A=float(np.sqrt(np.mean(heavy ** 2))),
                  heavy_max_A=float(heavy.max()), covalent_graph_exact=True, directed_hbond_graph_exact=True,
                  unique_shortest_image_certificate_A=singular_min - 2 * maximum,
                  reconstruction_max_absolute_error_A=max(abs(rms - w["rms_A"]), abs(maximum - w["max_A"])))
    if detailed:
        changes = []
        graph = one["graph"]
        for i in range(len(species)):
            if species[i] not in ("C", "N"):
                continue
            for j, sij in graph[i]:
                if j <= i or species[j] not in ("C", "N"):
                    continue
                left = [(a, sh) for a, sh in graph[i] if a != j and species[a] in ("C", "N")]
                right = [(b, sh) for b, sh in graph[j] if b != i and species[b] in ("C", "N")]
                require(len(left) == len(right) == 1, "Ambiguous PA6 backbone dihedral")
                a, sia = left[0]
                b, sjb = right[0]
                angles = [torsion(np.array([frac[a] + sia, frac[i], frac[j] + sij,
                                            frac[b] + sij + sjb]) @ cell) for frac in (f1, f2)]
                changes.append(abs((angles[0] - angles[1] + 180) % 360 - 180))
        require(len(changes) == 56, "Backbone dihedral coverage changed")
        result.update(backbone_torsion_count=len(changes),
                      maximum_backbone_torsion_change_deg=max(changes),
                      rms_backbone_torsion_change_deg=float(np.sqrt(np.mean(np.asarray(changes) ** 2))),
                      maximum_bond_length_change_A=max(abs(one["edges"][k] - two["edges"][k]) for k in one["edges"]))
        for metric in ("N_O_A", "H_O_A", "N_H_O_deg"):
            result[f"maximum_{metric}_change"] = max(abs(one["contacts"][k][metric] - two["contacts"][k][metric])
                                                       for k in one["contacts"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis", type=Path, default=DEFAULT)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    analysis = args.analysis.resolve()
    destination = args.output.resolve() if args.output else analysis / "validation.json"
    require(args.workers >= 1, "Workers must be positive")
    require(not any(destination.is_relative_to(ROOT / name) for name in ("snapshot", "snapshot_pa6")),
            "Cannot write into frozen inputs")
    protocol = load_json(analysis / "protocol.json")
    require(protocol["rms_limit_A"] == RMS_LIMIT and protocol["maximum_displacement_limit_A"] == MAX_LIMIT
            and protocol["energy_gate"] is None, "Unexpected round-1 protocol")
    provenance = load_json(analysis / "provenance.json")
    for record in provenance["direct_inputs"] + provenance["endpoint_inputs"]:
        path = ROOT / record["path"]
        require(path.stat().st_size == record["size_bytes"] and sha(path) == record["sha256"],
                f"Source checksum differs: {record['path']}")
    rows = read_csv(analysis / "endpoints.csv")
    original = {r["id"]: r for r in read_csv(STRICT / "endpoints.csv")}
    endpoints = {row["id"]: row for row in rows}
    require(len(rows) == len(endpoints) == 108 and set(endpoints) == set(original), "Endpoint coverage differs")
    ids = sorted(endpoints)
    source_manifest = {r["path"]: r["sha256"] for r in load_json(STRICT / "input_manifest.json")}
    energy_sources = []
    saved_topology = load_json(analysis / "endpoint_topologies.json.gz")
    archived_packing_path = ROOT / "snapshot_pa6/calculations/nylon6_first_round_clustering/results/packing/packing_summary.csv"
    archived_packing = {r["id"]: r for r in read_csv(archived_packing_path)}
    source, descriptors, registers = {}, {}, {}
    register_error = 0.
    for identifier in ids:
        row = endpoints[identifier]
        for field in ("final_cif", "final_sha256"):
            require(row[field] == original[identifier][field], f"Endpoint selection changed: {identifier}")
        close(row["energy_eV_cell"], original[identifier]["energy_eV_cell"], "Archived energy changed")
        energy_path = (ROOT / "snapshot_pa6/calculations/nylon6_external_108_gfn2/results/verification"
                       / f"nylon6_{identifier}/initial/A/attempt_001/point.json")
        require(sha(energy_path) == source_manifest[energy_path.relative_to(ROOT).as_posix()],
                "Raw A-grade energy source checksum differs")
        close(row["energy_eV_cell"], load_json(energy_path)["energy_eV_cell"], "Representative ranking energy differs from raw A-grade point")
        energy_sources.append(energy_path)
        path = ROOT / row["final_cif"]
        require(sha(path) == row["final_sha256"], f"Final CIF checksum differs: {identifier}")
        structure, = CifParser(path, frac_tolerance=0).parse_structures(primitive=False, on_error="raise")
        require(structure.composition.get_el_amt_dict() == {"C": 48, "H": 88, "N": 8, "O": 8}, "Composition differs")
        require(np.allclose(structure.lattice.parameters, (9.43, 7.62, 17.46, 90, 90, 67), atol=1e-8, rtol=0), "Cell differs")
        symbols = np.asarray([str(s) for s in structure.species])
        frac, cell = structure.frac_coords, structure.lattice.matrix
        source[identifier] = dict(frac=frac, cell=cell, species=symbols)
        data = geometry(symbols, frac, cell)
        stored = saved_topology[identifier]
        require(set(data["edges"]) == {geom.canonical_edge(e["i"], e["j"], e["shift"]) for e in stored["edges"]},
                "Saved endpoint covalent graph differs")
        require(set(data["contacts"]) == {(b["N"], b["H"], b["O"], *b["oxygen_image_from_H"]) for b in stored["hbonds"]},
                "Saved endpoint hydrogen-bond graph differs")
        ia, ja, distances = data["pairs"]
        blocks = {}
        for i, j, distance in zip(ia, ja, distances, strict=True):
            blocks.setdefault(tuple(sorted((str(symbols[i]), str(symbols[j])))), []).append(distance)
        descriptors[identifier] = np.concatenate([np.sort(blocks[k]) for k in sorted(blocks)])
        registers[identifier] = register_metrics(symbols, frac, cell, data)
        for field in REGISTER_FIELDS:
            error = abs(registers[identifier][field] - float(archived_packing[identifier][field]))
            register_error = max(register_error, error)
            require(error < 1e-10, "Independently reconstructed chain register differs from archive")
    print("Verified 108 raw-CIF hashes, periodic topologies and independently derived chain registers", flush=True)

    pairs_list = read_csv(analysis / "pair_comparison.csv")
    pairs = {(row["id1"], row["id2"]): row for row in pairs_list}
    require(len(pairs_list) == len(pairs) == 5778 and set(pairs) == set(combinations(ids, 2)), "Pair coverage differs")
    descriptor_error, fresh_count = 0., 0
    passing = set()
    for (a, b), row in pairs.items():
        bound = float(np.max(np.abs(descriptors[a] - descriptors[b])))
        error = abs(bound - float(row["pair_distance_difference_max_A"]))
        descriptor_error = max(descriptor_error, error)
        require(error < 3e-12, "Independently recomputed descriptor differs")
        eligible = bound <= 2 * MAX_LIMIT + 1e-8
        require(eligible == truth(row["fresh_matching"]), "Descriptor prescreen omitted or included a wrong pair")
        fresh_count += eligible
        close(row["energy_gap_meV_per_repeat"],
              abs(float(endpoints[a]["energy_eV_cell"]) - float(endpoints[b]["energy_eV_cell"])) * 1000 / 8,
              "Energy difference differs", tolerance=1e-8)
        if eligible:
            require(int(row["anchor_isometry_starts"]) == 192, "Incomplete matching start inventory")
        else:
            require(not truth(row["geometry_pass"]), "Descriptor-rejected pair reports a geometry pass")
        if truth(row["pair_pass"]):
            require(eligible and truth(row["geometry_pass"]) and truth(row["covalent_graph_same"])
                    and truth(row["hbond_graph_same"]), "A passing pair lacks a required condition")
            passing.add((a, b))
        else:
            require(float(row["normalized_distance"]) == 2., "Rejected pair has an admissible linkage distance")
    witnesses = load_json(analysis / "matching_witnesses.json.gz")
    witness_by_pair = {key(w["moving_id"], w["reference_id"]): w for w in witnesses}
    require(len(witnesses) == len(witness_by_pair) and set(witness_by_pair) == passing, "Passing witness coverage differs")
    groups = load_json(analysis / "groups.json")
    flat = [identifier for members in groups.values() for identifier in members]
    require(len(flat) == len(set(flat)) == 108 and set(flat) == set(ids), "Group membership does not partition all endpoints")
    internal_group = {key(a, b): group for group, members in groups.items() for a, b in combinations(members, 2)}
    require(set(internal_group) <= passing, "A group contains a nonpassing pair")
    energy_order = lambda i: (float(endpoints[i]["energy_eV_cell"]), i)
    require(all(group == sorted(group, key=energy_order) for group in groups.values()), "Representative is not minimum energy")
    jobs = [(w, source[w["moving_id"]], source[w["reference_id"]], pair in internal_group)
            for pair, w in sorted(witness_by_pair.items())]
    measured = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for number, result in enumerate(pool.map(inspect_mapping, jobs, chunksize=1), start=1):
            pair = result["id1"], result["id2"]
            measured[pair] = result
            row = pairs[pair]
            for field in ("rms_A", "max_A", "heavy_rms_A", "heavy_max_A"):
                close(row[field], result[field], f"Pair table metric differs: {pair} / {field}")
            close(row["normalized_distance"], max(result["rms_A"] / RMS_LIMIT, result["max_A"] / MAX_LIMIT),
                  "Normalized distance differs", tolerance=3e-11)
            if number % 50 == 0 or number == len(jobs):
                print(f"Reconstructed geometry and both periodic graphs: {number}/{len(jobs)} passing pairs", flush=True)
    # Re-run the agglomeration from measured distances, not saved group labels.
    distances = [max(measured[p]["rms_A"] / RMS_LIMIT, measured[p]["max_A"] / MAX_LIMIT)
                 if p in measured else 2. for p in combinations(ids, 2)]
    labels = fcluster(linkage(np.asarray(distances), method="complete"), 1., criterion="distance")
    rebuilt = {}
    for identifier, label in zip(ids, labels, strict=True):
        rebuilt.setdefault(int(label), []).append(identifier)
    rebuilt_groups = sorted((sorted(g, key=energy_order) for g in rebuilt.values()), key=lambda g: energy_order(g[0]))
    require(rebuilt_groups == list(groups.values()), "Independent complete-link groups differ")
    cluster_rows = {r["group_id"]: r for r in read_csv(analysis / "clusters.csv")}
    member_rows = read_csv(analysis / "members.csv")
    representative_rows = read_csv(analysis / "representatives.csv")
    require(len(member_rows) == 108 and {r["id"] for r in member_rows} == set(ids), "Member table coverage differs")
    require(len(representative_rows) == len(groups), "Representative table coverage differs")
    maximum_energy_span = 0.
    for group_id, members in groups.items():
        cluster = cluster_rows[group_id]
        require(cluster["members"].split(";") == members and int(cluster["member_count"]) == len(members)
                and cluster["representative_id"] == members[0], "Cluster table differs")
        metrics = [measured[key(a, b)] for a, b in combinations(members, 2)]
        require(int(cluster["intragroup_pair_count"]) == len(metrics), "Cluster pair count differs")
        for field, table_field in (("rms_A", "max_pair_rms_A"), ("max_A", "max_pair_displacement_A"),
                                   ("heavy_rms_A", "max_pair_heavy_rms_A"), ("heavy_max_A", "max_pair_heavy_displacement_A")):
            close(max((row[field] for row in metrics), default=0.), cluster[table_field], "Cluster diameter differs")
        span = (max(float(endpoints[i]["energy_eV_cell"]) for i in members)
                - min(float(endpoints[i]["energy_eV_cell"]) for i in members)) * 1000 / 8
        close(span, cluster["energy_span_meV_per_repeat"], "Cluster energy span differs", tolerance=1e-7)
        maximum_energy_span = max(maximum_energy_span, span)
    for row in member_rows:
        require(row["id"] in groups[row["group_id"]] and row["representative_id"] == groups[row["group_id"]][0],
                "Member table assignment differs")
        require(truth(row["is_representative"]) == (row["id"] == row["representative_id"]), "Representative flag differs")
        require(row["final_cif"] == endpoints[row["id"]]["final_cif"]
                and row["final_sha256"] == endpoints[row["id"]]["final_sha256"], "Member source differs")
    for row in representative_rows:
        identifier = groups[row["group_id"]][0]
        require(row["id"] == identifier and row["source_cif"] == endpoints[identifier]["final_cif"], "Representative source differs")
        require(sha(analysis / row["representative_cif"]) == row["sha256"] == endpoints[identifier]["final_sha256"],
                "Representative CIF is not a byte-identical original")
    detailed = []
    for pair, group_id in sorted(internal_group.items()):
        row = dict(group_id=group_id, **measured[pair])
        for field in REGISTER_FIELDS:
            row[f"difference_{field}"] = abs(registers[pair[0]][field] - registers[pair[1]][field])
        detailed.append(row)
    fields = ("rms_A", "max_A", "heavy_rms_A", "heavy_max_A", "maximum_bond_length_change_A",
              "maximum_backbone_torsion_change_deg", "maximum_N_O_A_change", "maximum_H_O_A_change",
              "maximum_N_H_O_deg_change", *(f"difference_{field}" for field in REGISTER_FIELDS))
    maxima = {}
    for field in fields:
        row = max(detailed, key=lambda r: r[field])
        maxima[field] = dict(value=row[field], pair=[row["id1"], row["id2"]], group_id=row["group_id"])
    summary = load_json(analysis / "summary.json")
    counts = dict(candidate_count=108, total_pair_count=5778, freshly_matched_pair_count=fresh_count,
                  passing_pair_count=len(passing), group_count=len(groups), total_intragroup_pairs=len(detailed),
                  singleton_count=sum(len(g) == 1 for g in groups.values()),
                  multi_member_group_count=sum(len(g) > 1 for g in groups.values()))
    for field, value in counts.items():
        require(summary[field] == value, f"Summary count differs: {field}")
    files = [analysis / name for name in ("protocol.json", "provenance.json", "endpoints.csv", "pair_comparison.csv",
             "matching_witnesses.json.gz", "endpoint_topologies.json.gz", "groups.json", "clusters.csv", "members.csv",
             "representatives.csv", "summary.json")]
    files.extend([Path(__file__), ROOT / "snapshot_pa6/scripts/validate_ordered.py", archived_packing_path])
    files.extend(energy_sources)
    result = dict(status="passed", verifier="scripts/verify_pa6_structural_round1.py",
                  independence="No production matcher or clustering-script imports; raw-coordinate graph inference for both mapped structures, independent descriptor and carbonyl-register calculations",
                  **counts, all_passing_maps_geometry_and_graphs_verified=True,
                  all_internal_pairs_detailed_geometry_verified=True, complete_link_membership_reproduced=True,
                  all_representatives_are_lowest_energy_and_byte_identical=True,
                  raw_A_grade_energy_sources_verified=len(energy_sources),
                  group_size_distribution=dict(sorted(Counter(map(len, groups.values())).items())),
                  maximum_group_energy_span_meV_per_repeat=maximum_energy_span,
                  maximum_descriptor_reconstruction_error_A=descriptor_error,
                  maximum_register_reconstruction_error_A=register_error,
                  maximum_witness_reconstruction_error_A=max(r["reconstruction_max_absolute_error_A"] for r in measured.values()),
                  periodic_image_certificate="For every mapped atom, any alternate nonzero integer image has length >= sigma_min(cell)-||residual|| > ||residual||",
                  minimum_shortest_image_certificate_margin_A=min(r["unique_shortest_image_certificate_A"] for r in measured.values()),
                  endpoint_register_ranges_A={f: [min(r[f] for r in registers.values()), max(r[f] for r in registers.values())]
                                              for f in REGISTER_FIELDS},
                  intragroup_maxima=maxima,
                  diagnostic_role="Bond, torsion, hydrogen-bond-length/angle and register changes are observed validations, not additional membership thresholds",
                  libraries={name: version(name) for name in ("numpy", "scipy", "pymatgen", "pymatgen-core")},
                  checked_files=[dict(path=p.relative_to(ROOT).as_posix(), sha256=sha(p)) for p in files],
                  intragroup_pair_diagnostics=detailed)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(dict(status=result["status"], **counts, intragroup_maxima=maxima), indent=2), flush=True)


if __name__ == "__main__":
    main()
