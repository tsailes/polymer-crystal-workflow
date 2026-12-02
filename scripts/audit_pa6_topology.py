"""Audit the chemical and periodic hydrogen-bond topology of 108 PA6 endpoints.

Reads the exact archived CIF coordinates, infers the PA6 covalent graph, and
checks the existing operational hydrogen-bond criterion. A typed heavy-atom
graph isomorphism is extended to all 152 atoms, including pendant hydrogens.
Integer node gauges and an allowed lattice isometry must preserve every
covalent and hydrogen-bond image shift. This establishes a common periodic
topology, not coordinate equivalence, a measured bond assignment, or a common
energy minimum. No coordinates or frozen sources are changed.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
from importlib.metadata import version
from itertools import combinations
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True

import networkx as nx
import numpy as np
from pymatgen.io.cif import CifParser

from periodic_pe_match import lattice_isometries

ROOT = Path(__file__).resolve().parents[1]
STRICT = ROOT / "analyses/pa6_pe_clustering_20261202"
PACKING = ROOT / "snapshot_pa6/calculations/nylon6_first_round_clustering/results/packing/packing_summary.csv"
sys.path.insert(0, str(ROOT / "snapshot_pa6/scripts"))
import validate_ordered as geom


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def directed_shifts(adjacency):
    return {(i, j): np.asarray(shift, dtype=int)
            for i, neighbors in enumerate(adjacency) for j, shift in neighbors}


def circular_mean(values, period):
    resultant = np.exp(2j * np.pi * np.asarray(values) / period).mean()
    require(abs(resultant) > .9, "Carbonyl positions do not define one repeat register")
    return float(np.angle(resultant) * period / (2 * np.pi))


def chain_diagnostics(symbols, fractional, cell, adjacency, topology, sheets):
    """Derive chain polarity and carbonyl registers without relying on labels."""
    records = []
    sheet_membership = {i: k for k, sheet in enumerate(sheets["components"])
                        for i in sheet["indices"]}
    for chain_index, chain in enumerate(topology["components"]):
        start = next(i for i in chain["indices"] if symbols[i] == "N")
        following = next(j for j, _ in adjacency[start]
                         if symbols[j] == "C" and any(symbols[k] == "O" for k, _ in adjacency[j]))
        previous, current = start, following
        winding = next(shift.copy() for j, shift in adjacency[start] if j == following)
        visited = [start]
        while current != start:
            visited.append(current)
            require(len(visited) <= 56, "Backbone traversal failed to close")
            following, shift = next((j, shift) for j, shift in adjacency[current]
                                    if j != previous and symbols[j] in ("C", "N"))
            winding += shift
            previous, current = current, following
        require(len(visited) == 14 and tuple(winding[:2]) == (0, 0) and abs(winding[2]) == 1,
                "Backbone cycle is not one primitive two-repeat c chain")
        carbonyls = [i for i in chain["indices"] if symbols[i] == "C"
                     and any(symbols[j] == "O" for j, _ in adjacency[i])]
        require(len(carbonyls) == 2, "Expected two carbonyls per chain")
        records.append(dict(chain=chain_index, atom_indices=chain["indices"],
                            polarity_N_to_carbonyl_c=int(winding[2]),
                            sheet=sheet_membership[start],
                            carbonyl_indices=carbonyls,
                            carbonyl_register_fractional=circular_mean(fractional[carbonyls, 2], .5)))
    registers = {"parallel_chains_different_sheets_axial_register_A": [],
                 "antiparallel_chains_same_sheet_axial_register_A": []}
    for first, second in combinations(records, 2):
        parallel = first["polarity_N_to_carbonyl_c"] == second["polarity_N_to_carbonyl_c"]
        same_sheet = first["sheet"] == second["sheet"]
        name = ("parallel_chains_different_sheets_axial_register_A" if parallel and not same_sheet
                else "antiparallel_chains_same_sheet_axial_register_A" if not parallel and same_sheet else None)
        if name:
            difference = first["carbonyl_register_fractional"] - second["carbonyl_register_fractional"]
            registers[name].append(abs((difference + .25) % .5 - .25) * float(np.linalg.norm(cell[2])))
    for name, values in registers.items():
        require(len(values) == 2 and np.ptp(values) < 1e-7, f"Ambiguous chain register: {name}")
    return records, {name: float(np.mean(values)) for name, values in registers.items()}


def build_endpoint(row, expected_hash):
    path = (ROOT / row["final_cif"]).resolve()
    require(path.is_relative_to(ROOT), "Source CIF path escapes repository")
    require(digest(path) == row["final_sha256"] == expected_hash, f"CIF hash mismatch: {row['id']}")
    structure, = CifParser(path, frac_tolerance=0).parse_structures(primitive=False, on_error="raise")
    symbols = np.asarray([str(element) for element in structure.species])
    fractional, cell = structure.frac_coords, structure.lattice.matrix
    edges, adjacency, errors, _ = geom.infer_graph(symbols, fractional, cell)
    chemistry = geom.check_chemistry(symbols, adjacency)
    topology, membership = geom.periodic_components(adjacency)
    hydrogen = geom.hydrogen_bonds(symbols, fractional, cell, adjacency, membership)
    sheets = geom.hydrogen_bond_sheet_topology(adjacency, hydrogen)
    require(len(symbols) == 152 and len(edges) == 152 and not errors and chemistry["passed"],
            f"PA6 chemistry mismatch: {row['id']}")
    require(topology["passed"], f"Covalent chain topology mismatch: {row['id']}")
    require(len(hydrogen["bonds"]) == 8 and hydrogen["complete_donor_acceptor_coverage"] and sheets["passed"],
            f"Hydrogen-bond topology mismatch: {row['id']}")
    graph = nx.DiGraph()
    for i in np.flatnonzero(symbols != "H"):
        graph.add_node(int(i), element=str(symbols[i]))
    for edge in edges:
        i, j = edge["i"], edge["j"]
        shift = np.asarray(edge["shift"], dtype=int)
        if symbols[i] != "H" and symbols[j] != "H":
            graph.add_edge(i, j, kind="covalent", shift=shift)
            graph.add_edge(j, i, kind="covalent", shift=-shift)
    for bond in hydrogen["bonds"]:
        n, h, o = (bond[key] for key in ("N", "H", "O"))
        nh = next(shift for j, shift in adjacency[n] if j == h)
        shift = nh + np.asarray(bond["oxygen_image_from_H"], dtype=int)
        graph.add_edge(n, o, kind="hbond", shift=shift)
        graph.add_edge(o, n, kind="hbond_reverse", shift=-shift)
    chains, registers = chain_diagnostics(symbols, fractional, cell, adjacency, topology, sheets)
    polarities = [chain["polarity_N_to_carbonyl_c"] for chain in chains]
    polarity_pairs = sorted({(polarities[b["donor_chain"]], polarities[b["acceptor_chain"]])
                             for b in hydrogen["bonds"]})
    report = dict(id=row["id"], cif=row["final_cif"], cif_sha256=digest(path),
                  chemistry_passed=chemistry["passed"], covalent_edge_count=len(edges),
                  primitive_c_chains_passed=topology["passed"], chains=chains,
                  hbond_count=len(hydrogen["bonds"]), covered_donors=hydrogen["covered_donor_count"],
                  covered_acceptors=hydrogen["covered_acceptor_count"], hbond_polarity_pairs=polarity_pairs,
                  two_periodic_ac_sheets_passed=sheets["passed"], sheet_components=sheets["components"],
                  axial_registers_A=registers,
                  hydrogen_bond_geometry={key: dict(min=min(b[key] for b in hydrogen["bonds"]),
                                                    max=max(b[key] for b in hydrogen["bonds"]))
                                         for key in ("N_O_A", "H_O_A", "N_H_O_deg")})
    data = dict(structure=structure, symbols=symbols, adjacency=adjacency, hydrogen=hydrogen,
                graph=graph, covalent_shifts=directed_shifts(adjacency))
    return data, report


def full_witness(first, reference, heavy_mapping, heavy_potential, operation):
    """Extend pendant H atoms and verify every full-graph integer edge shift."""
    mapping = dict(heavy_mapping)
    potential = {i: value.copy() for i, value in heavy_potential.items()}
    for i in sorted(heavy_mapping):
        source_h = sorted(j for j, _ in first["adjacency"][i] if first["symbols"][j] == "H")
        target_h = sorted(j for j, _ in reference["adjacency"][mapping[i]] if reference["symbols"][j] == "H")
        require(len(source_h) == len(target_h), "Inconsistent pendant hydrogen valence")
        for h, target in zip(source_h, target_h):
            mapping[h] = target
            potential[h] = (potential[i] + reference["covalent_shifts"][(mapping[i], target)]
                            - first["covalent_shifts"][(i, h)] @ operation)
    require(len(mapping) == len(set(mapping.values())) == 152, "Full mapping is not bijective")
    for i, target in mapping.items():
        require(first["symbols"][i] == reference["symbols"][target], "Mapping changes species")
    for (i, j), shift in first["covalent_shifts"].items():
        expected = shift @ operation + potential[j] - potential[i]
        require(np.array_equal(reference["covalent_shifts"].get((mapping[i], mapping[j])), expected),
                "Full covalent edge image mismatch")
    reference_hb = {(b["N"], b["H"], b["O"]): np.asarray(b["oxygen_image_from_H"], dtype=int)
                    for b in reference["hydrogen"]["bonds"]}
    for bond in first["hydrogen"]["bonds"]:
        n, h, o = (bond[key] for key in ("N", "H", "O"))
        expected = np.asarray(bond["oxygen_image_from_H"], dtype=int) @ operation + potential[o] - potential[h]
        require(np.array_equal(reference_hb.get((mapping[n], mapping[h], mapping[o])), expected),
                "Full hydrogen-bond edge image mismatch")
    return dict(atom_mapping=[mapping[i] for i in range(152)],
                integer_node_gauge=[potential[i].tolist() for i in range(152)],
                verified_covalent_edges=152, verified_hydrogen_bonds=8)


def periodic_isomorphism(first, reference, operations):
    graph, target_graph = first["graph"], reference["graph"]
    matcher = nx.algorithms.isomorphism.DiGraphMatcher(
        graph, target_graph,
        node_match=lambda a, b: a["element"] == b["element"],
        edge_match=lambda a, b: a["kind"] == b["kind"])
    tries = 0
    for mapping in matcher.isomorphisms_iter():
        for operation in operations:
            tries += 1
            potential, valid = {}, True
            for start in graph.nodes:
                if start in potential:
                    continue
                potential[start] = np.zeros(3, dtype=int)
                queue = [start]
                for i in queue:
                    for j in graph.neighbors(i):
                        difference = (target_graph[mapping[i]][mapping[j]]["shift"]
                                      - graph[i][j]["shift"] @ operation)
                        implied = potential[i] + difference
                        if j in potential:
                            if not np.array_equal(potential[j], implied):
                                valid = False
                                break
                        else:
                            potential[j] = implied
                            queue.append(j)
                    if not valid:
                        break
                if not valid:
                    break
            if valid:
                return dict(passed=True, attempted_mapping_isometry_pairs=tries,
                            fractional_isometry_matrix=operation.tolist(),
                            **full_witness(first, reference, mapping, potential, operation))
    return dict(passed=False, attempted_mapping_isometry_pairs=tries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "work/pa6_topology_audit",
                        help="Directory receiving only topology_audit.json")
    args = parser.parse_args()
    output = args.output.resolve()
    forbidden = (ROOT / "snapshot", ROOT / "snapshot_pa6", STRICT,
                 ROOT / "analyses/pa6_relaxed_clustering_20261202")
    if any(output.is_relative_to(path) for path in forbidden):
        parser.error("Output must be outside frozen snapshots and previous analyses")
    destination = output / "topology_audit.json"
    if destination.exists():
        parser.error("topology_audit.json already exists; choose a new output directory")
    endpoints = read_csv(STRICT / "endpoints.csv")
    require(len(endpoints) == 108 and len({r["id"] for r in endpoints}) == 108, "Expected 108 distinct endpoints")
    manifest = {record["path"]: record["sha256"]
                for record in json.loads((STRICT / "input_manifest.json").read_text())}
    archived_packing = {row["id"]: row for row in read_csv(PACKING)}
    reference_id = "2306"
    require(endpoints[0]["id"] == reference_id, "Expected 2306 as the energy-ordered reference")
    reports, reference, operations = [], None, None
    for number, row in enumerate(endpoints, 1):
        data, report = build_endpoint(row, manifest[row["final_cif"]])
        if reference is None:
            reference = data
            operations = lattice_isometries(data["structure"].lattice)
        require(np.allclose(data["structure"].lattice.matrix, reference["structure"].lattice.matrix,
                            rtol=0, atol=1e-12), "Endpoint lattice differs from reference")
        report["periodic_graph_isomorphism_to_reference"] = periodic_isomorphism(data, reference, operations)
        report["maximum_register_difference_from_archived_packing_A"] = max(
            abs(value - float(archived_packing[row["id"]][name]))
            for name, value in report["axial_registers_A"].items())
        require(report["maximum_register_difference_from_archived_packing_A"] < 1e-10,
                f"Register recomputation differs from archive: {row['id']}")
        reports.append(report)
        if number % 20 == 0 or number == len(endpoints):
            print(json.dumps(dict(completed=number, total=len(endpoints))), flush=True)
    source_paths = {Path(__file__).resolve(), ROOT / "scripts/periodic_pe_match.py",
                    ROOT / "snapshot_pa6/scripts/validate_ordered.py", STRICT / "endpoints.csv",
                    STRICT / "input_manifest.json", PACKING}
    source_paths.update(ROOT / row["final_cif"] for row in endpoints)
    summary = dict(endpoint_count=len(reports), all_pa6_covalent_graphs_passed=True,
                   all_four_primitive_c_chains=True, all_eight_hydrogen_bonds_with_full_coverage=True,
                   all_two_periodic_ac_sheets=True,
                   all_periodic_graphs_isomorphic_to_reference=all(r["periodic_graph_isomorphism_to_reference"]["passed"] for r in reports),
                   chain_polarity_signatures=sorted({tuple(sorted(c["polarity_N_to_carbonyl_c"] for c in r["chains"])) for r in reports}),
                   hbond_polarity_signatures=sorted({tuple(r["hbond_polarity_pairs"]) for r in reports}),
                   hydrogen_bond_geometry_ranges={key: [min(r["hydrogen_bond_geometry"][key]["min"] for r in reports),
                                                         max(r["hydrogen_bond_geometry"][key]["max"] for r in reports)]
                                                  for key in ("N_O_A", "H_O_A", "N_H_O_deg")},
                   axial_register_ranges_A={name: [min(r["axial_registers_A"][name] for r in reports),
                                                   max(r["axial_registers_A"][name] for r in reports)]
                                            for name in reports[0]["axial_registers_A"]},
                   maximum_register_difference_from_archive_A=max(r["maximum_register_difference_from_archived_packing_A"] for r in reports))
    provenance = dict(reference_id=reference_id,
                      coordinate_reading="CifParser(frac_tolerance=0), primitive=False",
                      covalent_graph_rule=geom.BOND_LIMITS,
                      hydrogen_bond_rule=dict(max_N_O_A=3.5, max_H_O_A=2.6, min_N_H_O_deg=120),
                      hydrogen_bond_rule_role="Operational geometric contact definition, not measured bond evidence",
                      graph_matching="Element- and edge-type-preserving directed heavy-atom graph isomorphism, extended to pendant H atoms; exact integer edge-voltage consistency under one allowed lattice isometry",
                      gauge_convention="shift_reference[map(i),map(j)] = shift_source[i,j] @ M + gauge[j] - gauge[i]",
                      mapping_scope="Topological witness only; the graph map and per-sheet gauge do not assert a global coordinate fit",
                      polarity_definition="Sign of primitive c winding when following N -> carbonyl C along the backbone",
                      register_definition="Circular carbonyl-centre difference along c, modulo one chemical-repeat length c/2; absolute smallest separation",
                      lattice_isometries=[matrix.tolist() for matrix in operations],
                      libraries={name: version(name) for name in ("numpy", "scipy", "networkx", "pymatgen", "pymatgen-core")},
                      sources=[dict(path=path.relative_to(ROOT).as_posix(), sha256=digest(path)) for path in sorted(source_paths)],
                      limitations=["One topology family can include geometrically different chain packing and backbone conformations.",
                                   "Geometric grouping requires additional coordinate or packing thresholds; topology alone does not define small groups.",
                                   "The graph audit does not establish shared energy minima or barriers."])
    output.mkdir(parents=True, exist_ok=True)
    # Keep the 108 full mapping witnesses compact, one candidate per line,
    # while retaining readable provenance and summary sections.
    header = json.dumps(dict(provenance=provenance, summary=summary), ensure_ascii=False,
                        indent=2, allow_nan=False).rstrip()
    candidates_json = ",\n".join(json.dumps(report, ensure_ascii=False, separators=(",", ":"),
                                           allow_nan=False) for report in reports)
    destination.write_text(header[:-1] + ',\n"candidates": [\n' + candidates_json + "\n]}\n",
                           encoding="utf-8")
    print(json.dumps(dict(output=str(destination), summary=summary), indent=2), flush=True)


if __name__ == "__main__":
    main()
