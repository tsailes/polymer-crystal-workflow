"""Scientific invariants for the nonorthogonal extension of PE matching."""

import hashlib
import json
import shlex
import sys
import unittest
from pathlib import Path

import numpy as np
from pymatgen.core import Lattice, Structure

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from periodic_pe_match import assignment, compare, lattice_isometries, select_feasible_mapping


class PeriodicPEMatchTests(unittest.TestCase):
    def setUp(self):
        self.lattice = Lattice.from_parameters(9.43, 7.62, 17.46, 90, 90, 67)
        self.first = Structure(
            self.lattice, ["C", "C", "H", "H", "N", "O"],
            [[.11, .23, .37], [.28, .52, .73], [.41, .17, .09],
             [.83, .62, .43], [.67, .31, .79], [.19, .88, .61]],
        )

    def test_oblique_minimum_image_is_not_component_rounding(self):
        first = np.array([[.49, .49, 0.]])
        second = np.zeros((1, 3))
        _, error = assignment(first, second, self.lattice, np.array([6]), np.array([6]))
        naive = np.linalg.norm((first - np.rint(first)) @ self.lattice.matrix)
        brute = min(
            np.linalg.norm((first[0] - np.array([i, j, k])) @ self.lattice.matrix)
            for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)
        )
        self.assertAlmostEqual(np.linalg.norm(error), brute, places=12)
        self.assertGreater(naive - brute, 1.)

    def test_legal_isometries_translation_and_element_permutation(self):
        operations = lattice_isometries(self.lattice)
        self.assertEqual(len(operations), 4)
        order = [1, 5, 3, 0, 4, 2]
        for operation in operations:
            translated = (self.first.frac_coords @ operation + [.31, -.27, .58]) % 1
            second = Structure(self.lattice, [self.first[i].specie for i in order], translated[order])
            result = compare(self.first, second, rms_tol=1e-9, max_tol=1e-9)
            self.assertTrue(result["origin_optimized_passes"])
            self.assertEqual(result["number_of_anchor_isometry_starts"], 8)
            witness = result["origin_optimized_match"]
            mapped = np.array(witness["atom_mapping"])
            residual = (
                self.first.frac_coords @ np.array(witness["fractional_isometry_matrix"])
                + np.array(witness["origin_shift_fractional"])
                - second.frac_coords[mapped] - np.array(witness["periodic_image_shifts"])
            ) @ self.lattice.matrix
            self.assertLess(np.max(np.linalg.norm(residual, axis=1)), 1e-9)
            self.assertAlmostEqual(np.sqrt(np.mean(np.sum(residual ** 2, axis=1))), witness["rms_A"], places=12)

    def test_independent_oblique_axis_flip_is_not_an_isometry(self):
        illegal = np.diag([-1, 1, 1])
        operations = lattice_isometries(self.lattice)
        self.assertFalse(any(np.array_equal(illegal, operation) for operation in operations))
        second = Structure(self.lattice, self.first.species, self.first.frac_coords @ illegal)
        self.assertFalse(compare(self.first, second)["origin_optimized_passes"])

    def test_same_mapping_must_pass_both_bounds(self):
        records = [
            {"rms_A": .010, "max_A": .060, "atom_mapping": [0, 1]},
            {"rms_A": .025, "max_A": .040, "atom_mapping": [1, 0]},
        ]
        self.assertIsNone(select_feasible_mapping(records, .020, .050))
        feasible = {"rms_A": .015, "max_A": .045, "atom_mapping": [0, 1]}
        self.assertIs(select_feasible_mapping(records + [feasible], .020, .050), feasible)
        boundary = {"rms_A": .020, "max_A": .050, "atom_mapping": [0, 1]}
        self.assertIs(select_feasible_mapping([boundary], .020, .050), boundary)

    def test_orthorhombic_cell_keeps_all_eight_pe_sign_isometries(self):
        operations = lattice_isometries(Lattice.orthorhombic(7.432, 4.929, 2.545))
        self.assertEqual(len(operations), 8)
        self.assertTrue(all(np.array_equal(operation, np.diag(np.diag(operation))) for operation in operations))

    def test_original_pe_fifteen_endpoints_reproduce_all_four_groups(self):
        root = Path(__file__).resolve().parents[1] / "snapshot/calculations/pe_pnam_candidates_20261020"
        summary = json.loads((root / "optimization_summary.json").read_text())
        rows = sorted(
            (row for row in summary["candidates"] if row.get("cluster_id")),
            key=lambda row: row["energy_eV_per_CH2"],
        )
        self.assertEqual(len(rows), 15)
        structures = {}
        for row in rows:
            # Read only the explicit species/position columns of these archived
            # extxyz files, after checking their original recorded hashes.
            relative = row["final_model_path"].split("/pe_pnam_candidates_20261020/", 1)[1]
            source = root / relative
            self.assertEqual(hashlib.sha256(source.read_bytes()).hexdigest(), row["final_model_sha256"])
            lines = source.read_text().splitlines()
            header = dict(value.split("=", 1) for value in shlex.split(lines[1]))
            self.assertTrue(header["Properties"].startswith("species:S:1:pos:R:3:"))
            cell = np.fromstring(header["Lattice"], sep=" ").reshape(3, 3)
            entries = [line.split() for line in lines[2:2 + int(lines[0])]]
            structures[row["candidate_id"]] = Structure(
                cell, [entry[0] for entry in entries],
                [[float(value) for value in entry[1:4]] for entry in entries],
                coords_are_cartesian=True,
            )
        groups = []
        for row in rows:
            identifier = row["candidate_id"]
            for group in groups:
                if abs(row["energy_eV_per_CH2"] - group["energy"]) > .001:
                    continue
                result = compare(structures[identifier], structures[group["representative"]])
                if result["origin_optimized_passes"]:
                    group["members"].append(identifier)
                    break
            else:
                groups.append({
                    "representative": identifier, "energy": row["energy_eV_per_CH2"],
                    "members": [identifier],
                })
        self.assertEqual(len(groups), 4)
        self.assertEqual([group["members"] for group in groups], [group["members"] for group in summary["groups"]])


if __name__ == "__main__":
    unittest.main()
