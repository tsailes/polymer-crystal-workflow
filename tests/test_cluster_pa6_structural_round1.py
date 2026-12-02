"""Scientific invariants of periodic connectivity and compact PA6 groups."""
from copy import deepcopy
import csv
from pathlib import Path
import sys
import unittest

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.cif import CifParser

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from cluster_pa6_structural_round1 import complete_groups, mapped_graph_keys, topology


class StructuralRoundOneTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with (ROOT / "analyses/pa6_pe_clustering_20261202/endpoints.csv").open(newline="") as stream:
            endpoint = next(csv.DictReader(stream))
        cls.structure, = CifParser(ROOT / endpoint["final_cif"], frac_tolerance=0).parse_structures(
            primitive=False, on_error="raise")
        cls.original = topology(cls.structure)

    def test_graph_survives_real_coordinate_isometry_permutation_and_cell_images(self):
        """Reinfer graphs from changed coordinates rather than rewriting edges."""
        first = self.structure
        rng = np.random.default_rng(20261202)
        permutation = rng.permutation(len(first))
        operation = np.diag([-1, -1, 1])  # An isometry of the oblique PA6 cell.
        shift = np.array([.137, -.291, .463])
        transformed = first.frac_coords @ operation + shift
        images = np.floor(transformed).astype(int) + rng.integers(-2, 3, size=(len(first), 3))
        coordinates = np.empty_like(transformed)
        coordinates[permutation] = transformed - images
        species = [None] * len(first)
        for source, target in enumerate(permutation):
            species[target] = first.species[source]
        second = Structure(first.lattice, species, coordinates, to_unit_cell=False)
        witness = dict(fractional_isometry_matrix=operation.tolist(), atom_mapping=permutation.tolist(),
                       periodic_image_shifts=images.tolist(), origin_shift_fractional=shift.tolist())
        c1, c2, h1, h2 = mapped_graph_keys(self.original, topology(second), witness)
        self.assertEqual(len(c1), 152)
        self.assertEqual(len(h1), 8)
        self.assertEqual(c1, c2)
        self.assertEqual(h1, h2)

    def test_equal_contact_counts_do_not_hide_different_neighbors_or_winding(self):
        changed = deepcopy(self.original)
        first, second = changed["hbonds"][:2]
        self.assertNotEqual(first["O"], second["O"])
        first["O"], second["O"] = second["O"], first["O"]
        identity = dict(fractional_isometry_matrix=np.eye(3, dtype=int).tolist(),
                        atom_mapping=list(range(len(self.structure))),
                        periodic_image_shifts=np.zeros((len(self.structure), 3), dtype=int).tolist())
        c1, c2, h1, h2 = mapped_graph_keys(self.original, changed, identity)
        self.assertEqual(c1, c2)
        self.assertEqual(len(h1), len(h2))
        self.assertNotEqual(h1, h2)
        changed = deepcopy(self.original)
        changed["edges"][0]["shift"][2] += 1
        c1, c2, _, _ = mapped_graph_keys(self.original, changed, identity)
        self.assertEqual(len(c1), len(c2))
        self.assertNotEqual(c1, c2)

    def test_complete_linkage_does_not_merge_a_nonpassing_triangle(self):
        ids = ["A", "B", "C"]
        rows = {("A", "B"): dict(normalized_distance=.4, pair_pass=True),
                ("A", "C"): dict(normalized_distance=.5, pair_pass=True),
                ("B", "C"): dict(normalized_distance=2., pair_pass=False)}
        endpoints = {"A": dict(energy_eV_cell=1000.), "B": dict(energy_eV_cell=0.),
                     "C": dict(energy_eV_cell=5.)}
        self.assertEqual(complete_groups(ids, rows, endpoints), [["B", "A"], ["C"]])

    def test_inclusive_cut_and_energy_only_choose_representatives(self):
        rows = {("A", "B"): dict(normalized_distance=1., pair_pass=True)}
        endpoints = {"A": dict(energy_eV_cell=1000.), "B": dict(energy_eV_cell=0.)}
        self.assertEqual(complete_groups(["A", "B"], rows, endpoints), [["B", "A"]])


if __name__ == "__main__":
    unittest.main()
