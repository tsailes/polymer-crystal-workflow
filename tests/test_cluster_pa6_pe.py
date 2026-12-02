"""Guard the scientific grouping policy separately from coordinate matching."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cluster_pa6_pe import energy_gap, representative_groups


class PA6GroupingTests(unittest.TestCase):
    def test_energy_is_per_eight_chemical_repeats(self):
        self.assertEqual(energy_gap(0, .008), 1.0)

    def test_greedy_membership_is_not_complete_linkage(self):
        endpoints = [dict(id="B", energy_eV_cell=.002), dict(id="C", energy_eV_cell=.004),
                     dict(id="A", energy_eV_cell=0.)]
        # B and C each match A, but do not match each other. PE keeps one group.
        grouped = representative_groups(endpoints, {("A", "B"), ("A", "C")})
        self.assertEqual([[row["id"] for row in group["members"]] for group in grouped], [["A", "B", "C"]])
        self.assertEqual(grouped[0]["representative"]["id"], "A")

    def test_inclusive_energy_boundary_and_no_transitive_bridge(self):
        endpoints = [dict(id="A", energy_eV_cell=0.), dict(id="B", energy_eV_cell=.008),
                     dict(id="C", energy_eV_cell=.008001)]
        grouped = representative_groups(endpoints, {("A", "B"), ("A", "C"), ("B", "C")})
        self.assertEqual([[row["id"] for row in group["members"]] for group in grouped], [["A", "B"], ["C"]])


if __name__ == "__main__":
    unittest.main()
