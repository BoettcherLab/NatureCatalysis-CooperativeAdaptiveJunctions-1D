"""Fast comparison checks using only the public tables and vector artwork."""

import sys
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from check_figure2a import compare_figure, compare_points, compare_table


class PublicationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = ROOT / "data/publication"
        cls.figure = ROOT / "verification/Figure_2.pdf"
        cls.table = (ROOT / "verification/Table_S8.tex").read_text(encoding="utf-8")
        cls.oc = pd.read_csv(
            cls.data / "selected_catalyst_off_states.csv", index_col="architecture"
        )
        cls.op = pd.read_csv(cls.data / "operating_states.csv", index_col="architecture")

    def test_stored_profiles_and_energy_levels(self):
        curves, levels = compare_figure(self.figure, self.data, self.oc)
        self.assertEqual((len(curves), len(levels)), (20, 18))
        self.assertTrue(curves.passed.all() and levels.passed.all())

    def test_table_and_operating_points(self):
        table = compare_table(self.table, self.oc, self.op)
        points = compare_points(self.figure, self.oc, self.op)
        self.assertEqual((len(table), len(points)), (36, 6))
        self.assertTrue(table.passed.all() and points.passed.all())

    def test_incorrect_current_is_detected(self):
        altered = self.op.copy()
        altered.at["BA", "J_OWS_mA_cm2"] *= 2
        self.assertEqual((~compare_points(self.figure, self.oc, altered).passed).sum(), 1)
        self.assertEqual((~compare_table(self.table, self.oc, altered).passed).sum(), 1)


if __name__ == "__main__":
    unittest.main()
