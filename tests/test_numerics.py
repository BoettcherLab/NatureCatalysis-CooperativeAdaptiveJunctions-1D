"""Tests of the illumination fallback, sweep comparisons and output handling."""

import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import cooperative_adaptive_junction_simulator as model
from reproduce import compare_sweep, reproduce


class NumericalChecks(unittest.TestCase):
    def test_continuation_finishes_at_requested_tolerance(self):
        """Force the initial solve to fail and inspect the final refinement."""
        device = model.CooperativeAdaptiveJunction(model.ModelParams())
        seed = SimpleNamespace(sol=lambda x: np.zeros((6, len(x))))
        success = SimpleNamespace(status=0, sol=seed.sol)
        failed = SimpleNamespace(status=1)
        with (
            patch.object(model, "solve_bvp", side_effect=[failed] + [success] * 12) as solve,
            patch.object(device, "_high_injection_seed", return_value=seed),
        ):
            endpoint = device.solve_state(-0.2, 1.5, 1, previous=seed, tol=1e-8, nmesh=12)
        self.assertIs(endpoint, success)
        self.assertEqual(solve.call_args.kwargs["tol"], 1e-8)
        self.assertEqual(solve.call_count, 13)

    def test_missing_current_fails_comparison(self):
        expected = pd.DataFrame({"k_m_s": [10.0], "J_OWS_mA_cm2": [0.945]})
        missing = expected.assign(J_OWS_mA_cm2=np.nan)
        with self.assertRaisesRegex(RuntimeError, "missing numerical result"):
            compare_sweep(missing, expected, ["k_m_s"], "transfer")

    def test_duplicate_parameter_fails_comparison(self):
        expected = pd.DataFrame({"k_m_s": [10.0, 100.0], "J_OWS_mA_cm2": [0.945, 0.943]})
        with self.assertRaisesRegex(RuntimeError, "duplicated parameter grid"):
            compare_sweep(expected.iloc[[0, 0]], expected, ["k_m_s"], "transfer")

    def test_last_run_is_preserved_by_default(self):
        with tempfile.TemporaryDirectory() as out:
            path = Path(out) / "run_metadata.json"
            path.write_text("{}")
            with self.assertRaises(FileExistsError):
                reproduce(Path(out))
            self.assertEqual(path.read_text(), "{}")
