"""Regression tests for the flexible MB-pol example inputs and Cartesian Hessian."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

EXAMPLES = Path(__file__).resolve().parents[2] / "examples/raspa3_mbx"
WATER = EXAMPLES / "10_flexible_water512"
sys.path.insert(0, str(WATER))
from prepare_gpu_npt import prepare


class ExampleTests(unittest.TestCase):
    def test_short_production(self):
        with TemporaryDirectory() as tmp:
            for cycles, blocks in ((1, 3), (2, 3), (3, 3), (4, 4), (5, 5), (500, 5)):
                with self.subTest(cycles=cycles):
                    run = Path(tmp) / str(cycles)
                    prepare(WATER, run, production=cycles)
                    deck = json.loads((run / "simulation.json").read_text())
                    self.assertEqual(deck["NumberOfProductionCycles"], cycles)
                    self.assertEqual(deck["NumberOfBlocks"], blocks)

    def test_active_cartesian_indices(self):
        try:
            import numpy as np
        except ImportError:
            self.skipTest("the Cartesian Hessian example requires NumPy")
        sys.path.insert(0, str(EXAMPLES / "cartesian_hessian"))
        from cartesian_hessian import cartesian_hessian

        # Atom 86 starts at coordinate 258. Distinct curvatures expose a wrapped index.
        xyz = np.zeros((100, 3))
        stiffness = np.arange(1, xyz.size + 1).reshape(xyz.shape)
        class Harmonic:
            def energy_gradient(self, coords):
                return (stiffness * coords**2).sum() / 2, stiffness * coords

        model = Harmonic()
        diagonal = [259, 260, 261, 7, 8, 9]
        for dtype in (np.int8, np.uint8, np.int16, np.int32, np.uint32, np.int64, np.uint64):
            with self.subTest(dtype=dtype):
                active = np.array([86, 2], dtype=dtype)
                result = cartesian_hessian(model, xyz, active)
                np.testing.assert_allclose(result["hessian"], np.diag(diagonal), rtol=1e-14)
                np.testing.assert_array_equal(result["active_atoms"], active)
        for bad in (np.array([-1], dtype=np.int8), np.array([2**64 - 1], dtype=np.uint64)):
            with self.assertRaises(ValueError):
                cartesian_hessian(model, xyz, bad)


if __name__ == "__main__":
    unittest.main()
