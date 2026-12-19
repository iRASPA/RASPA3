"""Run with python3 tools/tmmc/mor_fractional_test.py."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from mor_fractional import RECORD, analyze, locate


class FractionalTraceTest(unittest.TestCase):
    def test_sites_wrap_in_the_supercell(self):
        points = np.array([[0, .302, .75], [2, .302, .75], [1, .302, .75],
                           [.5, .198, .25], [0, -.302, .25], [.5, .5, .25]])
        cells = np.array([2, 2, 4])
        regions, sites = locate(points / cells, cells, 2.3)
        self.assertEqual(regions.tolist(), [2, 2, 2, 2, 2, 1])
        self.assertEqual(sites[0], sites[1])
        self.assertEqual(len(set(sites)), 5)

    def test_origin_counts_resets_and_restart_overlap(self):
        p = [0, .302, .75]
        c = [0, 0, .75]
        rows = np.array([(1, 0, 0, p), (1, 0, 2, p), (1, 1, 1, p), (1, 1, 5, c),
                         (1, 1, 0, p), (2, 0, 1, c), (2, 0, 3, p)], dtype=RECORD)
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "trace.bin"
            rows.tofile(path)
            states, stays, maps = analyze(path, np.ones(3, dtype=int), [0, 1], 2.3, 4)
        self.assertEqual(maps.sum(axis=(1, 2)).tolist(), [2, 2])
        self.assertEqual(len(states), 2)
        low, high = states
        self.assertEqual(low["reinsertion_trials"], 1)
        self.assertEqual(low["lambda_up"], 1)
        self.assertEqual(high["exchange_accepted"], 1)
        self.assertEqual(high["to_channel"], 1)
        self.assertEqual(high["carrier_changes"], 1)
        pocket = next(row for row in stays if row["N"] == 1 and row["region"] == "pocket")
        self.assertEqual(pocket["stays"], 2)
        self.assertEqual(pocket["ends_at_N_change"], 1)
        self.assertEqual(pocket["max_steps"], 3)
        self.assertEqual(pocket["mean_steps"], 2.0)


if __name__ == "__main__":
    unittest.main()
