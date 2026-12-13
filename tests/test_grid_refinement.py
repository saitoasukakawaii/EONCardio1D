#!/usr/bin/env python3
"""Unit checks for the offline mesh planner; requires NumPy and PyYAML."""
import csv
import tempfile
import unittest
from pathlib import Path

import numpy as np

from plan_grid_refinement import LEDGER, FIELDS, compare, mesh_counts, read_waveforms, select


class GridRefinementTests(unittest.TestCase):
    def test_literal_labels_and_neighbors(self):
        vessels = [{'label': 'a-b', 'L': .011, 'sn': 1, 'tn': 2},
                   {'label': 'ab', 'L': .001, 'sn': 2, 'tn': 3},
                   {'label': 'tail', 'L': .01, 'sn': 3, 'tn': 4},
                   {'label': 'disconnected', 'L': .01, 'sn': 5, 'tn': 6}]
        labels = [v['label'] for v in vessels]
        fine = {v + '_mid_' + f: np.ones(200) for v in labels for f in FIELDS}
        coarse = {k: v.copy() for k, v in fine.items()}
        coarse['a-b_mid_q'] *= 1.04
        errors = compare(coarse, fine, labels)
        counts = mesh_counts(vessels, .004)
        seeds, plan = select(vessels, errors, counts, .01, 2, 1)
        self.assertEqual(seeds, {'a-b'})
        self.assertEqual(plan, {'a-b': 8, 'ab': 8})  # minimum-cell floor also refined
        self.assertEqual(select(vessels, errors, counts, .01, 2, 2)[1],
                         {'a-b': 8, 'ab': 8, 'tail': 8})
        self.assertEqual(errors['ab']['q']['relative_l2'], 0.)
        self.assertAlmostEqual(errors['a-b']['q']['relative_l2'], .04)
        with self.assertRaises(ValueError):
            select(vessels, errors, counts, .01, 1, 1)

    def test_sampling_and_periodicity(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'wave.csv'
            header = list(LEDGER) + ['a-b_mid_' + f for f in FIELDS]
            rows = [[cycle, k / 200., cycle - 1 + k / 200., 1., 0., 0., 0., 0., 100., 0.1, .2]
                    for cycle in range(1, 4) for k in range(1, 201)]

            def write():
                with path.open('w', newline='') as f:
                    out = csv.writer(f); out.writerow(header); out.writerows(rows)

            write()
            wave, meta = read_waveforms(path, ['a-b'], 1.)
            self.assertEqual(meta['cycles'], 3)
            self.assertEqual(len(wave['a-b_mid_q']), 200)
            rows[-1][-2] = .2
            write()
            with self.assertRaisesRegex(ValueError, 'periodic convergence gate failed'):
                read_waveforms(path, ['a-b'], 1.)
            rows[-1][-2] = .1
            rows[0][1] = .1
            write()
            with self.assertRaisesRegex(ValueError, 'incompatible phase/time'):
                read_waveforms(path, ['a-b'], 1.)


if __name__ == '__main__':
    unittest.main()
