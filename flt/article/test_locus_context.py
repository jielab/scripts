"""Tests for covered, absent, unestimable, and ambiguous regional windows."""
import unittest

from locus_context import FOCAL_POSITION, summarize


class FocalWindowTests(unittest.TestCase):
    def setUp(self):
        self.labels = {'A': 'A', 'B': 'B', 'C': 'C', 'D': 'D'}
        self.row = dict(pair_outcome='edu', pair_food='A', chr='chr1',
                        start=FOCAL_POSITION, end=FOCAL_POSITION+1,
                        p12=1e-5, PP_H4=.8, status='ok',
                        source='followup/edu/A/03placo/coloc-results.csv')

    def test_coverage_status_includes_boundaries_and_filters_prior(self):
        rows = [self.row, dict(self.row, p12=1e-6),
                dict(self.row, pair_food='B', chr='2'),
                dict(self.row, pair_food='D', status='insufficient_coverage', PP_H4=None)]
        out = summarize(self.labels, rows)
        self.assertEqual([x['status'] for x in out],
                         ['ok', 'no_covering_window', 'no_regional_results', 'insufficient_coverage'])
        self.assertEqual([x['primary_prior_window_count'] for x in out], [1, 1, 0, 1])
        self.assertEqual(out[0]['PP_H4'], .8)
        self.assertIsNone(out[3]['PP_H4'])

    def test_conflicting_windows_raise(self):
        with self.assertRaisesRegex(ValueError, 'Multiple primary-prior windows'):
            summarize(self.labels, [self.row, dict(self.row, start=FOCAL_POSITION-10)])


if __name__ == '__main__':
    unittest.main()
