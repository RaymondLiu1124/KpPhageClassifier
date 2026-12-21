import unittest
from unittest.mock import patch

import pandas as pd

from kp_phage_classifier import subgroups


class SubgroupTests(unittest.TestCase):
    def test_translation_is_single_pass_and_preserves_other_groups(self):
        rows = pd.DataFrame({
            'genome_id': list('abcdef'),
            'accessions': list('ABCDEF'),
            'W_group': ['W001'] * 5 + ['W002'],
            'subgroup': [f'W001-S0{i}' for i in range(1, 6)] + ['W002-S01'],
        })
        expected = rows.copy()
        expected['subgroup'] = ['W001-S05', 'W001-S03', 'W001-S04',
                                'W001-S02', 'W001-S01', 'W002-S01']
        old = subgroups._signature(rows.iloc[:5, [0, 1, 3]])
        new = subgroups._signature(expected.iloc[:5, [0, 1, 3]])
        with patch.multiple(subgroups, _LEGACY=old, _MANUSCRIPT=new):
            result, source = subgroups.manuscript_subgroups(rows.iloc[::-1])
            self.assertEqual(source, 'manuscript_from_v1.0.0')
            pd.testing.assert_frame_equal(result, expected.iloc[::-1])
            self.assertEqual(rows.iloc[0].subgroup, 'W001-S01')
            again, source = subgroups.manuscript_subgroups(result)
            pd.testing.assert_frame_equal(again, result)
            self.assertEqual(source, 'manuscript')
            custom = rows.copy()
            custom.loc[0, 'accessions'] = 'XYZ'
            unchanged, source = subgroups.manuscript_subgroups(custom)
            self.assertEqual(source, 'as_supplied')
            pd.testing.assert_frame_equal(unchanged, custom)
