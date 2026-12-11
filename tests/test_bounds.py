import unittest
from audit import bounds


class IntervalTests(unittest.TestCase):
    def test_published_intervals(self):
        for case in bounds.CASES:
            bounds.verify(case, (bounds.ROOT/'evidence'/f'{case}.log').read_text())

    def test_positive_but_insufficient(self):
        log = (bounds.ROOT/'evidence/2084.log').read_text()
        with self.assertRaisesRegex(ValueError, 'insufficient'):
            bounds.verify('2084', log.replace('6.3757e-189','6.3757e-193'))

    def test_inflated_trace_deficit(self):
        log = (bounds.ROOT/'evidence/2085.log').read_text()
        with self.assertRaisesRegex(ValueError, 'scalar entropy'):
            bounds.verify('2085', log.replace('2.0934015e-238','3.0934015e-238'))

    def test_incomplete_sector(self):
        log = (bounds.ROOT/'evidence/2084.log').read_text()
        with self.assertRaisesRegex(ValueError, 'sectors'):
            bounds.verify('2084', log.replace('dimension=1080,','dimension=900,',1))
