"""Boundary and failure checks for the prespecified screening logic."""
import sys
import math
from pathlib import Path
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
import timing as g  # noqa: E402


def rounds(ratio=1.0):
    return [dict(round=i+1, sequence='ABBA' if i%2 else 'BAAB',
                 log_ratio=math.log(ratio), batches_ge_1ms=4) for i in range(41)]


class Gate(unittest.TestCase):
    def test_rank_and_alpha(self):
        self.assertEqual(g.K,9)
        p = lambda k: 2*sum(math.comb(41,i) for i in range(k))/2**41
        self.assertLessEqual(g.M*p(9),0.05)
        self.assertGreater(g.M*p(10),0.05)

    def test_both_directions_and_no_effect(self):
        for v,expected in ((0.80,'lower'),(1.25,'higher'),(1,'inconclusive'),
                           (0.95,'inconclusive'),(1.05,'inconclusive')):
            r = g.diagnostic(rounds(v))
            self.assertEqual(g.combine(r,r)[0],expected)

    def test_abba_and_baab_chronology_checks(self):
        q = rounds(0.75)
        # A minority order stratum may reverse even while the upper rank is < .95.
        for i,x in enumerate(q):
            x['sequence'] = 'ABBA' if i<10 else 'BAAB'
            if i<6:
                x['log_ratio'] = math.log(1.2)
        bad = g.diagnostic(q)
        self.assertEqual(bad['direction'],'lower')
        self.assertIn('order_direction',bad['issues'])
        q = rounds(0.80)
        for x in q[:20]:
            x['log_ratio'] = math.log(1.01)
        self.assertIn('interval',g.diagnostic(q)['issues'])

    def test_noisy_case_and_control(self):
        q = rounds(0.80)
        for i,x in enumerate(q):
            x['log_ratio'] += (i%3-1)*0.08
        bad = g.diagnostic(q)
        self.assertIn('dispersion',bad['issues'])
        self.assertIn('dispersion',bad['control'])
        self.assertIn('control_center',g.diagnostic(rounds(1.03))['control'])
        self.assertEqual(g.diagnostic(rounds())['control'],[])

    def test_duration_boundary_and_imbalance(self):
        q = rounds(0.85)
        for x in q[:4]:
            x['batches_ge_1ms'] = 0
        self.assertNotIn('duration',g.diagnostic(q)['issues'])
        q[4]['batches_ge_1ms'] = 3
        self.assertIn('duration',g.diagnostic(q)['issues'])
        for x in q:
            x['sequence'] = 'ABBA'
        self.assertIn('order_count',g.diagnostic(q)['issues'])

    def test_between_session_rules(self):
        a,b,c = [g.diagnostic(rounds(x)) for x in (0.75,0.85,1.15)]
        self.assertIn('session_gap',g.combine(a,b)[1])
        self.assertIn('opposite',g.combine(b,c)[1])
        self.assertEqual(g.combine(a,b)[0],'inconclusive')
        b['issues'].append('sham_control_center')
        self.assertEqual(g.combine(b,b)[0],'inconclusive')

    def test_fail_closed_on_missing_round(self):
        with self.assertRaises(ValueError):
            g.diagnostic(rounds()[:-1])

    def test_distinct_random_schedules(self):
        p,q = [g.Randomization(s).plan() for s in g.SEEDS]
        self.assertNotEqual(p,q)
        for _,plan in (p,q):
            self.assertEqual(len(plan),41)
            self.assertEqual(len(set(tuple(i for i,_ in row) for row in plan)),41)
            for row in plan:
                self.assertEqual(sorted(i for i,_ in row),list(range(1,145)))
            for i in range(1,145):
                self.assertIn(sum(dict(row)[i]=='ABBA' for row in plan),(20,21))


if __name__=='__main__':
    unittest.main(verbosity=2)
