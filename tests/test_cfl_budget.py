import tempfile
import unittest
from pathlib import Path
from plan_cfl_budget import choose, estimate, read_profile

class BudgetTests(unittest.TestCase):
    def test_floor_and_budget(self):
        vessels=[{'label':'a','sn':1,'tn':2},{'label':'b','sn':2,'tn':3},{'label':'short','sn':3,'tn':4}]
        base={'a':8,'b':8,'short':4};target={'a':16,'b':16,'short':4};limits={'a':.004,'b':.004,'short':.001}
        plan, report=choose(vessels,{'a':.04,'b':.02,'short':.03},base,target,limits,min_cfl_ratio=1.)
        self.assertEqual(plan,{'a':16,'b':16})
        self.assertEqual(report['planned']['bottleneck'],'short')
        self.assertEqual(report['planned']['predicted_min_cfl_s'],.001)
        self.assertLess(report['planned']['dyadic_cell_updates_per_s'], report['planned']['synchronous_cell_updates_per_s'])
        # A more severe refinement of the short segment cannot slip through the CFL guard.
        target['short']=8
        plan, report=choose(vessels,{'a':.04,'b':.02,'short':.03},base,target,limits,min_cfl_ratio=1.)
        self.assertNotIn('short',plan)
        self.assertTrue(report['deferred_seeds'])
        self.assertEqual(report['planned']['predicted_min_cfl_s'],.001)
        with self.assertRaises(ValueError):estimate(base,base,{'a':1.,'b':1.})
    def test_profile_validation(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'p.csv';p.write_text('label,cells,initial_limit_s,sampled_min_limit_s\na-b,8,0.1,0.05\n')
            self.assertEqual(read_profile(p,{'a-b':8}),{'a-b':.05})
            with self.assertRaises(ValueError):read_profile(p,{'a-b':4})
            p.write_text(p.read_text()+'a-b,8,0.1,0.05\n')
            with self.assertRaises(ValueError):read_profile(p,{'a-b':8})

if __name__=='__main__':unittest.main()
