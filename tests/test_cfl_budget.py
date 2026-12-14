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


class CorrectionTests(unittest.TestCase):
    def test_partial_and_budget(self):
        from plan_residual_mesh import choose_correction
        vessels=[{'label':'a','sn':1,'tn':2}]
        current={'a':4}
        chosen, report=choose_correction(vessels,{'a':.04},current,{'a':12},{'a':.004},
                                         work_ratio=4.,min_cfl_ratio=.5)
        self.assertEqual(chosen,{'a':8})
        self.assertEqual(current,{'a':4})
        self.assertEqual(report['actions'][0]['status'],'partial')
        self.assertLessEqual(report['planned']['dyadic_cell_updates_per_s'],
                             report['max_predicted_dyadic_work'])
        self.assertGreaterEqual(report['planned']['predicted_min_cfl_s'],
                                report['min_predicted_cfl_s'])
        chosen, report=choose_correction(vessels,{'a':.04},current,{'a':12},{'a':.004},
                                         work_ratio=1.,min_cfl_ratio=1.)
        self.assertEqual(chosen,current)
        self.assertEqual(report['actions'][0]['status'],'deferred')

    def test_topology_and_no_coarsening(self):
        from plan_residual_mesh import choose_correction
        vessels=[{'label':'a','sn':1,'tn':2},{'label':'b','sn':2,'tn':3},
                 {'label':'c','sn':5,'tn':6}]
        current={'a':4,'b':8,'c':4}; target={'a':8,'b':12,'c':4}
        limits={'a':.004,'b':.004,'c':.004}; scores={'a':.03,'b':0.,'c':.02}
        chosen, report=choose_correction(vessels,scores,current,target,limits,
                                         hops=1,work_ratio=10.)
        self.assertEqual(chosen,target)
        self.assertEqual([a['status'] for a in report['actions']],['full','at_target'])
        with self.assertRaises(ValueError):
            choose_correction(vessels,scores,current,{'a':8,'b':4,'c':4},limits)
        with self.assertRaises(ValueError):
            choose_correction(vessels,{**scores,'a':float('nan')},current,target,limits)

    def test_current_plan(self):
        from plan_residual_mesh import read_current_counts
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'current.yaml'
            base={'a-b':4,'b':8}
            p.write_text('a-b: 6\n')
            self.assertEqual(read_current_counts(p,base),{'a-b':6,'b':8})
            self.assertEqual(base,{'a-b':4,'b':8})
            for bad in ('a-b: 6\na-b: 7\n','b: 4\n','unknown: 8\n','b: true\n','[]\n'):
                p.write_text(bad)
                with self.assertRaises(ValueError):
                    read_current_counts(p,base)

if __name__=='__main__':unittest.main()
