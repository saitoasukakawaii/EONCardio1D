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


class ResidualAuditTests(unittest.TestCase):
    def test_literal_channels_and_missing_load(self):
        from audit_residual_mesh import relative_errors
        keys = ['a-b_mid_p', 'a-b_mid_q', 'a-b_mid_area', 'load0_pc', 'load0_q']
        reference = {k: [1.] * 200 for k in keys}
        waves = dict(reference)
        waves['a-b_mid_q'] = [1.04] * 200
        errors = relative_errors(waves, reference, ['a-b'], 1)
        self.assertAlmostEqual(errors['a-b_mid_q'], .04)
        self.assertEqual(errors['load0_pc'], 0.)
        del waves['load0_q']
        with self.assertRaises(ValueError):
            relative_errors(waves, reference, ['a-b'], 1)

    def test_independent_plan_and_tampering(self):
        from audit_residual_mesh import check_plan, independent_work
        from plan_residual_mesh import choose_correction
        vessels = [{'label': 'a', 'sn': 1, 'tn': 2}]
        current, target, limits = {'a': 4}, {'a': 12}, {'a': .004}
        errors = {'a_mid_p': .04, 'a_mid_q': 0., 'a_mid_area': 0.,
                  'load0_pc': .02, 'load0_q': 0.}
        planned, report = choose_correction(vessels, {'a': .04}, current, target,
                                             limits, work_ratio=4., min_cfl_ratio=.5)
        report.update(policy={'base_dx': .004, 'target_dx': .002, 'factor': 2.,
                              'fraction': .5, 'work_ratio': 4., 'min_cfl_ratio': .5},
                      scores={'a': .04}, terminal_relative_l2={'load0_pc': .02, 'load0_q': 0.})
        self.assertEqual(independent_work(current, current, limits), (.004, 2000.))
        checked = check_plan(report, current, planned, target, limits, errors, ['a'], 1)
        self.assertEqual(checked, {'predicted_cfl_ratio': .5, 'predicted_work_ratio': 4.})
        with self.assertRaises(ValueError):
            check_plan(report, current, {'a': 3}, target, limits, errors, ['a'], 1)
        report['scores']['a'] = .01
        with self.assertRaises(ValueError):
            check_plan(report, current, planned, target, limits, errors, ['a'], 1)
        report['scores']['a'] = .04
        report['max_predicted_dyadic_work'] *= 2
        with self.assertRaises(ValueError):
            check_plan(report, current, planned, target, limits, errors, ['a'], 1)

    def test_native_mesh_receipt(self):
        from audit_residual_mesh import verify_mesh_log
        log = ('vessels=2 cells=12 outlets=1 well_balanced=1 strict_junction=1 direct_terminal=1\n'
               'mesh_cells "a-b" 4\nmesh_cells "c" 8\n'
               'initial_pressure_pa=10000 initial_inventory_m3=0.01\n')
        self.assertEqual(verify_mesh_log(log, ['a-b', 'c'], {'a-b': 4, 'c': 8}, 1, 10000), .01)
        with self.assertRaises(ValueError):
            verify_mesh_log(log, ['a-b', 'c'], {'a-b': 8, 'c': 4}, 1, 10000)
        with self.assertRaises(ValueError):
            verify_mesh_log(log.replace('strict_junction=1', 'strict_junction=0'),
                            ['a-b', 'c'], {'a-b': 4, 'c': 8}, 1, 10000)


class ResidualRunnerTests(unittest.TestCase):
    def test_run_once_preserves_failed_receipt(self):
        import json
        import sys
        from run_residual_mesh import run_once
        with tempfile.TemporaryDirectory() as d:
            out = Path(d)/'candidate'
            code = run_once(out, [sys.executable, '-c', 'print("failure"); raise SystemExit(7)'],
                            {'case': 'synthetic'})
            self.assertEqual(code, 7)
            self.assertEqual((out/'candidate.exit').read_text(), '7\n')
            self.assertIn('failure', (out/'candidate.log').read_text())
            self.assertEqual(json.loads((out/'preflight.json').read_text())['case'], 'synthetic')
            with self.assertRaises(FileExistsError):
                run_once(out, [sys.executable, '-c', 'raise SystemExit(0)'], {})
            self.assertEqual((out/'candidate.exit').read_text(), '7\n')

    def test_skip_already_qualified_and_exact_threshold(self):
        from run_residual_mesh import require_new_run
        with self.assertRaises(ValueError):
            require_new_run({'errors': {'v_mid_p': .009}})
        require_new_run({'errors': {'v_mid_p': .01}})

    def test_command_binds_benchmark_policy(self):
        from types import SimpleNamespace
        from run_residual_mesh import make_command
        args = SimpleNamespace(candidate_csv=Path('/tmp/out/candidate.csv'),
                               candidate_plan=Path('/tmp/plan.yaml'),
                               candidate_profile=Path('/tmp/out/candidate-cfl.csv'))
        ctx = dict(config=Path('/tmp/case.yaml'), cycles=16, p0=10000., lp=10000.)
        exe = Path('/tmp/native')
        cmd = make_command(exe, args, ctx)
        self.assertEqual(cmd[:5], [str(exe), str(ctx['config']), '0.004', '16',
                                   str(args.candidate_csv)])
        self.assertEqual(cmd[cmd.index('--local-time')+1], '2')
        self.assertIn('--reuse-junctions', cmd)
        self.assertEqual(cmd[cmd.index('--mesh-plan')+1], str(args.candidate_plan))
        self.assertEqual(cmd[cmd.index('--cfl-profile')+1], str(args.candidate_profile))


class ResidualRegistryTests(unittest.TestCase):
    def identity(self, counts):
        from run_residual_mesh import execution_identity
        prepared = dict(planned=counts, cycles=16, p0=10000., lp=10000.)
        return execution_identity('adan', prepared,
                                  {'config': 'config-hash', 'inlet': 'inlet-hash'},
                                  'executable-hash')

    def test_identity_is_path_independent_and_mesh_sensitive(self):
        from run_residual_mesh import execution_key
        a = self.identity({'a': 8, 'b': 4})
        self.assertEqual(execution_key(a), execution_key(self.identity({'b': 4, 'a': 8})))
        self.assertNotEqual(execution_key(a), execution_key(self.identity({'a': 9, 'b': 4})))
        self.assertNotEqual(execution_key(a), execution_key(dict(a, executable_sha256='different')))
        self.assertNotEqual(execution_key(a), execution_key(dict(a, cycles=24)))

    def test_reservation_survives_failure_and_path_changes(self):
        import json
        from run_residual_mesh import reserve_run, finish_run
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            identity = self.identity({'a': 8})
            slot = reserve_run(root, identity, root/'one')
            rec = json.loads((slot/'reservation.json').read_text())
            self.assertEqual(rec['identity'], identity)
            # The registry stores canonical paths. On macOS /var is a
            # symlink to /private/var, including for temporary directories.
            self.assertEqual(rec['output_dir'], str((root/'one').resolve()))
            with self.assertRaises(ValueError):
                reserve_run(root, identity, root/'two')
            finish_run(slot, {'status': 'native_failed', 'native_exit': 7})
            self.assertEqual(json.loads((slot/'outcome.json').read_text())['native_exit'], 7)
            with self.assertRaises(ValueError):
                reserve_run(root, identity, root/'three')
            with self.assertRaises(FileExistsError):
                finish_run(slot, {'status': 'audited'})
            self.assertNotEqual(slot, reserve_run(root, self.identity({'a': 9}), root/'two'))

    def test_concurrent_reservations_have_one_winner(self):
        from concurrent.futures import ThreadPoolExecutor
        from threading import Barrier
        from run_residual_mesh import reserve_run
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            barrier = Barrier(2)
            identity = self.identity({'a': 8})
            def attempt(n):
                barrier.wait()
                try:
                    reserve_run(root, identity, root/str(n))
                except ValueError:
                    return False
                return True
            with ThreadPoolExecutor(max_workers=2) as pool:
                self.assertEqual(sorted(pool.map(attempt, (1, 2))), [False, True])


class ArchivedEvidenceTests(unittest.TestCase):
    def test_pinned_receipt_rejects_untrusted_and_missing(self):
        from audit_archived_budget import read_pinned_receipt
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/'audit.json'
            with self.assertRaises(FileNotFoundError):
                read_pinned_receipt(p)
            p.write_text('{}')
            with self.assertRaisesRegex(ValueError, 'published SHA-256'):
                read_pinned_receipt(p)


if __name__=='__main__':unittest.main()
