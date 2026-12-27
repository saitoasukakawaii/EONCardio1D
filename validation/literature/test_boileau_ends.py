"""Independent small fixtures, no publisher data or compiled solver needed."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import yaml

from audit_boileau import channels, read_waveforms, reference_set, rms_limit
from audit_boileau_refinement import refinement
from boileau_suite import source_hashes, suite
from matthys_wall import errors
from boileau_ends import read_ends, signals
from prepare_boileau import network, sha, table_metrics


class EndObservationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        self.time = np.array([0., .001, .002])
        np.savetxt(self.out / "inflow.dat", np.column_stack((self.time, self.time*0)))

    def setup_case(self, b):
        self.b = b
        self.cfg, loads, _ = network(None, b)
        self.spec = {"loads": loads}
        self.table = {"cycle": np.ones(3), "phase_s": self.time, "t_s": self.time}
        self.data = np.zeros(3, dtype=[(name, float) for name in self.table] +
                             [(f"pc_{l['node']}", float) for l in loads])
        for name, value in self.table.items():
            self.data[name] = value
        for v in self.cfg["network"]:
            for side in ("in", "out"):
                self.set_face(v, side, np.full(3, v["Pd"]), 0.)
            if v.get("outletType"):
                self.data[f"pc_{v['tn']}"] = v["Pd"]

    def set_face(self, v, side, pressure, q):
        beta = v["E"] * v["h0"] / (.75 * v["Rp"])
        r = v["Rp"] * (1.+(pressure-v["Pd"])/beta)
        key = v["label"] + "_" + side
        self.table[key+"_P"] = pressure
        self.table[key+"_Q"] = np.full(3, q)
        self.table[key+"_A"] = np.pi*r**2

    def read(self):
        np.savetxt(self.out / "vessel_ends.csv", np.column_stack(list(self.table.values())),
                   delimiter=",", header=",".join(self.table), comments="")
        return read_ends(self.out, self.b, self.cfg, self.spec, self.data)

    def test_difference_sign_units_and_normalization(self):
        self.setup_case(2)
        v = self.cfg["network"][0]
        dp = np.array([2., -1., 0.])
        self.set_face(v, "in", v["Pd"]+dp, 0.)
        ends, _ = self.read()
        np.testing.assert_allclose(signals(2, ends)["dP"], dp)
        ref = np.zeros((3, 5))
        ref[:,4] = dp / 1000.
        k, y = channels("3D", ref, difference=True)[-1]
        self.assertEqual(k, "dP")
        np.testing.assert_allclose(y, dp)
        self.assertAlmostEqual(table_metrics(y, y+.1, k)["rms_pct"], 5.)
        self.assertEqual(rms_limit(2, "3D", k), 5.)
        self.assertEqual(rms_limit(3, "3D", k), 8.)
        with self.assertRaises(ValueError):
            channels("FVM", ref[:,:4], difference=True)

    def test_reject_misaligned_and_inconsistent_ends(self):
        for key in ("t_s", "phase_s", "uta_in_P", "uta_in_Q", "uta_out_Q", "uta_out_A"):
            self.setup_case(3)
            self.table[key] = self.table[key].copy()
            self.table[key][1] += 1.e-4
            with self.subTest(field=key), self.assertRaises(ValueError):
                self.read()

    def test_parent_face_and_junction_closure(self):
        self.setup_case(4)
        faces, _ = self.read()
        self.assertEqual(len(reference_set(4, [], True)), 9)
        np.testing.assert_array_equal(signals(4, faces)["junction_A"], self.table["aorta_out_A"])
        self.table["iliac_left_in_Q"][1] = 1.e-7
        with self.assertRaisesRegex(ValueError, "end equations"):
            self.read()
        self.setup_case(4)
        v = self.cfg["network"][1]
        self.set_face(v, "in", np.full(3, v["Pd"]+2.), 0.)
        with self.assertRaisesRegex(ValueError, "end equations"):
            self.read()


class AuditTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_assembly_requires_sources_and_nonempty_case_set(self):
        class EmptyArchive:
            files = {}
        with self.assertRaisesRegex(ValueError, "digest"):
            source_hashes(EmptyArchive())
        for cases in ([], [2,2], [7]):
            with self.assertRaisesRegex(ValueError, "distinct"):
                suite(None, self.root, cases, None)

    def fixture(self, tag):
        out = self.root / ("native-"+tag)
        out.mkdir()
        cfg, loads, sites = network(None, 2)
        cfg["network"][0]["M"] = int(np.ceil(.126/float("0."+tag)))
        spec = dict(sites=sites, loads=loads, cycles=3, samples_per_cycle=2)
        (out/"inflow.dat").write_text("0 0\\n1.1 0\\n")
        (out/"network.yaml").write_text(yaml.safe_dump(cfg))
        (out/"case.yaml").write_text(yaml.safe_dump(spec))
        hashes = {n: sha((out/n).read_bytes()) for n in ("network.yaml","case.yaml","inflow.dat")}
        refs = [dict(site="mid", method=m) for m in ("FVM","DCG","3D")]
        (out/"mapping.json").write_text(json.dumps(dict(benchmark=2, period=1.1,
                generated_inputs=hashes, references=refs)))
        names = "cycle,phase_s,t_s,volume_1d,load_storage,cumulative_in,cumulative_distal,mid_P,mid_Q,mid_A,pc_2"
        data = np.zeros((9,11))
        data[:,0] = np.repeat([1,2,3],3)
        data[:,1] = np.tile([0.,.55,1.1],3)
        data[:,2] = (data[:,0]-1.)*1.1+data[:,1]
        data[:,3] = 1.e-5
        data[:,7] = 1.e4
        data[:,9] = 1.e-4
        def write():
            np.savetxt(out/"waveforms.csv", data, delimiter=",", header=names, comments="")
        write()
        return out, data, write

    def test_detect_state_jump_and_modified_copy(self):
        out, data, write = self.fixture("001")
        read_waveforms(out, out)
        data[3,7] += 1.e-6
        write()
        with self.assertRaisesRegex(ValueError, "cycle boundary"):
            read_waveforms(out, out)
        copy, _, _ = self.fixture("002")
        with self.assertRaisesRegex(ValueError, "native input copy"):
            read_waveforms(out, copy)

    def test_mesh_and_material_are_independent_checks(self):
        for tag in ("004","002","001"):
            out, _, _ = self.fixture(tag)
        self.assertTrue(refinement(self.root,2)["pass"])
        path = out/"network.yaml"
        cfg = yaml.safe_load(path.read_text())
        cfg["network"][0]["M"] -= 1
        path.write_text(yaml.safe_dump(cfg))
        with self.assertRaisesRegex(ValueError, "resolution"):
            refinement(self.root,2)
        cfg["network"][0]["M"] += 1
        cfg["network"][0]["E"] *= 2.
        path.write_text(yaml.safe_dump(cfg))
        with self.assertRaisesRegex(ValueError, "non-mesh"):
            refinement(self.root,2)

    def test_measurement_spectrum_and_error_normalization(self):
        t = 2.*np.pi*np.arange(128)/128.
        ref = 10.+np.cos(t)
        sim = ref + .2*np.sin(5.*t)
        report = errors(ref,sim,"Q")
        self.assertAlmostEqual(report["spectrum_1_5_pct"],20./5.)
        self.assertAlmostEqual(report["spectrum_5_20_pct"],20./16.)
        self.assertAlmostEqual(report["rms_pct"],20./(11.*np.sqrt(2.)))
        self.assertAlmostEqual(errors(ref,sim,"P")["mae_pct"],
                               100.*np.mean(np.abs((sim-ref)/ref)))
        with self.assertRaisesRegex(ValueError, "fundamental"):
            errors(np.ones_like(ref),sim,"P")


if __name__ == "__main__":
    unittest.main()
