"""Perturb the saved synthetic two-beat export without rerunning any solver."""

import json
from pathlib import Path
import tempfile
import unittest

from audit_cross_periodic import FILES, analyze, audit, read

SAMPLES=Path(__file__).with_name("cross-results")


class CrossPeriodic(unittest.TestCase):
    def setUp(self):
        self.a=read(SAMPLES/FILES[0])
        self.b=read(SAMPLES/FILES[1])
        self.info=json.loads((SAMPLES/FILES[2]).read_text())

    def reject(self,message):
        with self.assertRaisesRegex(ValueError,message):
            analyze(self.a,self.b,self.info)

    def test_saved_pair(self):
        result=audit(SAMPLES)
        recorded=json.loads((SAMPLES/"reconstruction.json").read_text())
        self.assertEqual(result["sha256"],recorded["sha256"])
        self.assertEqual(result["checked_intervals"],79)
        self.assertEqual(result["channels"],126)
        self.assertLess(result["max_domain_error_m3"],1.e-16)
        self.assertLess(result["metadata_gap_m3"],1.e-17)
        self.assertLess(result["max_scaled_change"],.2)

    def test_constant_volume_bias_undetectable_by_only_beat_comparison(self):
        for row in self.a+self.b:
            row["v_artery_area_7"]+=1.e-8
        self.reject("metadata inventory")

    def test_intercell_volume_exchange_at_seam(self):
        # Total system volume and all four interface sums are unchanged.
        for row in self.b:
            row["v_artery_area_3"]+=3.e-10
            row["v_vein_area_4"]-=3.e-10
        self.reject("phase volume budget")

    def test_units_and_law(self):
        self.a[9]["p_aorta"]*=.999
        self.reject("port pressure mismatch")
        self.a[9]["p_aorta"]=self.b[9]["p_aorta"]
        self.a[9]["d0_v_0"]+=.0001
        self.reject("constitutive residual")

    def test_corrupted_terminal_and_velocity(self):
        self.a[20]["q_artery_in"]+=2.e-10
        self.reject("junction flux")
        self.a=read(SAMPLES/FILES[0])
        self.b[23]["v_vein_flow_2"]+=1.e-5
        self.reject("nonperiodic fields")

    def test_fixed_contract(self):
        self.info["relative"]=.02
        self.reject("fixture tolerances")
        self.info["relative"]=.001
        self.info["state_tolerances"][2]=1.
        self.reject("fixture tolerances")
        self.info["inventory_drift_m3"]=float("nan")
        self.reject("invalid solver report")

    def test_channel_contract_and_phases(self):
        body=(SAMPLES/FILES[0]).read_text()
        with tempfile.TemporaryDirectory() as temp:
            out=Path(temp)/"pair.csv"
            for text in [body.replace("p_aorta","unknown"),body.replace("d0_p_1,","d0_p_2,",1),
                         "\n".join(body.splitlines()[:-1]),body+"\n"+body.splitlines()[1]]:
                out.write_text(text)
                with self.assertRaises(ValueError):
                    read(out)


if __name__=="__main__":
    unittest.main()
