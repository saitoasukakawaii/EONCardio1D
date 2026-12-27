"""Small deterministic checks. No source PDF, network download or solver required."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import reymond_sources as src
from reymond_network import BRANCHES, END
from reymond_audit import check_series
from reymond_study import cases
from reymond_spectral import periodic


class Reymond(unittest.TestCase):
    @staticmethod
    def raster(tag):
        x0,x1,axis,lo,hi,_,_,_,_=src.PANELS[tag]
        image=np.full((987,946),255,dtype=np.uint8)
        image[[lo,hi],axis-4:axis-1]=0
        image[lo-5,round(x0):round(x1)+1]=0
        return image

    def test_aortic_callout_and_radial_volunteer_do_not_enter_trace(self):
        for tag,col,y in (("4A",310,231),("4F",733,864)):
            with self.subTest(tag=tag):
                img=self.raster(tag)
                expected=src.measure(img,tag)[0]
                img[y:y+2,col:col+9]=0
                actual=src.measure(img,tag)[0]
                np.testing.assert_array_equal(actual,expected)
                self.assertEqual(np.ptp(actual),0.)

    def test_bad_ink(self):
        for defect in ("line","gap","seam"):
            img=self.raster("4A")
            if defect=="line":
                img[244,294:301]=0
            if defect=="gap":
                img[:,208:212]=255
            if defect=="seam":
                img[290:310,311:321]=255
                img[303,311:321]=0
            with self.assertRaisesRegex(ValueError,"separated strokes|coverage|discontinuity"):
                src.measure(img,"4A")

    def test_pairing_from_text(self):
        from unittest.mock import patch
        lines=["Ascending 1 1 5 29.4 29.3 5.46 0.05"]
        for j in range(2,40):
            lines.append(f"Test {j}/{j+38} 50/51 4 († c) 3 1.2/1.3 0.1"+
                         (" 10 11" if j<=24 else ""))
        for j in range(78,104):
            lines.append(("ICA distal" if j==103 else "Origin 2")+
                         f" {j} 1.2 3 3 1.1 0.13"+(" 20 22" if j==103 else ""))
        with patch.object(src,"lines",side_effect=[lines[:-1],lines[-1:]]):
            table=src.table2(None)
        self.assertEqual(table[1],[5.,29.4,29.3,5.46,.05,0.,0.])
        self.assertEqual(table[40],[51.,4.,3.,1.3,.1,10.,11.])
        self.assertEqual(table[103][-2:],[20.,22.])

    def test_figure_2(self):
        from collections import Counter
        children=[v for seq in BRANCHES.values() for v in seq]
        self.assertEqual(sorted(children),list(range(1,104)))
        degree=Counter(k for j,lst in BRANCHES.items() for v in lst for k in (j,END.get(v,v)))
        self.assertEqual(len(degree),100)
        self.assertEqual(sum(n==1 for n in degree.values()),48)
        self.assertEqual(END,{20:6,62:60,63:61,77:69})
        self.assertEqual(len(dict(cases())),69)

    def test_published_local_inventory(self):
        from verify_reymond import verify
        result=verify()
        self.assertEqual(result,dict(run_count=194,cycles=3680,steps=4060000,rejected=5,fixed=1))

    def test_mixed_mesh_plans(self):
        import reymond_methods as methods
        import reymond_m2 as m2
        import reymond_fields as fields
        import reymond_reflection as reflection
        for module,n in ((methods,76),(m2,26),(fields,18),(reflection,10)):
            config=list(module.cases())
            self.assertEqual(len(config),n)
            self.assertEqual(len(dict(config)),n)
            self.assertLessEqual(getattr(module,"AREA_TRIALS",set()),set(dict(config)))

    def test_junction_adjustment_only_on_one_parent(self):
        import reymond_reflection as m
        def vessel(key,i,j,r):
            return dict(label=key,sn=i,tn=j,D=.003/133.322368,Rp=r,Rd=r)
        # Two paths from 1 rejoin at 2. Test only the split, excluding the merge.
        vessels=[vessel("v1",0,1,.005),vessel("v2",1,2,.003),
                 vessel("v3",1,2,.001),vessel("v4",2,3,.003)]
        node,=list(m.branches(vessels))
        self.assertEqual(node["node"],1)
        self.assertAlmostEqual(node["gamma"],15./35.)
        self.assertLess(node["minimum"],node["gamma"])
        self.assertGreater(node["maximum"],node["gamma"])
        self.assertAlmostEqual(node["matched_factor"],2.5)
        for v in vessels[1:3]:
            v["Rp"]*=np.sqrt(node["area_factor"])
        self.assertAlmostEqual(m.coefficient(vessels[0],vessels[1:3]),.0999)

    def test_radial_reference_dc(self):
        q=np.full(32,-1.e-6)
        r=.002
        base=np.pi*r*r
        tau,f,creep=periodic(q,np.full_like(q,1.1*base),r,.13,.8,1050.,.004)
        np.testing.assert_allclose(tau,-4.*.004*q/(r*base),rtol=1.e-12)
        np.testing.assert_allclose(f,4.*q*q/(3.*base),rtol=1.e-12)
        np.testing.assert_allclose(creep,.1*base*.13*np.log(.41/.00081),rtol=1.e-12)

    def test_rejection_does_not_count_partial_files(self):
        from reymond_study import rejected
        with TemporaryDirectory() as tmp:
            path=Path(tmp)
            (path/"case.json").write_text("{}")
            (path/"run.log").write_text("Simulation failed: Reymond cycle 4 step 739: "
                                        "invalid Reymond area or compliance at station 369\n")
            out=path/"results"
            out.mkdir()
            self.assertEqual(set(rejected(path,{}, "test")["sha256"]),{"case.json","run.log"})
            (out/"cycles.csv").touch()
            with self.assertRaisesRegex(ValueError,"unexpected output"):
                rejected(path,{}, "test")

    def test_cycle_stop(self):
        cfg=dict(solver=dict(max_cycles=20,min_cycles=3,cycle_tolerance=.001))
        limits="junction_m3_s mass_m3_s wk3_m3_s heart_m3_s momentum_Pa head_Pa inventory_m3_s"
        rows=[]
        for i in range(1,5):
            row={k:0. for k in limits.split()}
            row.update(cycle=i,min_area_ratio=.9,mean_iterations=2,max_iterations=3,
                       p_peak_change=1.e-5 if i>1 else "",
                       q_peak_change=.01 if i==2 else (1.e-4 if i>2 else ""))
            rows.append(row)
        with TemporaryDirectory() as folder:
            def run():
                with (Path(folder)/"cycles.csv").open("w") as f:
                    w=csv.DictWriter(f,fieldnames=list(rows[0]))
                    w.writeheader()
                    w.writerows(rows)
                return check_series(Path(folder),cfg)
            self.assertEqual(len(run()),4)
            rows[1]["q_peak_change"]=1.e-5
            with self.assertRaisesRegex(ValueError,"stopping rule"):
                run()
            rows[1]["q_peak_change"]=.01
            for row in rows:
                value="" if row["cycle"]==1 else 1.e-6
                row.update(area_peak_change=value,stress_peak_change=value,flux_peak_change=value)
            cfg["solver"]["field_tolerance"]=1.e-5
            self.assertEqual(len(run()),4)
            rows[-2]["flux_peak_change"]=1.e-3
            with self.assertRaisesRegex(ValueError,"stopping rule"):
                run()
            rows[-2]["flux_peak_change"]=1.e-6
            rows[1]["mass_m3_s"]=.1
            with self.assertRaisesRegex(ValueError,"residual"):
                run()


if __name__=="__main__":
    unittest.main()
