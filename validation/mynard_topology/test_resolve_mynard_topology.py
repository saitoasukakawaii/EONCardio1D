import copy
import unittest
from resolve_mynard_topology import resolve


def vessel(i,name,ins,outs,section='Systemic Arteries'):
    return dict(id=i,row=i+10,section=section,abbreviation=name,multiplicity=1,
                inlet_tokens=ins,outlet_tokens=outs)


def data(v,b=()):
    return {'vessels':v,'beds':list(b),'source_sha256':{'source':'fixture'}}


class TopologyTests(unittest.TestCase):
    def test_reciprocal_alias(self):
        v=[vessel(1,'RSub(I)',[],['RVertl']),vessel(2,'RVert',['RSub(I)'],[])]
        r=resolve(data(v));self.assertEqual(len(r['alias_corrections']),1)
        self.assertEqual(len(r['reciprocal_edges']),1);self.assertEqual(len(r['partial_junctions']),1)
        self.assertFalse(r['runnable'])
        v[1]['inlet_tokens']=[]
        r=resolve(data(v));self.assertEqual(len(r['unresolved_tokens']),1);self.assertFalse(r['reciprocal_edges'])
    def test_unprefixed_bed_is_not_explicit(self):
        v=[vessel(1,'A',[],['VB:Chest']),vessel(2,'V',['Chest'],[],'Systemic Veins')]
        r=resolve(data(v,[dict(id=1,abbreviation='Chest')]))
        self.assertEqual(r['bed_ports'][0]['upstream_vessel_outlets'],[1])
        self.assertEqual(r['bed_ports'][0]['downstream_vessel_inlets'],[])
        self.assertEqual(r['unprefixed_bed_candidates'][0]['vessel_id'],2)
    def test_valve_not_shorted(self):
        v=[vessel(1,'LVot',['Left Ventricle'],['AorticValve','AoRt']),vessel(2,'AoRt',['LVot'],[])]
        r=resolve(data(v));self.assertEqual(len(r['valve_mediated_edges']),1)
        self.assertEqual(len(r['partial_junctions']),0)
    def test_one_sided_not_unioned(self):
        r=resolve(data([vessel(1,'A',[],['B']),vessel(2,'B',[],[])]))
        self.assertEqual(len(r['one_sided_edges']),1);self.assertFalse(r['partial_junctions'])
    def test_coronary_templates_not_allocated(self):
        r=resolve(data([vessel(1,'A',[],['VB:LVmyo1']),vessel(2,'V',['VB:LVmyo1'],[])],
                       [dict(id=i,abbreviation='LVmyo') for i in (19,20,21)]))
        c=r['coronary_instances'][0];self.assertTrue(c['paired']);self.assertFalse(c['allocation_resolved'])
    def test_duplicate_vessels_rejected(self):
        with self.assertRaises(ValueError):resolve(data([vessel(1,'A',[],[]),vessel(2,'A',[],[])]))

if __name__=='__main__':unittest.main()
