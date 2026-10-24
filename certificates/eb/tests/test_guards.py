"""Extra E/B guards without relying on a complete replay's saved PASS flag."""
from __future__ import annotations
import copy,json,sys,unittest
from pathlib import Path
from unittest.mock import patch
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'code'))
from verify_certificate import Verifier,unique_pairs

class GuardTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=json.loads((BASE/'data/eb_shared.json').read_text())
        cls.row=next(r for r in cls.data['intermediate'] if any(len(g['cells'])>1 for g in r['groups']))
        cls.reduced={'root_denominator':cls.data['root_denominator'],'roots':{f"{cls.row['k']},{g['lo']}":cls.data['roots'][f"{cls.row['k']},{g['lo']}"] for g in cls.row['groups']}}
    def verifier(self):
        v=Verifier(self.reduced);v.verify_roots();return v
    def test_wrong_schema_cutoff_and_precision(self):
        for key,value in [('schema','forged'),('cutoff',255),('arithmetic_bits',127)]:
            d=copy.deepcopy(self.data);d[key]=value
            with self.assertRaises(ValueError):Verifier(d).run()
    def test_wrong_root_grid_and_collapsed_bracket(self):
        d=copy.deepcopy(self.reduced);d['root_denominator']*=2
        with self.assertRaises(ValueError):Verifier(d).verify_roots()
        d=copy.deepcopy(self.reduced);key=next(iter(d['roots']));d['roots'][key][1]=d['roots'][key][0]
        with self.assertRaises(ValueError):Verifier(d).verify_roots()
    def test_density_overlap_and_bad_method(self):
        d=copy.deepcopy(self.row);d['groups'][0]['cells'].insert(0,d['groups'][0]['cells'][0])
        with self.assertRaises(ValueError):self.verifier().verify_groups(d,d['t'])
        d=copy.deepcopy(self.row);d['groups'][0]['cells'][0][2]='PASS'
        with self.assertRaises(ValueError):self.verifier().verify_groups(d,d['t'])
    def test_zero_margin_is_not_strictly_positive(self):
        v=self.verifier()
        with patch('verify_certificate.gap_lower',return_value=0):
            with self.assertRaisesRegex(ValueError,'nonpositive leaf'):v.verify_groups(self.row,self.row['t'])
    def test_duplicate_pair_is_rejected(self):
        with self.assertRaises(ValueError):unique_pairs([[56,3],[56,3]],'mutation')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    unittest.main(verbosity=2)
