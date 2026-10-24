"""Additional F/E-2/3 metadata and F/E-4 no-gap/no-overlap tests."""
from __future__ import annotations
import copy,importlib.util,json,sys,unittest
from pathlib import Path
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'code'))
import kernel,independent_kernel
spec=importlib.util.spec_from_file_location('fe_driver',BASE/'code/replay_families.py')
driver=importlib.util.module_from_spec(spec);spec.loader.exec_module(driver)

class CoverageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.exclusion=json.loads((BASE/'data/fe_4/exclusion_k4_M3.json').read_text())
        cls.kernel=json.loads((BASE/'data/fe_3.json').read_text())
    def test_valid_exclusion_structure(self):
        self.assertEqual(driver.exclusion_coverage((4,3),self.exclusion),len(self.exclusion['records']))
    def test_exclusion_hole_and_overlap(self):
        bad=copy.deepcopy(self.exclusion);bad['records'].pop(0)
        with self.assertRaises(ValueError):driver.exclusion_coverage((4,3),bad)
        bad=copy.deepcopy(self.exclusion);bad['records'].append(copy.deepcopy(bad['records'][0]))
        with self.assertRaises(ValueError):driver.exclusion_coverage((4,3),bad)
    def test_exclusion_metadata_and_endpoint(self):
        for key,value in [('k',5),('M',4),('kind','forged'),('domain',['0','1'])]:
            bad=copy.deepcopy(self.exclusion);bad[key]=value
            with self.assertRaises(ValueError):driver.exclusion_coverage((4,3),bad)
    def test_exclusion_unknown_type_path_and_count(self):
        for key,value in [('path','2'),('t',99),('reference',0)]:
            bad=copy.deepcopy(self.exclusion);bad['records'][0][key]=value
            with self.assertRaises(ValueError):driver.exclusion_coverage((4,3),bad)
        bad=copy.deepcopy(self.exclusion);bad['nodes']+=1
        with self.assertRaises(ValueError):driver.exclusion_coverage((4,3),bad)
    def test_kernel_metadata_precision_and_constraint(self):
        for key,value in [('bits',127),('N_min',21),('degree',18),('kappa','0'),('root',[['0','1/4'],['0','1'],['-2','2']])]:
            bad=copy.deepcopy(self.kernel);bad['meta'][key]=value
            with self.assertRaises(ValueError):kernel.verify(bad)
    def test_kernel_missing_and_malformed_tokens(self):
        for tokens in ([],[True],[99],[1]):
            bad=copy.deepcopy(self.kernel);bad['tokens']=tokens
            with self.assertRaises(ValueError):kernel.verify(bad)
    def test_constrained_boundary_not_strictly_exterior(self):
        from fractions import Fraction as F
        # alpha=epsilon(1-epsilon)u^2=0 must not be discarded as alpha>1/20.
        box=((F(0),F(0)),(F(0),F(0)),(F(0),F(0)))
        with self.assertRaisesRegex(ValueError,'constrained boundary'):independent_kernel.leaf(box,-2)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    unittest.main(verbosity=2)
