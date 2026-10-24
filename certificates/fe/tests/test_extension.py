#!/usr/bin/env python3
"""Round-two exact arithmetic, coverage, and corruption regressions.

The tests are auxiliary checks, not substitutes for the written infinite-domain
proof or the all-leaf replay. All numerical acceptance uses integers/Fractions.
"""
from __future__ import annotations
import copy, importlib.util, json, random, sys, tempfile, unittest
from fractions import Fraction as F
from math import comb
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE/'code'))
sys.path.insert(0, str(BASE.parent))
import finite_bridge as primary
import independent_bridge as independent
import dyadic
spec = importlib.util.spec_from_file_location('family_driver', BASE/'code/replay_families.py')
driver = importlib.util.module_from_spec(spec); spec.loader.exec_module(driver)
S = dyadic.S


def log_bounds(q: F, terms: int = 180) -> tuple[F,F]:
    """Independent rational atanh series with a geometric remainder."""
    if q <= 0: raise ValueError('positive argument required')
    a=0
    while q >= 2: q/=2; a+=1
    while q < 1: q*=2; a-=1
    def series(z):
        v=z; out=F(0)
        for j in range(terms): out+=2*v/(2*j+1); v*=z*z
        return out, out+2*v/((2*terms+1)*(1-z*z))
    lo,hi=series((q-1)/(q+1)); l2,h2=series(F(1,3))
    return (lo+a*l2,hi+a*h2) if a>=0 else (lo+a*h2,hi+a*l2)


class ExtensionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.small=json.loads((BASE/'data/fe_1/k008.json').read_text())
        cls.large=json.loads((BASE/'data/fe_1/k255.json').read_text())

    def test_complete_inventory(self):
        self.assertGreater(driver.integrity(),248)
        files=sorted((BASE/'data/fe_1').glob('*.json'))
        self.assertEqual([p.name for p in files],[f'k{k:03}.json' for k in range(8,256)])
        self.assertEqual(sum(k-primary.rmin(k)+1 for k in range(8,256)),32023)

    def test_cutoff_and_root_metadata(self):
        for k in (7,256,512,1024):
            with self.assertRaises(ValueError): primary.metadata(k)
        for field,value in [('k',254),('bits',127),('root_r',[4,255]),('root_t',[3,254]),('root_p',['1/256','255/256'])]:
            bad=copy.deepcopy(self.large);bad['meta'][field]=value
            with self.assertRaises(ValueError): primary.verify(255,bad)
            with self.assertRaises(ValueError): list(independent.leaves(255,bad))

    def test_missing_and_extra_dimension(self):
        # Stub only the hash stage to isolate the separate dimension guard.
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); folder=root/'data/fe_1';folder.mkdir(parents=True)
            for k in range(8,256): (folder/f'k{k:03}.json').touch()
            with patch.object(driver,'BASE',root), patch('common.integrity.verify_manifest',return_value={}):
                (folder/'k255.json').unlink()
                with self.assertRaisesRegex(ValueError,'bridge dimension'): driver.integrity()
                (folder/'k255.json').touch();(folder/'k256.json').touch()
                with self.assertRaisesRegex(ValueError,'bridge dimension'): driver.integrity()

    def test_missing_branch(self):
        bad=copy.deepcopy(self.large);bad['tokens']=bad['tokens'][:1]
        with self.assertRaises(ValueError): primary.verify(255,bad)
        with self.assertRaises(ValueError): list(independent.leaves(255,bad))

    def test_trailing_and_noninteger_tokens(self):
        for extra in ([1],[True],[0]):
            bad=copy.deepcopy(self.small);bad['tokens']+=extra
            with self.assertRaises(ValueError): primary.verify(8,bad)
            with self.assertRaises(ValueError): list(independent.leaves(8,bad))
        bad=copy.deepcopy(self.large);bad['tokens'][0]=True
        with self.assertRaises(ValueError): primary.verify(255,bad)
        with self.assertRaises(ValueError): list(independent.leaves(255,bad))

    def test_forged_success_and_false_margin(self):
        bad=copy.deepcopy(self.large)
        bad['tokens']=[-1];bad['stats']={'leaves':1,'depth':0,'methods':[1,0,0,0,0]}
        # The full root is not certified by the dense-ray method.
        with self.assertRaisesRegex(ValueError,'uncertified leaf'): primary.verify(255,bad)
        with self.assertRaises(ValueError): independent.inequality(255,primary.root(255),1)
        bad=copy.deepcopy(self.large);bad['minimum_margin']='1';bad['status']='PASS'
        with self.assertRaises(ValueError): primary.verify(255,bad)

    def test_altered_counts(self):
        bad=copy.deepcopy(self.small);bad['stats']['leaves']+=1
        with self.assertRaises(ValueError): primary.verify(8,bad)
        with self.assertRaises(ValueError): list(independent.leaves(8,bad))

    def test_packing_budget_and_bad_coefficients(self):
        self.assertEqual(primary.DIGIT,34)
        self.assertLess(256*S*S,1<<(8*primary.DIGIT))
        for a,b in [([S+1],[1]),([-1],[1]),([S]*257,[S]*257)]:
            with self.assertRaises(ValueError): primary.convolution(a,b,True)
        # Maximal admissible inputs attain the stated coefficient envelope.
        self.assertEqual(primary.convolution([S]*256,[S]*256,False),[S]*511)
        with patch.object(primary,'DIGIT',32):
            with self.assertRaisesRegex(ValueError,'carry budget'): primary.convolution([S],[S],True)

    def test_packed_against_schoolbook(self):
        rng=random.Random(261022)
        for n,m in [(1,256),(3,254),(64,192),(128,128),(256,256)]:
            # Small coefficients avoid saturation hiding differences.
            a=[rng.randrange(S//1000) for _ in range(n)]
            b=[rng.randrange(S//1000) for _ in range(m)]
            raw=[0]*(n+m-1)
            for i,x in enumerate(a):
                for j,y in enumerate(b): raw[i+j]+=x*y
            for upper in (False,True):
                expected=[min(S,dyadic.up(v,S) if upper else v//S) for v in raw]
                self.assertEqual(primary.convolution(a,b,upper),expected)

    def test_new_range_binomial_enclosures(self):
        ps=(F(0),F(1,256),F(1,4),F(3,4),F(255,256),1-F(1,256*2**26),F(1))
        for n in (128,192,255):
            for p in ps:
                lo,hi,cl,ch=primary.point(n,p); cumulative=F(0)
                for i in range(n+1):
                    exact=comb(n,i)*p**i*(1-p)**(n-i);cumulative+=exact
                    self.assertLessEqual(F(lo[i],S),exact);self.assertGreaterEqual(F(hi[i],S),exact)
                    self.assertLessEqual(F(cl[i],S),cumulative);self.assertGreaterEqual(F(ch[i],S),cumulative)
                self.assertEqual(cumulative,1)

    def test_atom_interval_extrema(self):
        L,H=F(1,256),F(1,4);n=255;lo,hi=primary.atoms(n,L,H)
        for i in range(n+1):
            for p in (L,H,max(L,min(H,F(i,n)))):
                exact=comb(n,i)*p**i*(1-p)**(n-i)
                self.assertLessEqual(F(lo[i],S),exact);self.assertGreaterEqual(F(hi[i],S),exact)

    def test_log_remainder_and_signed_normalization(self):
        self.assertLess(2*F(1,3)**97/(97*(1-F(1,9))),F(1,S))
        for q in (F(1,S),F(1,256),F(255,256),F(1),F(2),F(5),F(2)**255,F(3,2)*2**100):
            got=dyadic.I(q).log();lo,hi=log_bounds(q)
            self.assertLessEqual(F(got.lo,S),lo);self.assertGreaterEqual(F(got.hi,S),hi)

    def test_exact_new_scalar_margins(self):
        c=F(29,25)
        self.assertLess(c*c,2);self.assertLess(c*c/3,F(9,16))
        self.assertGreater(3*c/4-3*c*c/64,F(4,5))
        for q,lo,hi in [(F(2),F(2,3),F(7,10)),(F(3),F(1),F(11,10)),(F(5),F(3,2),F(17,10)),(F(4,3),F(2,7),F(1,3))]:
            a,b=log_bounds(q);self.assertGreater(a,lo);self.assertLess(b,hi)
        self.assertGreater(F(4,5)*11-1-7,F(0))
        self.assertGreater(F(44,5)-F(31,10)-3-F(1,100),F(0))
        self.assertGreater(12-F(73,10)-3-F(1,100),F(0))
        self.assertLess(F(1,255)+F(1,254),F(1,100))
        self.assertGreater(F(4,3)-F(11,160)-F(1,4),1)

    def test_independent_extreme_new_leaves(self):
        # Additional independently chosen checks, separate from the default audit.
        for k in (128,192,255):
            data=json.loads((BASE/f'data/fe_1/k{k:03}.json').read_text())
            chosen={}
            for rec in independent.leaves(k,data):
                index,box,method,depth=rec
                if method not in chosen or (box[1],-box[2],depth)>(chosen[method][1][1],-chosen[method][1][2],chosen[method][3]):chosen[method]=rec
            for _,box,method,_ in chosen.values(): independent.inequality(k,box,method)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(ExtensionTests)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    report={'status':'PASS' if result.wasSuccessful() else 'FAIL','tests':result.testsRun,
            'failures':len(result.failures),'errors':len(result.errors),
            'scope':'exact scalar, expanded-range arithmetic, structural-corruption and selected independent-leaf regressions'}
    print(json.dumps(report,indent=2))
    raise SystemExit(0 if result.wasSuccessful() else 1)
