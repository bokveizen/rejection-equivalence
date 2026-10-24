#!/usr/bin/env python3
"""Supplementary, deterministic standard-library audit of proof support code.

The finite proof is verify_certificate.py, not this test suite.  These tests
compare the integer interval arithmetic with exact rational calculations,
check logarithms against a separately coded rational series, replay the
reported counterexample, and ensure basic malformed covers are rejected.
"""
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import json
import random
import unittest
import sys
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'code'))
from rigorous import IV, S, logpoint
from predicates import exact_gap, full_gap
from verify_certificate import Verifier, unique_pairs


def rational_log(q, terms=64):
    """Independent exact-rational enclosure of log(q); no fixed-point code."""
    if q <= 0:
        raise ValueError('positive argument required')
    y = q
    e = 0
    while y >= 2:
        y /= 2
        e += 1
    while y < 1:
        y *= 2
        e -= 1

    def series(z):
        total = Q(0)
        power = z
        for j in range(terms):
            total += 2 * power / (2*j+1)
            power *= z*z
        remainder = 2*power / ((2*terms+1)*(1-z*z))
        return total, total + remainder

    l, u = series((y-1)/(y+1))
    c, d = series(Q(1,3))
    return (l+e*c, u+e*d) if e >= 0 else (l+e*d, u+e*c)


def polynomial_multiply(a, b):
    out = [Q(0)] * (len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


class SupportTests(unittest.TestCase):
    def enclosed(self, interval, value):
        self.assertLessEqual(Q(interval.lo, S), value)
        self.assertGreaterEqual(Q(interval.hi, S), value)

    def test_directed_arithmetic_against_exact_fractions(self):
        rng = random.Random(261022)
        for _ in range(200):
            a = Q(rng.randint(-10**9, 10**9), rng.randint(1, 10**9))
            b = Q(rng.randint(-10**9, 10**9) or 1, rng.randint(1, 10**9))
            ai, bi = IV.rational(a.numerator, a.denominator), IV.rational(b.numerator,b.denominator)
            self.enclosed(ai, a)
            self.enclosed(ai+bi, a+b)
            self.enclosed(ai-bi, a-b)
            self.enclosed(ai*bi, a*b)
            self.enclosed(ai/bi, a/b)
            for power in range(5):
                self.enclosed(ai**power, a**power)

    def test_logarithms_against_independent_rational_series(self):
        rng = random.Random(261022)
        ns = [1,2,3,S//2,S-1,S,S+1,2*S-1,2*S,3*S,10*S]
        ns += [rng.randrange(1,1 << rng.randrange(1,257)) for _ in range(90)]
        for n in ns:
            lo, hi = logpoint(n)
            exact_lo, exact_hi = rational_log(Q(n,S))
            self.assertLessEqual(Q(lo,S), exact_lo)
            self.assertGreaterEqual(Q(hi,S), exact_hi)

    def test_analytical_endpoint_integer_inequalities(self):
        five = Q(39,70)*(1+Q(39,80)+Q(39**2,80*90)+Q(39**3,80*90*100)+Q(39**4,80*90*100*110))
        self.assertEqual(five,Q(621311301,616000000))
        self.assertGreater(five,1)
        self.assertLess(7**7*3**132,2**150*2465**7)
        self.assertLess(6**6*8**59,5**5*7**35*15961**6)
        self.assertLess(Q(11,4)**7,Q(256,7)**2)
        p=Q(4,5)
        self.assertEqual(sum(j*(j+1)*p**j for j in range(4))/sum((j+1)*p**j for j in range(4)),Q(1448,821))

    def test_monotonicity_polynomial_coefficients(self):
        for k in range(5,65):
            b=Q(k,2)
            s=[Q(1)]*k
            r=[Q(i+1) for i in range(k)]
            sr=polynomial_multiply(s,r)
            ds=[(i+1)*s[i+1] for i in range(k-1)]
            dr=[(i+1)*r[i+1] for i in range(k-1)]
            a=polynomial_multiply(ds,r)
            c=polynomial_multiply(s,dr)
            diff=[x-y for x,y in zip(a,c)]
            poly=[Q(0)]*(2*k)
            for i,x in enumerate(sr):
                poly[i]+=b*x
                poly[i+1]-=x
            for i,x in enumerate(diff):
                poly[i+1]+=b*x
                poly[i+2]-=b*x
            expected=[]
            for m in range(2*k):
                if m<=k-1:
                    expected.append((m+1)*(b-Q(m,2)))
                elif m<=2*k-2:
                    n=2*k-1-m
                    expected.append(b*(k+1)*n-Q((n+1)*(m+1),2))
                else:
                    expected.append(Q(-k))
            self.assertEqual(poly,expected)

    def test_reported_counterexample(self):
        data=json.loads((BASE/'tests/data/counterexample.json').read_text())
        p=Q(*data['p'])
        gap=exact_gap(data['k'],data['t'],data['M'],p)
        full=full_gap(data['k'],min(data['k'],data['M']),p)
        self.assertEqual([gap.lo,gap.hi,S],data['gap_enclosure_scaled'])
        self.assertEqual([full.lo,full.hi,S],data['full_gap_enclosure_scaled'])
        self.assertLess(Q(gap.hi,S),Q(-29,100))
        self.assertLess(full.hi,0)

    def test_cover_rejects_holes_and_bad_root_signs(self):
        data=json.loads((BASE/'data/eb_shared.json').read_text())
        row=next(r for r in data['intermediate'] if any(len(g['cells'])>1 for g in r['groups']))
        roots={f"{row['k']},{g['lo']}":data['roots'][f"{row['k']},{g['lo']}"] for g in row['groups']}
        reduced={'root_denominator':data['root_denominator'],'roots':roots}
        verifier=Verifier(reduced)
        verifier.verify_roots()
        verifier.verify_groups(row,row['t'])
        bad=deepcopy(row)
        bad['groups'][0]['lo']+=1
        with self.assertRaises(ValueError):
            verifier.verify_groups(bad,bad['t'])
        bad=deepcopy(row)
        group=next(g for g in bad['groups'] if len(g['cells'])>1)
        group['cells'].pop(0)
        with self.assertRaises(ValueError):
            verifier.verify_groups(bad,bad['t'])
        bad=deepcopy(row)
        bad['groups'][-1]['cells'].pop()
        with self.assertRaises(ValueError):
            verifier.verify_groups(bad,bad['t'])
        bad=deepcopy(reduced)
        key=next(iter(bad['roots']))
        _,u=bad['roots'][key]
        bad['roots'][key]=[u,u+1]
        with self.assertRaises(ValueError):
            Verifier(bad).verify_roots()
        with self.assertRaises(ValueError):
            unique_pairs([[4,3],[4,3]],'mutation')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    unittest.main(verbosity=2)
