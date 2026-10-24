#!/usr/bin/env python3
"""Exact arithmetic, domain, malformed-input, and corruption regressions for F5."""
from __future__ import annotations
import copy
from fractions import Fraction as F
import json
from pathlib import Path
import tempfile
import unittest
import sys
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'code/fe_5'))
import audit_terminal as independent
import construct_terminal as constructor
import verify_terminal as primary


class TerminalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = primary.load((BASE/'data/fe_5.json'))
        cls.by_pair = {(r['k'],r['r']):r for r in cls.data['records']}

    def mutate(self, fn):
        data = copy.deepcopy(self.data)
        fn(data)
        with self.assertRaises(ValueError):
            primary.validate_header_and_domain(data)

    def test_domain_inventory_and_joins(self):
        pairs = primary.required_pairs()
        self.assertEqual(pairs, independent.domain())
        self.assertEqual(len(pairs), 32023)
        self.assertEqual(sum(k == r for k,r in pairs),248)
        self.assertEqual(sum(k == 255 for k,r in pairs),253)
        self.assertEqual({r for k,r in pairs if k == 255},set(range(3,256)))
        for pair in [(80,3),(20,4),(13,5),(11,6),(9,7),(8,8)]:
            self.assertIn(pair,pairs)
        for pair in [(79,3),(19,4),(12,5),(10,6),(8,7),(256,3)]:
            self.assertNotIn(pair,pairs)

    def test_missing_record(self):
        self.mutate(lambda d:d['records'].pop())

    def test_duplicate_record(self):
        self.mutate(lambda d:d['records'].append(d['records'][-1]))

    def test_extra_dimension(self):
        self.mutate(lambda d:d['records'].append(constructor.proposal(79,3)))

    def test_unordered_records(self):
        self.mutate(lambda d:d['records'].reverse())

    def test_wrong_cutoff(self):
        self.mutate(lambda d:d.update(cutoff=257))

    def test_wrong_schema(self):
        self.mutate(lambda d:d.update(schema='forged'))

    def test_nonpositive_denominator(self):
        for value in [0,-1]:
            with self.subTest(value=value):
                self.mutate(lambda d:d.update(root_denominator=value))

    def test_wrong_positive_denominator(self):
        self.mutate(lambda d:d.update(root_denominator=2**49))

    def test_boolean_field(self):
        self.mutate(lambda d:d['records'][0].update(k=True))

    def test_float_field(self):
        self.mutate(lambda d:d['records'][0].update(lo=float(d['records'][0]['lo'])))

    def test_unknown_top_field(self):
        self.mutate(lambda d:d.update(status='PASS'))

    def test_forged_margin_field(self):
        self.mutate(lambda d:d['records'][0].update(margin='positive'))

    def test_missing_row_field(self):
        self.mutate(lambda d:d['records'][0].pop('lo'))

    def test_nonpositive_root(self):
        self.mutate(lambda d:d['records'][0].update(lo=0))

    def test_wide_bracket(self):
        self.mutate(lambda d:d['records'][0].update(hi=d['records'][0]['lo']+5))

    def test_collapsed_bracket(self):
        self.mutate(lambda d:d['records'][0].update(hi=d['records'][0]['lo']))

    def test_lower_sign_recomputed(self):
        row=dict(self.by_pair[(80,3)])
        row['lo'],row['hi']=row['hi']+100,row['hi']+103
        with self.assertRaisesRegex(ValueError,'lower root sign'):
            primary.verify_row(row)

    def test_upper_sign_recomputed(self):
        row=dict(self.by_pair[(80,3)])
        row['lo'],row['hi']=row['lo']-103,row['lo']-100
        with self.assertRaisesRegex(ValueError,'upper root sign'):
            primary.verify_row(row)

    def test_rate_sign_recomputed(self):
        row=constructor.proposal(79,3)
        self.assertLess(primary.root_sign_numerator(79,3,row['lo']),0)
        self.assertGreater(primary.root_sign_numerator(79,3,row['hi']),0)
        with self.assertRaisesRegex(ValueError,'nonnegative terminal'):
            primary.verify_row(row)

    def test_duplicate_json_key(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'bad.json'
            path.write_text('{"cutoff":256,"cutoff":256}')
            with self.assertRaisesRegex(ValueError,'duplicate JSON'):
                primary.load(path)

    def test_nonfinite_json(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'bad.json'
            path.write_text('{"lo":NaN}')
            with self.assertRaisesRegex(ValueError,'non-finite'):
                primary.load(path)

    def test_log_enclosures_against_fraction_series(self):
        for value in [F(1),F(2),F(3),F(255),F(256),F(1,11),F(17,13),F(2**48+451,2**48)]:
            with self.subTest(value=value):
                lower,upper=primary.log_bounds(value.numerator,value.denominator)
                exact_lower,exact_upper=independent.logarithm(value,primary.TERMS)
                self.assertLessEqual(F(lower,primary.SCALE),exact_lower)
                self.assertGreaterEqual(F(upper,primary.SCALE),exact_upper)
        for args in [(0,1),(1,0),(-1,1),(True,1)]:
            with self.subTest(args=args),self.assertRaises(ValueError):
                primary.log_bounds(*args)

    def test_polynomial_implementations(self):
        pairs=[(80,3),(20,4),(13,5),(11,6),(9,7),(8,8),(255,3),(255,255)]
        for k,r in pairs:
            row=self.by_pair[(k,r)]
            for end in ['lo','hi']:
                value=row[end]
                self.assertEqual(primary.root_sign_numerator(k,r,value),independent.horner(k,r,value))
            margin,denominator=primary.verify_row(row)
            self.assertGreater(F(margin,denominator),F(1,10000))

if __name__=='__main__':
    unittest.main(verbosity=2)
