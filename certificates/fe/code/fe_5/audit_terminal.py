#!/usr/bin/env python3
"""Second complete F5 arithmetic replay, with independent Horner/Fraction formulas.

This file does not import the constructor or the primary verifier.
It uses rational logarithm sums and tails, not fixed-point term rounding.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import json
from math import comb
from pathlib import Path
import time

D = 2**48


def require(value, message):
    if not value:
        raise ValueError(message)


def domain():
    first = {3:80, 4:20, 5:13, 6:11, 7:9}
    return sorted((k, r) for r in range(3,256)
                  for k in range(first.get(r,r),256))


@lru_cache(maxsize=None)
def binomial_row(r):
    return [comb(r, j) for j in range(r+1)]


def horner(k, r, numerator):
    coefficients = [k * value for value in binomial_row(r)]
    coefficients[0] = -r
    coefficients[1] = r*(k-r)
    value, denominator_power = coefficients[r], 1
    for degree in range(r-1, -1, -1):
        denominator_power *= D
        value = numerator * value + coefficients[degree] * denominator_power
    return value


def series(value: F, terms: int = 24):
    u = (value - 1)/(value + 1)
    require(F(0) <= u <= F(1,3), 'invalid rational log reduction')
    square, power = u*u, u
    total = F(0)
    for index in range(terms):
        total += 2*power/(2*index+1)
        power *= square
    tail = 2*power/((2*terms+1)*(1-square))
    return total, total+tail


@lru_cache(maxsize=1024)
def logarithm(value: F, terms: int = 24):
    value = F(value)
    require(value > 0, 'nonpositive logarithm')
    if value < 1:
        lower, upper = logarithm(1/value, terms)
        return -upper, -lower
    reduced, exponent = value, 0
    while reduced >= 2:
        reduced /= 2
        exponent += 1
    lower, upper = series(reduced, terms)
    lower_two, upper_two = series(F(2), terms)
    return lower+exponent*lower_two, upper+exponent*upper_two


def audit(data):
    require(type(data) is dict and set(data) == {'schema','cutoff','root_denominator','records'},
            'invalid top-level fields')
    require(data['schema'] == 'fe-g4-terminal-v1' and type(data['cutoff']) is int
            and data['cutoff'] == 256 and type(data['root_denominator']) is int
            and data['root_denominator'] == D, 'invalid metadata')
    require(type(data['records']) is list, 'records must be a list')
    observed = []
    for record in data['records']:
        require(type(record) is dict and set(record) == {'k','r','lo','hi'}, 'invalid record')
        require(all(type(v) is int for v in record.values()), 'noninteger record')
        observed.append((record['k'],record['r']))
    require(observed == domain() and len(observed) == 32023, 'incomplete dimension inventory')
    minimum, at = None, None
    for row in data['records']:
        k, r, low, high = (row[key] for key in ['k','r','lo','hi'])
        require(0 < low < high < D and high-low <= 4, 'bad bracket')
        require(horner(k,r,low) < 0 < horner(k,r,high), 'failed independent root signs')
        upper_entropy = logarithm(F(k))[1] - F(k-1,k)*logarithm(F(k-1))[0]
        upper = (upper_entropy + (k+F(r-1,2)-F(1,k))
                 * logarithm(F(D+high,D),16)[1] - logarithm(F(r))[0])
        require(upper < -F(1,10000), f'independent strict margin failed: {(k,r)}')
        if minimum is None or -upper < minimum:
            minimum, at = -upper, [k,r]
    return {'status':'PASS', 'pairs':len(observed), 'root_signs':2*len(observed),
            'strict_terminal_bounds':len(observed), 'arithmetic':'integer Horner signs; Fraction log sums and tails',
            'uniform_certified_margin':'1/10000', 'smallest_margin_pair':at,
            'all_F5_arithmetic_rechecked':True,
            'scope':'Complete independent second arithmetic replay of F5, not F1.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=(Path(__file__).resolve().parents[2]/'data/fe_5.json'))
    parser.add_argument('--report',type=Path)
    args=parser.parse_args()
    def object_hook(pairs):
        result={}
        for key,value in pairs:
            require(key not in result, 'duplicate JSON key')
            result[key]=value
        return result
    def bad_constant(value):
        raise ValueError('nonfinite JSON constant: '+value)
    started=time.perf_counter()
    report=audit(json.loads(args.data.read_text(),object_pairs_hook=object_hook,parse_constant=bad_constant))
    report['seconds']=time.perf_counter()-started
    report['data_sha256']=hashlib.sha256(args.data.read_bytes()).hexdigest()
    text=json.dumps(report,indent=2)+'\n'
    if args.report:
        args.report.parent.mkdir(parents=True,exist_ok=True)
        args.report.write_text(text)
    print(text,end='')

if __name__=='__main__':
    main()
