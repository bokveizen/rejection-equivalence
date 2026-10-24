#!/usr/bin/env python3
"""Exact F5 terminal-root verification; no floating-point arithmetic or dependencies.

The required domain is reconstructed here, not read from a saved PASS flag.
All logarithms have proved, directed integer bounds; all root signs are exact.
"""
from __future__ import annotations
import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sys
import time

SCHEMA = 'fe-g4-terminal-v1'
CUTOFF = 256
DENOMINATOR = 1 << 48
BITS = 128
SCALE = 1 << BITS
TERMS = 24


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def strict_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, 'duplicate JSON key: ' + key)
        result[key] = value
    return result


def load(path: Path):
    def bad_constant(value):
        raise ValueError('non-finite JSON constant: ' + value)
    return json.loads(path.read_text(), object_pairs_hook=strict_object,
                      parse_constant=bad_constant)


def required_pairs():
    """Independent union of the six rays and the triangular r>=8 domain."""
    pairs = {(k, r) for r, first in [(3, 80), (4, 20), (5, 13), (6, 11), (7, 9)]
             for k in range(first, CUTOFF)}
    pairs.update((k, r) for k in range(8, CUTOFF) for r in range(8, k + 1))
    return sorted(pairs)


def root_sign_numerator(k: int, r: int, numerator: int) -> int:
    """DENOMINATOR**r * P(numerator/DENOMINATOR), exactly."""
    power = 1 << (48 * r)
    return (k * ((DENOMINATOR + numerator) ** r - power)
            - r * power - r * r * numerator * (1 << (48 * (r - 1))))


def ceil_div(numerator: int, denominator: int) -> int:
    return -(-numerator // denominator)


def log_mantissa(numerator: int, denominator: int):
    """SCALE times log(n/d), for 1 <= n/d <= 2.

    u=(n-d)/(n+d).  Truncate 2*sum u^(2j+1)/(2j+1).
    Every term is rounded down; adding TERMS units covers their errors.
    The tail is <= 2*u^(2TERMS+1)/((2TERMS+1)*(1-u*u)).
    """
    require(0 < denominator <= numerator <= 2 * denominator, 'bad log mantissa')
    u_num, u_den = numerator - denominator, numerator + denominator
    if u_num == 0:
        return 0, 0
    square_num, square_den = u_num * u_num, u_den * u_den
    power_num, power_den = u_num, u_den
    total = 0
    for index in range(TERMS):
        total += (2 * SCALE * power_num) // ((2 * index + 1) * power_den)
        power_num *= square_num
        power_den *= square_den
    tail_num = 2 * SCALE * power_num * square_den
    tail_den = (2 * TERMS + 1) * power_den * (square_den - square_num)
    return total, total + TERMS + ceil_div(tail_num, tail_den)


@lru_cache(maxsize=1024, typed=True)
def log_bounds(numerator: int, denominator: int = 1):
    """Directed log enclosure for every positive rational numerator/denominator."""
    require(type(numerator) is int and type(denominator) is int,
            'integer log arguments required')
    require(numerator > 0 and denominator > 0, 'positive log arguments required')
    if numerator < denominator:
        lower, upper = log_bounds(denominator, numerator)
        return -upper, -lower
    exponent = max(0, numerator.bit_length() - denominator.bit_length())
    while numerator < (denominator << exponent):
        exponent -= 1
    while numerator >= (denominator << (exponent + 1)):
        exponent += 1
    lower, upper = log_mantissa(numerator, denominator << exponent)
    lower_two, upper_two = log_mantissa(2, 1)
    return lower + exponent * lower_two, upper + exponent * upper_two


def validate_header_and_domain(data):
    require(type(data) is dict, 'top-level object required')
    require(set(data) == {'schema', 'cutoff', 'root_denominator', 'records'},
            'unexpected or missing top-level fields')
    require(data['schema'] == SCHEMA, 'wrong schema')
    require(type(data['cutoff']) is int and data['cutoff'] == CUTOFF, 'wrong cutoff')
    require(type(data['root_denominator']) is int
            and data['root_denominator'] == DENOMINATOR, 'wrong root denominator')
    require(type(data['records']) is list, 'records must be a list')
    observed = []
    for row in data['records']:
        require(type(row) is dict and set(row) == {'k', 'r', 'lo', 'hi'},
                'wrong record fields')
        require(all(type(row[key]) is int for key in row), 'integer record fields required')
        k, r, low, high = (row[key] for key in ['k', 'r', 'lo', 'hi'])
        require(8 <= k < CUTOFF and 3 <= r <= k, 'record dimension out of range')
        require(0 < low < high < DENOMINATOR and high - low <= 4, 'bad root bracket')
        observed.append((k, r))
    expected = required_pairs()
    require(len(expected) == 32023, 'internal finite-domain inventory error')
    require(observed == expected, 'missing, duplicated, extra, or unordered dimensions')
    return expected


def verify_row(row):
    k, r, low, high = (row[key] for key in ['k', 'r', 'lo', 'hi'])
    require(root_sign_numerator(k, r, low) < 0, f'lower root sign failed: {(k,r)}')
    require(root_sign_numerator(k, r, high) > 0, f'upper root sign failed: {(k,r)}')
    # 2*k times B(k,r,H), using upper bounds for positive coefficients
    # and lower bounds for negative coefficients.  Division by SCALE is implicit.
    upper = (2 * k * log_bounds(k)[1]
             - 2 * (k - 1) * log_bounds(k - 1)[0]
             + (2 * k * k + k * (r - 1) - 2)
             * log_bounds(DENOMINATOR + high, DENOMINATOR)[1]
             - 2 * k * log_bounds(r)[0])
    require(upper < 0, f'nonnegative terminal upper bound: {(k,r)}')
    return -upper, 2 * k * SCALE


def verify_document(data):
    pairs = validate_header_and_domain(data)
    minimum = None
    minimum_pair = None
    for row in data['records']:
        margin = verify_row(row)
        if minimum is None or margin[0] * minimum[1] < minimum[0] * margin[1]:
            minimum, minimum_pair = margin, [row['k'], row['r']]
    require(minimum[0] * 10000 > minimum[1], 'uniform finite margin failed')
    from fractions import Fraction
    return {'status': 'PASS', 'schema': SCHEMA, 'cutoff': CUTOFF,
            'pairs': len(pairs), 'root_signs': 2 * len(pairs),
            'strict_terminal_bounds': len(pairs), 'arithmetic': 'exact integers; outward logarithmic series',
            'log_scale_bits': BITS, 'log_terms': TERMS,
            'smallest_certified_margin': str(Fraction(*minimum)),
            'smallest_margin_pair': minimum_pair, 'uniform_certified_margin': '1/10000',
            'boundary_pairs': [[80,3], [20,4], [13,5], [11,6], [9,7], [8,8]],
            'saturated_pairs': sum(k == r for k, r in pairs),
            'last_finite_size_pairs': sum(k == CUTOFF-1 for k, r in pairs),
            'scope': 'All finite terminal pairs; the k>=256 tail requires the written proof.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=(Path(__file__).resolve().parents[2]/'data/fe_5.json'))
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    started = time.perf_counter()
    report = verify_document(load(args.data))
    report.update(seconds=time.perf_counter() - started,
                  data_sha256=hashlib.sha256(args.data.read_bytes()).hexdigest())
    text = json.dumps(report, indent=2) + '\n'
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(text)
    print(text, end='')

if __name__ == '__main__':
    main()
