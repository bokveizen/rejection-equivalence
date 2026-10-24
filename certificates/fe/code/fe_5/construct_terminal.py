#!/usr/bin/env python3
"""Propose F5 brackets numerically, then publish only after exact verification.

Numerical bisection is a construction heuristic, never a proof.  The verifier
reconstructs the entire domain, root signs and strict rate inequalities.
No packed convolutions, inherited precision limits, or F1 data are changed.
"""
from __future__ import annotations
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def first_outsider(k):
    # Independent generator description of the finite candidate domain.
    for lower_k, lower_r in [(80,3), (20,4), (13,5), (11,6), (9,7), (8,8)]:
        if k >= lower_k:
            return lower_r
    raise ValueError('k below finite domain')


def proposal(k, r):
    low, high = 1.0 / (k-1), 4.0 / (3*k)
    for _ in range(64):
        midpoint = (low + high) / 2
        if midpoint in (low, high):
            break
        value = k * math.expm1(r * math.log1p(midpoint)) - r - r*r*midpoint
        if value < 0:
            low = midpoint
        else:
            high = midpoint
    center = math.floor((1 << 48) * (low + high) / 2)
    return {'k': k, 'r': r, 'lo': center - 1, 'hi': center + 2}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=(Path(__file__).resolve().parents[2]/'data/fe_5.json'))
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    data = {'schema': 'fe-g4-terminal-v1', 'cutoff': 256,
            'root_denominator': 1 << 48,
            'records': [proposal(k, r) for k in range(8,256)
                        for r in range(first_outsider(k),k+1)]}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as directory:
        draft = Path(directory) / 'terminal_roots.json'
        draft.write_text(json.dumps(data, separators=(',', ':')) + '\n')
        command = [sys.executable, '-B', str(Path(__file__).with_name('verify_terminal.py')),
                   '--data', str(draft)]
        if args.report:
            command += ['--report', str(args.report)]
        subprocess.run(command, check=True)
        args.output.write_bytes(draft.read_bytes())
    print('Published exact-verified finite terminal data:', args.output)

if __name__ == '__main__':
    main()
