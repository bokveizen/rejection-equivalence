#!/usr/bin/env python3
"""Reconstruct the retained M=2 certificate using its supplied exact generator.
This driver is not imported by any verifier. It writes a separate output file,
then checks structural identity with the retained supplied certificate.
"""
import argparse,json,runpy
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    env=runpy.run_path(str(ROOT/'tests/support/verify_core_support.py'))
    data={name:env['build_tree'](env['bernstein'](coef)) for name,coef in env['base_polynomials']()}
    args.output.write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
    supplied=json.loads((ROOT/'tests/data/m2_positive_covers.json').read_text())
    if data!=supplied:raise RuntimeError('Generated cover differs structurally; do not assume replay')
    print(json.dumps({'generated_polynomials':len(data),'structurally_identical_to_supplied':True,'output':str(args.output)}))
