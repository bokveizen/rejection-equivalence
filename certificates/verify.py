"""Unified exact replay. All means C/B + E/B + F/E, not two comparisons.
Inputs are copied to scratch. Acceptance does not depend on constructors.
Optional symbolic tools are not run; regressions may test a proposal routine.
"""
from __future__ import annotations
import argparse,hashlib,json,platform,shutil,subprocess,sys,time
from pathlib import Path
from common.integrity import IDS,verify_manifest
ROOT=Path(__file__).resolve().parent
ALIASES={'core_baseline':'cb','ejr_baseline':'eb','ejr_fjr':'fe'}

def selected(value):
    value=ALIASES.get(value,value)
    if value=='all':return list(IDS)
    if value not in IDS:raise ValueError('unknown comparison')
    return [value]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--family',choices=['all',*IDS,*ALIASES],default='all')
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--output',type=Path,default=Path.cwd()/'certificate-replay')
    parser.add_argument('--all-independent',action='store_true',help='Second arithmetic replay of every F/E-1 leaf (not the default).')
    args=parser.parse_args()
    if not __debug__:raise RuntimeError('Assertions must be enabled; do not use python -O')
    if args.workers<1:parser.error('Positive worker count required')
    families=selected(args.family)
    if args.all_independent and 'fe' not in families:parser.error('--all-independent applies to F/E only')
    out=args.output.resolve()
    if out==ROOT or ROOT in out.parents:raise ValueError('Replay output must be outside certificates/')
    files=verify_manifest(ROOT)
    # Stronger than the inherited partial fingerprints: exact file inventory,
    # including every comparison manifest, adapter, test, registry and README.
    for family in families:verify_manifest(ROOT/family,comparison=family)
    out.mkdir(parents=True,exist_ok=False)
    scratch=out/'inputs/certificates'
    shutil.copytree(ROOT,scratch,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    report={'status':'RUNNING','requested_family':args.family,'comparisons':families,
            'certificate_ids':[cid for fam in families for cid in IDS[fam]],'steps':[],
            'python':sys.version,'platform':platform.platform(),'workers':args.workers,
            'manifest_files_checked':len(files),'input_manifest_sha256':hashlib.sha256((ROOT/'MANIFEST.json').read_bytes()).hexdigest(),
            'all_independent_requested':args.all_independent,
            'scope':'Full primary finite replay. Infinite-range joins are in the paper.',
            'independent_scope':{'fe_1':'all structure; all arithmetic' if args.all_independent else 'all structure; 4016 selected arithmetic leaves',
                                 'fe_2_fe_3':'complete stored independent arithmetic','fe_4':'separate complete coverage reconstruction',
                                 'fe_5':'complete independent arithmetic','eb':'constructor-independent, not a second complete verifier'}}
    start=time.perf_counter()
    try:
        for family in families:
            command=[sys.executable,'-B',str(scratch/family/'verify.py'),'--workers',str(args.workers),'--report-dir',str(out/family)]
            if family=='fe' and args.all_independent:command.append('--all-independent')
            tick=time.perf_counter()
            with (out/(family+'.log')).open('w') as log:
                result=subprocess.run(command,cwd=out,stdout=log,stderr=subprocess.STDOUT)
            step={'comparison':family,'certificate_ids':IDS[family],'command':command,
                  'exit_code':result.returncode,'seconds':time.perf_counter()-tick}
            report['steps'].append(step)
            if result.returncode:raise RuntimeError(f'{family} failed with exit code {result.returncode}; see {family}.log')
            child=json.loads((out/family/'summary.json').read_text())
            if child.get('status')!='PASS' or child.get('certificate_ids')!=IDS[family]:
                raise ValueError('Incomplete or misidentified comparison report: '+family)
            step['families']=child['families']
            print(family,'PASS',flush=True)
            (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
        report['status']='PASS'
    except Exception as exc:
        report.update(status='FAIL',error=str(exc));raise
    finally:
        report['seconds']=time.perf_counter()-start
        (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
