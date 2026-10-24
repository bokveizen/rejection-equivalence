"""Recompute the three C/B families and separately identified regressions."""
import argparse,json,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tests'))
sys.path.insert(0,str(ROOT.parent))
from common.integrity import verify_manifest

def fingerprint_inputs():
    files=verify_manifest(ROOT,comparison='cb')
    if {p.name for p in (ROOT/'data').iterdir() if p.is_file()}!={'cb_1.json','cb_2.json','cb_3.json'}:
        raise ValueError('missing or unexpected C/B family')
    return {'files':len(files)}

def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled; -O is not accepted')
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--report',type=Path,required=True)
    args=parser.parse_args();start=time.perf_counter()
    from verify_auxiliary import verify_supplied_support,verify_plus_points,verify_kernel_tests
    from verify_bounds import verify_compact,verify_scalars,verify_lower
    from verify_high import verify_high
    from verify_small import verify_small
    from test_rejections import verify_rejections
    report={'status':'RUNNING','comparison':'cb','certificate_ids':['C/B-1','C/B-2','C/B-3'],
            'families':{},'regressions':{},'steps':[],
            'scope':'Complete stored C/B finite comparisons; analytical joins are required.',
            'arithmetic':'Python integers/Fractions; outward dyadics at 384 bits',
            'independent_scope':'Exact endpoint reconstructions and auxiliary regressions, not a second full independent replay.'}
    checks=[('manifest',fingerprint_inputs),('supplied_support',verify_supplied_support),
            ('auxiliary_plus_ordering',verify_plus_points),('arithmetic_tests',verify_kernel_tests),
            ('written_scalar_regressions',verify_scalars),('compact_domains',verify_compact),
            ('C/B-1',verify_lower),('C/B-2',verify_high),('C/B-3',verify_small),
            ('invalid_certificate_tests',verify_rejections)]
    try:
        for name,fn in checks:
            tick=time.perf_counter();result=fn()
            report['families' if name.startswith('C/B-') else 'regressions'][name]=result
            report['steps'].append({'name':name,'seconds':time.perf_counter()-tick})
            print(json.dumps({'event':'component_pass','component':name,'result':result}),flush=True)
        report['status']='PASS'
    except Exception as exc:
        report.update(status='FAIL',error=str(exc));raise
    finally:
        report['seconds']=time.perf_counter()-start
        args.report.write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
