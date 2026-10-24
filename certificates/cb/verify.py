"""Replay C/B with immutable inputs and external fresh reports."""
import argparse,json,subprocess,sys,time
from pathlib import Path
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent))
from common.integrity import verify_manifest,IDS

def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled; do not use python -O')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report-dir',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    if args.workers<1:parser.error('Positive worker count required')
    out=args.report_dir.resolve()
    if out==BASE.parent or BASE.parent in out.parents:raise ValueError('Reports must be outside certificates/')
    out.mkdir(parents=True,exist_ok=False)
    started=time.perf_counter();report={'status':'RUNNING','comparison':'cb','certificate_ids':IDS['cb'],'steps':[]}
    def run(name,*command):
        tick=time.perf_counter()
        with (out/(name+'.log')).open('w') as log:
            subprocess.run([sys.executable,'-B',*map(str,command)],cwd=BASE,stdout=log,stderr=subprocess.STDOUT,check=True)
        report['steps'].append({'name':name,'seconds':time.perf_counter()-tick})
        print(name,'PASS',flush=True)
    try:
        report['manifest_files_checked']=len(verify_manifest(BASE,comparison='cb'))
        run('all_checks','code/verify_all.py','--report',out/'checks.json')
        checked=json.loads((out/'checks.json').read_text())
        if checked.get('status')!='PASS' or checked.get('certificate_ids')!=IDS['cb']:
            raise ValueError('Incomplete C/B replay')
        report['families']=checked['families'];report['regressions']=checked['regressions']
        report['independent_scope']=checked['independent_scope']
        report['status']='PASS'
    except Exception as exc:
        report.update(status='FAIL',error=str(exc));raise
    finally:
        report['seconds']=time.perf_counter()-started
        (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
