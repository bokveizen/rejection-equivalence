"""Replay E/B with immutable inputs and external fresh reports."""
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
    started=time.perf_counter();report={'status':'RUNNING','comparison':'eb','certificate_ids':IDS['eb'],'steps':[]}
    def run(name,*command):
        tick=time.perf_counter()
        with (out/(name+'.log')).open('w') as log:
            subprocess.run([sys.executable,'-B',*map(str,command)],cwd=BASE,stdout=log,stderr=subprocess.STDOUT,check=True)
        report['steps'].append({'name':name,'seconds':time.perf_counter()-tick})
        print(name,'PASS',flush=True)
    try:
        report['manifest_files_checked']=len(verify_manifest(BASE,comparison='eb'))
        run('all_checks','code/verify_certificate.py',BASE/'data/eb_shared.json','--report',out/'checks.json')
        run('support_regressions','tests/test_certificate_support.py')
        checked=json.loads((out/'checks.json').read_text())
        expected={'finite_intermediate_pairs':31626,'global_entropy_pairs':30741,'interval_intermediate_pairs':885,
                  'attachment_rows':252,'attachment_integer_pairs':256,'outsider_groups':1689,
                  'density_leaves':20128,'root_brackets_verified':30787,'penultimate_root_tests':30700}
        if checked.get('status')!='PASS' or any(checked.get(key)!=value for key,value in expected.items()):
            raise ValueError('Incomplete E/B replay or count mismatch')
        report['families']={'E/B-1':{key:checked[key] for key in ('finite_intermediate_pairs','global_entropy_pairs','interval_intermediate_pairs')},
                            'E/B-2':{'penultimate_root_tests':checked['penultimate_root_tests']},
                            'E/B-3':{'attachment_rows':checked['attachment_rows'],'attachment_integer_pairs':checked['attachment_integer_pairs']}}
        report['shared_counts']={key:checked[key] for key in ('outsider_groups','density_leaves','root_brackets_verified')}
        report['independent_scope']='Constructor-independent exact verifier plus auxiliary independent arithmetic tests; no second complete E/B verifier.' 
        report['status']='PASS'
    except Exception as exc:
        report.update(status='FAIL',error=str(exc));raise
    finally:
        report['seconds']=time.perf_counter()-started
        (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
