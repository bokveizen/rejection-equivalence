"""Release integration/negative tests, separate from full arithmetic replay."""
from __future__ import annotations
import ast,copy,importlib.util,json,shutil,subprocess,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from common.integrity import IDS,inventory,verify_manifest
from common.write_manifests import write
spec=importlib.util.spec_from_file_location('release_dispatcher',ROOT/'verify.py')
dispatch=importlib.util.module_from_spec(spec);spec.loader.exec_module(dispatch)

class ReleaseTests(unittest.TestCase):
    def test_current_manifests(self):
        self.assertGreater(len(verify_manifest(ROOT)),400)
        for family in IDS:self.assertTrue(verify_manifest(ROOT/family,comparison=family))
    def test_all_and_aliases(self):
        self.assertEqual(dispatch.selected('all'),['cb','eb','fe'])
        self.assertEqual(dispatch.selected('core_baseline'),['cb'])
        self.assertEqual(dispatch.selected('ejr_baseline'),['eb'])
        self.assertEqual(dispatch.selected('ejr_fjr'),['fe'])
        for family in IDS:self.assertEqual(dispatch.selected(family),[family])
    def test_registry_and_single_eb_payload(self):
        registry=json.loads((ROOT/'CERTIFICATE_MAP.json').read_text())
        self.assertEqual([r['id'] for r in registry['families']],[cid for v in IDS.values() for cid in v])
        self.assertEqual({r['data'] for r in registry['families'] if r['comparison']=='eb'},{'eb/data/eb_shared.json'})
        self.assertEqual([p.name for p in (ROOT/'eb/data').iterdir()],['eb_shared.json'])
    def test_no_embedded_proof_documents(self):
        bad=[str(p.relative_to(ROOT)) for p in ROOT.rglob('*') if p.is_file() and p.suffix.lower() in ('.pdf','.tex','.bib','.sty')]
        self.assertEqual(bad,[])
        self.assertFalse(any(p.is_dir() and p.name in ('manuscript','reading','supporting_note') for p in ROOT.rglob('*')))
    def test_acceptance_imports_not_constructors_or_external_packages(self):
        modules=[*list((ROOT/'cb/code').glob('verify*.py')),ROOT/'cb/code/exact_interval.py',ROOT/'cb/code/rational_exact.py',
                 ROOT/'eb/code/verify_certificate.py',ROOT/'eb/code/predicates.py',ROOT/'eb/code/rigorous.py',
                 *[ROOT/'fe/code'/n for n in ('dyadic.py','finite_bridge.py','independent_bridge.py','kernel.py','independent_kernel.py','replay_families.py')],
                 ROOT/'fe/code/fe_4/exact.py',ROOT/'fe/code/fe_4/interval_covers.py',ROOT/'fe/code/fe_5/verify_terminal.py',ROOT/'fe/code/fe_5/audit_terminal.py']
        forbidden=('numpy','scipy','sympy','build_certificate','construct_terminal','generate_')
        for path in modules:
            tree=ast.parse(path.read_text())
            for node in ast.walk(tree):
                names=[n.name for n in node.names] if isinstance(node,ast.Import) else [node.module or ''] if isinstance(node,ast.ImportFrom) else []
                self.assertFalse(any(n.startswith(forbidden) for n in names),(path,names))
    def run_rejected(self,script,args,flags=()):
        with tempfile.TemporaryDirectory() as tmp:
            proc=subprocess.run([sys.executable,'-B',*flags,str(script),*map(str,args)],cwd=tmp,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            self.assertNotEqual(proc.returncode,0,proc.stdout)
            return proc.stdout
    def test_disabled_assertions_public_entrypoints(self):
        for family in ('all','cb','eb','fe'):
            script=ROOT/'verify.py' if family=='all' else ROOT/family/'verify.py'
            args=['--family','all'] if family=='all' else ['--report-dir','/tmp/never-used-optimized-certificate-test']
            self.assertIn('Assertions must be enabled',self.run_rejected(script,args,('-O',)))
    def test_invalid_workers_and_irrelevant_independent_mode(self):
        self.assertIn('Positive worker count',self.run_rejected(ROOT/'verify.py',['--workers','0']))
        self.assertIn('F/E only',self.run_rejected(ROOT/'verify.py',['--family','eb','--all-independent']))
    def test_immutable_and_nonfresh_output(self):
        self.assertIn('outside certificates',self.run_rejected(ROOT/'verify.py',['--output',ROOT/'forbidden']))
        with tempfile.TemporaryDirectory() as tmp:
            self.assertIn('FileExistsError',self.run_rejected(ROOT/'verify.py',['--output',tmp]))
    def test_missing_extra_changed_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);p=root/'input.json';p.write_text('{"value":1}\n');write(root,'eb')
            original=p.read_bytes()
            p.unlink()
            with self.assertRaisesRegex(ValueError,'missing'):verify_manifest(root,comparison='eb')
            p.write_bytes(original);q=root/'unexpected.json';q.write_text('{}')
            with self.assertRaisesRegex(ValueError,'extra'):verify_manifest(root,comparison='eb')
            q.unlink();p.write_text('{"value":2}\n')
            with self.assertRaisesRegex(ValueError,'changed'):verify_manifest(root,comparison='eb')
    def test_wrong_and_duplicate_manifest_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'input').write_text('exact');write(root,'fe')
            p=root/'MANIFEST.json';d=json.loads(p.read_text());d['certificate_ids']=['F/E-1'];p.write_text(json.dumps(d))
            with self.assertRaisesRegex(ValueError,'metadata'):verify_manifest(root,comparison='fe')
            p.write_text('{"schema":1,"schema":2}')
            with self.assertRaisesRegex(ValueError,'duplicate'):verify_manifest(root,comparison='fe')
    def test_nested_manifest_is_bound_by_root(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'eb').mkdir();(root/'eb/MANIFEST.json').write_text('{}');write(root,None)
            (root/'eb/MANIFEST.json').write_text('{"forged":true}')
            with self.assertRaisesRegex(ValueError,'changed'):verify_manifest(root)
    def test_failed_comparison_propagates(self):
        # Intentional synthetic child failure. Refresh only this disposable
        # test fixture's inventories; no production code/data is modified.
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/'certificates';shutil.copytree(ROOT,root,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
            (root/'eb/verify.py').write_text('raise SystemExit(37)\n')
            write(root/'eb','eb');write(root,None)
            out=Path(tmp)/'failed-run'
            proc=subprocess.run([sys.executable,'-B',str(root/'verify.py'),'--family','eb','--output',str(out)],cwd=tmp,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            self.assertNotEqual(proc.returncode,0)
            report=json.loads((out/'summary.json').read_text())
            self.assertEqual(report['status'],'FAIL');self.assertEqual(report['steps'][0]['exit_code'],37)
            self.assertEqual(report['certificate_ids'],IDS['eb'])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    unittest.main(verbosity=2)
