"""Exact, exhaustive input inventories. Hashes are not mathematical certificates."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path

IDS={'cb':['C/B-1','C/B-2','C/B-3'],'eb':['E/B-1','E/B-2','E/B-3'],
     'fe':['F/E-1','F/E-2','F/E-3','F/E-4','F/E-5']}

def strict_object(pairs):
    out={}
    for key,value in pairs:
        if key in out:raise ValueError('duplicate JSON key: '+key)
        out[key]=value
    return out

def load_json(path):
    def bad_constant(value):raise ValueError('non-finite JSON constant: '+value)
    return json.loads(Path(path).read_text(),object_pairs_hook=strict_object,parse_constant=bad_constant)

def inventory(root):
    root=Path(root).resolve();out={}
    for path in sorted(root.rglob('*')):
        if '__pycache__' in path.parts or path.suffix=='.pyc':continue
        if path.is_symlink():raise ValueError('symlink is not an immutable release input: '+str(path))
        if not path.is_file() or path==root/'MANIFEST.json':continue
        out[path.relative_to(root).as_posix()]=hashlib.sha256(path.read_bytes()).hexdigest()
    return out

def verify_manifest(root,comparison=None):
    if not __debug__:raise RuntimeError('Assertions must be enabled; do not use python -O')
    root=Path(root).resolve();manifest=load_json(root/'MANIFEST.json')
    expected_ids=IDS.get(comparison,[i for v in IDS.values() for i in v])
    if (set(manifest)!={'schema','comparison','certificate_ids','source_commits','files'}
        or manifest['schema']!='certificate-inputs-v1'
        or manifest['comparison']!=(comparison or 'all')
        or manifest['certificate_ids']!=expected_ids):
        raise ValueError('wrong manifest metadata or family registry')
    files=manifest['files']
    if not isinstance(files,dict):raise ValueError('manifest file map required')
    for name,digest in files.items():
        p=Path(name)
        if p.is_absolute() or '..' in p.parts or not isinstance(digest,str) or len(digest)!=64:
            raise ValueError('invalid manifest record')
    actual=inventory(root)
    if actual!=files:
        missing=sorted(set(files)-set(actual));extra=sorted(set(actual)-set(files))
        changed=sorted(p for p in actual.keys()&files.keys() if actual[p]!=files[p])
        raise ValueError(f'input manifest mismatch: missing={missing[:6]}, extra={extra[:6]}, changed={changed[:6]}')
    return actual
