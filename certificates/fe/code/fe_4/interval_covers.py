"""Generate or independently replay exact continuum exclusion certificates.
The verifier uses rational monomial interval bounds and rational KL keys.
No sampled or floating-point sign is used. Domain endpoints are justified
analytically by the sparse theorem and the new dense theorem.
"""
import argparse,json,time,os
from fractions import Fraction as F
from exact import *

def interval(k,path):
    L=F(1,k+1);U=1-F(1,k)
    for bit in path:
        m=(L+U)/2
        if bit=='0':U=m
        elif bit=='1':L=m
        else:raise ValueError('Invalid path')
    return L,U

def prove_node(k,M,L,U,types):
    cache={}; jl,_=monomial_bounds(k+1,1,L,U)
    el,_=row_bounds(k,k,min(k,M),k,L,U,cache)
    refs=[(1,jl,key(1,k,jl)),(k,el,key(k,k,el))]
    passed=[];unproved=[]
    for t,b in types:
        _,q=row_bounds(k,t,min(t,M),b,L,U,cache)
        success=None
        if 0<q<F(t,k):
            for s,v,kv in refs:
                if t==s:
                    ok=q<v
                else:ok=key(t,k,q)>kv
                if ok:success=s;break
        if success is None:unproved.append((t,b))
        else:passed.append((t,b,success))
    return passed,unproved

def generate(k,M,maxdepth=45):
    initial=[(t,b) for t in range(3,k+1) for b in range(2,t)]
    stack=[('',initial)];records=[];start=time.time();nodes=0
    while stack:
        path,types=stack.pop();L,U=interval(k,path)
        passed,left=prove_node(k,M,L,U,types)
        records.extend([dict(t=t,beta=b,path=path,reference=s) for t,b,s in passed])
        nodes+=1
        if left:
            if len(path)>=maxdepth:
                raise RuntimeError(f'Uncertified k={k} M={M} path={path}, types={left}')
            stack.append((path+'1',left));stack.append((path+'0',left))
    return dict(kind='rational-interval-cover-v1',k=k,M=M,domain=[strF(F(1,k+1)),strF(1-F(1,k))],records=records,nodes=nodes,seconds=time.time()-start)

def verify(data):
    k,M=data['k'],data['M'];check_parameters(k,M)
    assert data['kind']=='rational-interval-cover-v1'
    expected={(t,b):[] for t in range(3,k+1) for b in range(2,t)}
    bynode={}
    for rec in data['records']:
        typ=(rec['t'],rec['beta']);assert typ in expected
        expected[typ].append(rec['path']);bynode.setdefault(rec['path'],[]).append(rec)
    for typ,paths in expected.items():
        paths=sorted(paths)
        assert all(not b.startswith(a) for a,b in zip(paths,paths[1:])),(typ,'overlap')
        assert sum((F(1,2**len(path)) for path in paths),F(0))==1,(typ,'uncovered')
    for path,rs in bynode.items():
        L,U=interval(k,path);cache={}
        for rec in rs:
            t,b,s=rec['t'],rec['beta'],rec['reference'];assert s in (1,k)
            _,q=row_bounds(k,t,min(t,M),b,L,U,cache)
            v=monomial_bounds(k+1,1,L,U)[0] if s==1 else row_bounds(k,k,min(k,M),k,L,U,cache)[0]
            assert 0<q<F(t,k)
            assert compare(t,k,q,s,v)>0,(k,M,rec)
    return True

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--k',type=int);ap.add_argument('--M',type=int);ap.add_argument('--output');ap.add_argument('--check')
    a=ap.parse_args()
    if a.check:
        with open(a.check) as f:d=json.load(f)
        verify(d);print('PASS',a.check,flush=True)
    else:
        d=generate(a.k,a.M)
        if a.output:
            with open(a.output,'w') as f:json.dump(d,f,separators=(',',':'))
        print('CERTIFIED',a.k,a.M,len(d['records']),'pieces',d['nodes'],'nodes',round(d['seconds'],2),'s',flush=True)
