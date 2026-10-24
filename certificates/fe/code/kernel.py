"""Exact replacement certificates for the full-envelope crossing theorem.
Finite polynomials r=3..20; full-weight Bessel cover for r>=21.
"""
import argparse,json,time
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
from dyadic import I,S,BITS
BASE=Path(__file__).resolve().parents[1]
META={'kind':'full-weight-bessel-v1','bits':128,'N_min':20,'degree':19,'kappa':'1/10',
      'root':[['0','1/4'],['0','43/40'],['-2','2']]}
ROOT=tuple((F(a),F(b)) for a,b in META['root'])

def coefficients(r,v):
    a=[comb(r,i) for i in range(v+1)];b=[comb(r,v+1+i) for i in range(r-v)]
    ab=[0]*r
    for i,x in enumerate(a):
        for j,y in enumerate(b):ab[i+j]+=x*y
    g=[10*(ab[i] if i<r else 0)+7*(ab[i-1] if i else 0) for i in range(r+1)]
    g[v]-=10*(r-v)*comb(r,v)**2;g[v+1]-=10*(r-v)*comb(r,v)**2
    h=[g[r-i]*3**i for i in range(r+1)]
    for i in range(r-1,-1,-1):
        for j in range(i,r):h[j]+=h[j+1]
    return g,h[::-1]

def finite(generate=False):
    path=BASE/'data/fe_2.json';records=[]
    for r in range(3,21):
        for v in range(r):
            _,c=coefficients(r,v)
            if min(c)<0 or c[-1]<=0:raise ValueError(('coefficient sign',r,v))
            records.append({'r':r,'v':v,'coefficients':[str(x) for x in c]})
    data={'kind':'homogeneous-kernel-v1','r_min':3,'r_max':20,'records':records}
    if generate:path.write_text(json.dumps(data,separators=(',',':'))+'\n')
    elif json.loads(path.read_text())!=data:raise ValueError('finite kernel data mismatch')
    return {'polynomials':len(records),'coefficients':sum(len(x['coefficients']) for x in records)}

def assess(box):
    e,u,z=(I(a,b) for a,b in box);el,eh=box[0]
    alpha=I(el*(1-el),eh*(1-eh))*u.square();cap=I(F(1,20))
    if alpha.lo>cap.hi:return -2,S
    alpha=I(alpha.lo,min(alpha.hi,cap.hi),True)
    pref=(1-e/10)*(1-e)*(1+e*u.square()-z*e*u)
    h0,h1=I(1),z;lower=I(1)+z.square()/2;den=I(1)
    gap=(pref*lower-(1+alpha)).lo
    if gap>0:return -1,gap
    for ell in range(1,19):
        h0,h1=h1,(z-ell*(1-2*e)*u)*h1-ell*(1-(ell-1)*alpha)*h0
        den=den*(1-ell*alpha)
        if den.lo<=0:raise ValueError('Bessel denominator enclosure')
        term=h1.square()/(den*factorial(ell+2))
        lower=I(lower.lo+term.lo,raw=True)
        gap=(pref*lower-(1+alpha)).lo
        if gap>0:return -1,gap
    return 0,gap

def split(box,d):
    a,b=box[d];m=(a+b)/2;l=list(box);r=list(box);l[d]=(a,m);r[d]=(m,b)
    return tuple(l),tuple(r)

def generate():
    tokens=[];stats={'leaves':0,'outside':0,'depth':0};start=time.time();nodes=0
    def visit(box,depth,result=None):
        nonlocal nodes
        nodes+=1
        if nodes%1000==0:print('NODES',nodes,'leaves',stats['leaves'],'seconds',round(time.time()-start,2),flush=True)
        method,gap=assess(box) if result is None else result
        if method:
            tokens.append(method);stats['leaves']+=1;stats['outside']+=(method==-2);stats['depth']=max(stats['depth'],depth);return
        if depth>=70:raise ValueError(('depth exhausted',box))
        trials=[]
        for dim in range(3):
            l,r=split(box,dim);a,b=assess(l),assess(r)
            score=min(a[1],0)+min(b[1],0)
            width=(box[dim][1]-box[dim][0])/(ROOT[dim][1]-ROOT[dim][0])
            trials.append((score,width,-dim,l,r,a,b))
        _,_,nd,l,r,a,b=max(trials,key=lambda x:x[:3]);tokens.append(1-nd)
        visit(l,depth+1,a);visit(r,depth+1,b)
    visit(ROOT,0)
    data={'meta':META,'stats':stats,'tokens':tokens}
    (BASE/'data/fe_3.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    print(json.dumps({'operation':'generation','seconds':time.time()-start,**stats}),flush=True)
    return data

def verify(data=None):
    if data is None:data=json.loads((BASE/'data/fe_3.json').read_text())
    if set(data)!={'meta','stats','tokens'} or data['meta']!=META:raise ValueError('Bessel metadata mismatch')
    tokens=data['tokens'];pos=0;stats={'leaves':0,'outside':0,'depth':0};margin=None
    def visit(box,depth):
        nonlocal pos,margin
        if pos>=len(tokens):raise ValueError('omitted tree child')
        token=tokens[pos];pos+=1
        if type(token) is not int:raise ValueError('noninteger token')
        if token in (1,2,3):
            if depth>=70:raise ValueError('excessive tree depth')
            l,r=split(box,token-1);visit(l,depth+1);visit(r,depth+1)
        elif token in (-1,-2):
            method,gap=assess(box)
            if method!=token:raise ValueError(('leaf sign',box,token,method))
            stats['leaves']+=1;stats['outside']+=(token==-2);stats['depth']=max(stats['depth'],depth)
            if token==-1:margin=gap if margin is None else min(margin,gap)
        else:raise ValueError('malformed tree token')
    visit(ROOT,0)
    if pos!=len(tokens) or stats!=data['stats']:raise ValueError('coverage/count mismatch')
    return {**stats,'minimum_recomputed_margin':str(F(margin,S))}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');ap.add_argument('--finite-only',action='store_true');a=ap.parse_args();start=time.time()
    print(json.dumps({'finite_kernel':finite(a.generate)}),flush=True)
    if not a.finite_only:
        if a.generate:generate()
        print(json.dumps({'bessel_replay':verify(),'total_seconds':time.time()-start}),flush=True)
