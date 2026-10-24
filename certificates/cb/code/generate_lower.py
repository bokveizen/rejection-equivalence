"""Floating-point proposal search for the entire lower finite bridge.
The checker reconstructs integer ranges and accepts only exact bounds.
"""
import math,json,time
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from scipy.special import gammaln
ROOT=Path(__file__).resolve().parents[1]

@lru_cache(maxsize=32768)
def binweights(n,p):
    z=np.arange(n+1);w=np.exp(gammaln(n+1)-gammaln(z+1)-gammaln(n-z+1)+z*math.log(p)+(n-z)*math.log1p(-p))
    return w/w.sum()

def crow(a,b,pg,pl):
    wx=binweights(a,pg);wy=binweights(b,pl)
    cy=np.cumsum(wy)
    return float(np.dot(wx[1:],cy[np.minimum(np.arange(a),b)]))

def D(x,y):
    if not 0<y<x<=1:return -10-abs(x-y)
    return x*math.log(x/y)+(0 if x==1 else (1-x)*math.log((1-x)/(1-y)))

def quotas(box):
    kl,ku,xl,xu,pl,pu=box
    if kl==ku:
        low=max(3,math.ceil(xl*kl));high=min(kl,math.floor(xu*kl))
        if low>high:return None
        return F(low,kl),F(high,kl)
    low=max(xl,F(3,ku));high=min(xu,F(1))
    return None if low>high else (low,high)

def margin(box,expensive=True):
    kl,ku,xl,xu,pl,pu=box
    qs=quotas(box)
    if qs is None:return 10,3
    if pu<=F(1,ku+1):return 10,2
    xl,xu=map(float,qs);l,h=float(pl),float(pu)
    qu=min(.5,xu/(1+xu),.5*math.exp(-9/8*l*(1-xu)*math.sqrt(kl)))
    eta=min(l*(1-l)**ku,h*(1-h)**ku)
    upper=D(1/kl,eta)
    if kl>=4:upper=min(upper,-math.log1p(-h))
    m=D(xl,qu)-upper
    if m>1e-8 or not expensive:return m,0
    n=math.floor(qs[1]*ku)
    qu=min(qu,crow(n,kl,h,l))
    return D(xl,qu)-upper,1

def split(box,axis):
    l=list(box);r=list(box)
    if axis==0:
        m=(box[0]+box[1])//2;l[1]=m;r[0]=m+1
    else:
        j=2*axis;m=(box[j]+box[j+1])/2;l[j+1]=m;r[j]=m
    return tuple(l),tuple(r)

stats=[0]*4
calls=0

def build(box,depth=0):
    global calls
    calls+=1
    m,code=margin(box)
    if m>1e-8:
        stats[code]+=1;return code
    if depth>85:raise RuntimeError(('unresolved',box,m))
    kl,ku,xl,xu,pl,pu=box
    widths=[(ku-kl)/kl,float((xu-xl)/(xl+F(3,ku))),float((pu-pl)/(pl+F(1,ku)))]
    axes=[a for a in range(3) if widths[a]>=max(widths)/12 and (a or kl<ku)]
    opts=[]
    for a in axes:
        l,r=split(box,a);ml,_=margin(l);mr,_=margin(r)
        # favor any improving child, with a mild worst-child preference
        score=min(ml,mr)+.2*max(ml,mr)
        opts.append((score,a,l,r))
    _,a,l,r=max(opts)
    return [a,build(l,depth+1),build(r,depth+1)]

if __name__=='__main__':
    st=time.time();root=(3,255,F(0),F(1),F(1,256),F(1,2))
    data=build(root)
    (ROOT/'data/cb_1.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    print(json.dumps({'leaves':sum(stats),'simple_binomial_sparse_empty':stats,'nodes':calls,'seconds':time.time()-st}))
