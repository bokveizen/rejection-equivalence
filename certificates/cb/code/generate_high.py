"""Numerical proposal generator: deficit pruning and continuous high-half cover.
No saved numerical value is accepted by the exact verifier.
"""
import math,json,time
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from scipy.optimize import brentq
from generate_lower import crow,D
ROOT=Path(__file__).resolve().parents[1]
DEN=1<<32

def jr(k,p):
    q=p*(1-p)**k
    return -math.log1p(-p)+(-math.log(k*p)+(k-1)*math.log1p(-1/k)-(k-1)*math.log1p(-q))/k

@lru_cache(maxsize=32768)
def eta(a,d,p):return crow(a,a+d,p,p)

def fullgap(k,a,p):return -math.log(eta(a,0,p))-jr(k,p)

def fullbracket(k,a):
    root=brentq(lambda p:fullgap(k,a,p),.5,.999999999,xtol=1e-14)
    n=math.floor(root*DEN)
    return [n-2,n+3]

def gap_lower(k,a,d,lo,hi):return D((k-d)/k,eta(a,d,float(lo)))-jr(k,float(hi))

def positive_tree(k,a,d,lo,hi,depth=0):
    global leaves
    value=gap_lower(k,a,d,lo,hi)
    if value>1e-9:
        leaves+=1;return 0
    if depth>70:raise RuntimeError(('unresolved positive interval',k,a,d,lo,hi,value))
    mid=(lo+hi)/2
    return [positive_tree(k,a,d,lo,mid,depth+1),positive_tree(k,a,d,mid,hi,depth+1)]

@lru_cache(maxsize=None)
def constants(a):
    c=math.comb(2*a,a)/4**a;kap=2*a*c/((a+1)*(1-c))
    return -math.log1p(-kap/2),-math.log(eta(a,0,.8))

if __name__=='__main__':
    st=time.time();records=[];leaves=0;residual=0;brackets=0
    for k in range(48,256):
        for a in range(3,k):
            dm=min(k//2,k-a);lam,A=constants(a)
            H=lambda d:(k-d)*lam-A-1-math.log(k/d)
            cut=dm+1
            if H(dm)>1e-9:
                cut=next(d for d in range(1,dm+1) if H(d)>1e-9)
            bracket=None;trees=[]
            if cut>1:
                bracket=fullbracket(k,a);upper=F(bracket[1],DEN)
                for d in range(1,cut):trees.append(positive_tree(k,a,d,F(1,2),upper))
                residual+=cut-1;brackets+=1
            records.append({'k':k,'a':a,'cut':cut,'bracket':bracket,'trees':trees})
        if k%25==0:print('generated through k',k,'residual',residual,'leaves',leaves,flush=True)
    (ROOT/'data/cb_2.json').write_text(json.dumps({'denominator':DEN,'records':records},separators=(',',':'))+'\n')
    print(json.dumps({'pairs':len(records),'residual_comparisons':residual,'brackets':brackets,'leaves':leaves,'seconds':time.time()-st}))
