"""Independent complete kernel replay: Fraction arithmetic rounded at 96 bits.
Imports neither the primary interval engine nor its polynomial construction.
"""
import json,time
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
BASE=Path(__file__).resolve().parents[1];U=2**96
class R:
    __slots__=('a','b')
    def __init__(self,a,b=None):
        a=F(a);b=a if b is None else F(b)
        self.a=F((a.numerator*U)//a.denominator,U)
        self.b=F(-((-b.numerator*U)//b.denominator),U)
        if self.a>self.b:raise ValueError('interval order')
    @staticmethod
    def c(a):return a if isinstance(a,R) else R(a)
    def __add__(a,b):b=R.c(b);return R(a.a+b.a,a.b+b.b)
    __radd__=__add__
    def __neg__(a):return R(-a.b,-a.a)
    def __sub__(a,b):return a+-R.c(b)
    def __rsub__(a,b):return R.c(b)+-a
    def __mul__(a,b):
        b=R.c(b);v=[a.a*b.a,a.a*b.b,a.b*b.a,a.b*b.b];return R(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=R.c(b)
        if b.a<=0<=b.b:raise ValueError('zero denominator')
        return a*R(1/b.b,1/b.a)
    def sq(a):return R(0 if a.a<=0<=a.b else min(a.a*a.a,a.b*a.b),max(a.a*a.a,a.b*a.b))

def finite():
    data=json.loads((BASE/'data/fe_2.json').read_text())
    if set(data)!={'kind','r_min','r_max','records'} or (data['kind'],data['r_min'],data['r_max'])!=('homogeneous-kernel-v1',3,20):raise ValueError('finite metadata')
    required=[(r,v) for r in range(3,21) for v in range(r)]
    if [(d['r'],d['v']) for d in data['records']]!=required:raise ValueError('finite coverage')
    n=0
    for d in data['records']:
        r,v=d['r'],d['v'];g=[0]*(r+1)
        for i in range(v+1):
            for j in range(r-v):
                c=comb(r,i)*comb(r,v+1+j);g[i+j]+=10*c;g[i+j+1]+=7*c
        g[v]-=10*(r-v)*comb(r,v)**2;g[v+1]-=10*(r-v)*comb(r,v)**2
        c=[sum(g[l]*3**(r-l)*comb(r-l,a-l) for l in range(a+1)) for a in range(r+1)]
        if c!=[int(x) for x in d['coefficients']] or min(c)<0 or c[-1]<=0:raise ValueError('coefficient discrepancy')
        n+=len(c)
    return len(required),n

def leaf(box,tag):
    e,u,z=[R(*x) for x in box];lo,hi=box[0]
    alpha=R(lo*(1-lo),hi*(1-hi))*u.sq()
    if tag==-2:
        if alpha.a<=F(1,20):raise ValueError('excluded constrained boundary')
        return
    if alpha.a>F(1,20):raise ValueError('mislabeled leaf')
    alpha=R(alpha.a,min(alpha.b,F(1,20)))
    pref=(1-e/R(10))*(1-e)*(1+e*u.sq()-z*e*u)
    h0,h1=R(1),z;sm=R(1)+z.sq()/2;den=R(1)
    if (pref*sm-(1+alpha)).a>0:return
    for l in range(1,19):
        h0,h1=h1,(z-l*(1-2*e)*u)*h1-l*(1-(l-1)*alpha)*h0
        den=den*(1-l*alpha)
        term=h1.sq()/(factorial(l+2)*den)
        sm=R(sm.a+term.a)
        if (pref*sm-(1+alpha)).a>0:return
    raise ValueError(('independent Bessel sign failed',box))

def bessel():
    d=json.loads((BASE/'data/fe_3.json').read_text())
    meta={'kind':'full-weight-bessel-v1','bits':128,'N_min':20,'degree':19,'kappa':'1/10','root':[['0','1/4'],['0','43/40'],['-2','2']]}
    if set(d)!={'meta','stats','tokens'} or d['meta']!=meta:raise ValueError('Bessel metadata')
    root=tuple((F(a),F(b)) for a,b in meta['root']);stack=[(root,0)]
    stats={'leaves':0,'outside':0,'depth':0};i=0
    while stack:
        box,depth=stack.pop()
        if i>=len(d['tokens']):raise ValueError('missing leaf')
        t=d['tokens'][i];i+=1
        if type(t) is not int:raise ValueError('token type')
        if t in (1,2,3):
            if depth>=70:raise ValueError('depth')
            j=t-1;a,b=box[j];m=(a+b)/2;l=list(box);r=list(box);l[j]=(a,m);r[j]=(m,b)
            stack.append((tuple(r),depth+1));stack.append((tuple(l),depth+1))
        elif t in (-1,-2):
            leaf(box,t);stats['leaves']+=1;stats['outside']+=(t==-2);stats['depth']=max(stats['depth'],depth)
        else:raise ValueError('malformed tree')
    if i!=len(d['tokens']) or stats!=d['stats']:raise ValueError('exhaustive coverage/count')
    return stats
if __name__=='__main__':
    start=time.time();a,b=finite();out={'finite_polynomials':a,'finite_coefficients':b,'bessel':bessel(),'arithmetic':'Fraction-rounded-96-bit','seconds':time.time()-start}
    print(json.dumps(out,indent=2),flush=True)
