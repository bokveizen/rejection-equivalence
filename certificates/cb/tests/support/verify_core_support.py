"""Exact support checks for manuscript Appendix B.16; standard library only.
This does NOT replay the missing all-dimensional core closure certificates.
Run from this archive's root: python code/verify_core_support.py
"""
from fractions import Fraction as F
from math import comb,isqrt
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
def add(a,b):
    c=[0]*max(len(a),len(b))
    for i,x in enumerate(a):c[i]+=x
    for i,x in enumerate(b):c[i]+=x
    return c
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def power(a,n):
    c=[1]
    for _ in range(n):c=mul(c,a)
    return c
def base_polynomials():
    yield 'scaled_d1',[1,-4,10,-14,8]
    yield 'scaled_d2',[1,-6,21,-39,39,-15]
    for d in range(1,15):
        c=[4*d**d]
        v=mul([0,1],mul(power([1,-1],d),power([2,-3,d+3],2)))
        yield f'R2_d{d}',add(c,[-(d+1)**(d+1)*x for x in v])
def bernstein(c):
    n=len(c)-1
    return [sum(F(c[j]*comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def split(b):
    rows=[b]
    while len(rows[-1])>1:
        a=rows[-1];rows.append([(a[i]+a[i+1])/2 for i in range(len(a)-1)])
    return [r[0] for r in rows],[r[-1] for r in rows[::-1]]
def build_tree(b,depth=0):
    if min(b)>0:return {'leaf':True}
    assert depth<30
    l,r=split(b)
    return {'children':[build_tree(l,depth+1),build_tree(r,depth+1)]}
def verify_tree(b,node):
    if node.get('leaf') is True:
        assert set(node)=={'leaf'} and min(b)>0
        return 1
    assert set(node)=={'children'} and len(node['children'])==2
    l,r=split(b)
    return sum(verify_tree(x,y) for x,y in zip((l,r),node['children']))
def eta_core(a,b,p):
    wx=[F(comb(a,j))*p**j*(1-p)**(a-j) for j in range(a+1)]
    wy=[F(comb(b,j))*p**j*(1-p)**(b-j) for j in range(b+1)]
    return sum(wx[j]*sum(wy[:j]) for j in range(1,a+1))
def key(k,t,q):
    assert 0<q<F(t,k)
    return (F(t,k)/q)**t*(F(k-t,k)/(1-q))**(k-t)
def qj(k,p):return p*(1-p)**k
def verify():
    data=json.loads((ROOT/'data/m2_positive_covers.json').read_text())
    expected=dict(base_polynomials());assert set(data)==set(expected)
    leaves=sum(verify_tree(bernstein(c),data[name]) for name,c in expected.items())
    for a in range(2,90):
        ca=F(comb(2*a,a),4**a);kap=F(2*a)*ca/((a+1)*(1-ca))
        assert a*kap**2>F(81,64)
    # Independently checked rational witnesses for sharpness of onset 48.
    for k,M,p in [(47,46,F(291,500)),(8,8,F(71,100))]:
        kj=key(k,1,qj(k,p))
        for t,sg in [(k-1,-1),(k,1)]:
            a=min(t,M);q=eta_core(a,k-t+a,p)
            assert (key(k,t,q)>kj)-(key(k,t,q)<kj)==sg
    # k=3: bracket the level-two root; both core sizes have strictly
    # positive gaps throughout that entire bracket by a coupling bound.
    k=3;la=F(23267,5000);lb=F(5817,1250)
    lo=la/(k+la);hi=lb/(k+lb)
    for p,sg in [(lo,1),(hi,-1)]:
        q2=p*(1-p)**(k-1)*(1+(k-1)*p)
        assert (key(k,2,q2)>key(k,1,qj(k,p)))-(key(k,2,q2)<key(k,1,qj(k,p)))==sg
    for t in (2,3):
        # gained approvals at hi; lost approvals at lo.
        wx=[F(comb(t,j))*hi**j*(1-hi)**(t-j) for j in range(t+1)]
        wy=[F(comb(k,j))*lo**j*(1-lo)**(k-j) for j in range(k+1)]
        qu=sum(wx[j]*sum(wy[:j]) for j in range(1,t+1))
        assert key(k,t,qu)>F(1001,1000)*key(k,1,qj(k,hi))
    # k=4: level two is already cheaper at p=1/2, so p_P/B<1/2.
    k=4;p=F(1,2);q2=p*(1-p)**(k-1)*(1+(k-1)*p)
    assert key(k,2,q2)<key(k,1,qj(k,p))
    return {'passed':True,'m2_polynomials':len(data),'m2_positive_leaves':leaves,
      'rational_hazard_checks':88,'sharpness_rate_comparisons':4,
      'plus_root_endpoint_checks':2,'k3_core_bracket_covers':2,
      'k4_plus_comparison':1,
      'missing_closure_atlas_and_interval_covers_replayed':False}
if __name__=='__main__':
    assert __debug__,'Assertions must be enabled'
    print(json.dumps(verify(),indent=2))
