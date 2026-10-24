"""Exact high-half finite bridge. Does not import any numerical generator."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import json,time
from exact_interval import I,rat,point,row,jr,divergence
from verify_bounds import require
from rational_exact import rate_sign
ROOT=Path(__file__).resolve().parents[1]

@lru_cache(maxsize=None)
def constants(a):
    c=F(comb(2*a,a),4**a);kap=2*a*c/((a+1)*(1-c))
    lam=-(1-I(kap)/2).log();A=-row(a,a,rat(4,5)).log()
    return lam,A

def full_gap(k,a,p):return -row(a,a,I(p)).log()-jr(k,I(p))

def bracket(k,a,br,den,cap=F(4,5)):
    require(type(br) is list and len(br)==2 and all(type(x) is int for x in br),'malformed full bracket')
    l,u=map(lambda n:F(n,den),br)
    require(F(1,2)<l<u<cap,('full bracket outside domain',k,a))
    require(rate_sign(k,a,0,l)>0,('bad full lower sign',k,a,l))
    require(rate_sign(k,a,0,u)<0,('bad full upper sign',k,a,u))
    return l,u

def pos_tree(k,a,d,l,u,node,depth=0):
    require(depth<=100,'excessive density depth')
    if type(node) is int and node==0:
        eta=row(a,a+d,I(l))
        require(eta.hi < rat(k-d,k).lo, ('row upper endpoint not below quota',k,a,d,l))
        lower=divergence(rat(k-d,k),point(eta.hi))-jr(k,I(u))
        require(lower.lo>0,('positive interval failed',k,a,d,l,u))
        return 1
    require(type(node) is list and len(node)==2,'missing interval child')
    m=(l+u)/2
    return pos_tree(k,a,d,l,m,node[0],depth+1)+pos_tree(k,a,d,m,u,node[1],depth+1)

def verify_high(data=None):
    if data is None:data=json.loads((ROOT/'data/cb_2.json').read_text())
    require(set(data)=={'denominator','records'},'high schema')
    den=data['denominator'];require(type(den) is int and den>0,'invalid denominator')
    expect=[(k,a) for k in range(48,256) for a in range(3,k)]
    records=data['records'];require(type(records) is list and len(records)==len(expect),'high index count')
    leaves=0;residual=0;brackets=0;tails=0
    for rec,(k,a) in zip(records,expect):
        require(set(rec)=={'k','a','cut','bracket','trees'},'high record schema')
        require(type(rec['k']) is int and type(rec['a']) is int and (rec['k'],rec['a'])==(k,a),'omitted/duplicate/unexpected pair')
        dm=min(k//2,k-a);cut=rec['cut']
        require(type(cut) is int and 1<=cut<=dm+1,'invalid deficit cut')
        if cut<=dm:
            lam,A=constants(a)
            for d in set((cut,dm)):
                bound=(k-d)*lam-A-1-rat(k,d).log()
                require(bound.lo>0,('uncertified pruned range',k,a,d))
            tails+=1
        trees=rec['trees'];require(type(trees) is list and len(trees)==cut-1,'missing deficit')
        if cut==1:require(rec['bracket'] is None,'unexpected unused bracket')
        else:
            _,u=bracket(k,a,rec['bracket'],den)
            brackets+=1
            for d,node in enumerate(trees,1):leaves+=pos_tree(k,a,d,F(1,2),u,node)
            residual+=len(trees)
    return {'pairs':len(expect),'pruned_tails':tails,'residual_comparisons':residual,'brackets':brackets,'positive_leaves':leaves,'k_range':[48,255]}

if __name__=='__main__':
    st=time.perf_counter();print(verify_high(),flush=True);print('seconds',time.perf_counter()-st)
