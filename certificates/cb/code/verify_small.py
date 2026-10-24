"""Exact first-crossing and attached-tail certificates, k=3,...,47."""
from pathlib import Path
from fractions import Fraction as F
import json,time
from exact_interval import I,rat,point,row,jr,divergence,gap_derivative
from verify_bounds import require
from rational_exact import rate_sign
from verify_high import bracket,full_gap,pos_tree
ROOT=Path(__file__).resolve().parents[1]

def gap(k,a,d,p):return divergence(rat(k-d,k),row(a,a+d,I(p)))-jr(k,I(p))

def neg_tree(k,a,d,l,u,node,depth=0):
    require(depth<=100,'excessive attachment depth')
    if type(node) is int and node==0:
        eta=row(a,a+d,I(u))
        require(0 < eta.lo < rat(k-d,k).lo, ('invalid row lower endpoint',k,a,d,u))
        upper=divergence(rat(k-d,k),point(eta.lo))-jr(k,I(l))
        require(upper.hi<0,('attachment interval not strictly negative',k,a,d,l,u))
        return 1
    require(type(node) is list and len(node)==2,'missing attachment child')
    m=(l+u)/2
    return neg_tree(k,a,d,l,m,node[0],depth+1)+neg_tree(k,a,d,m,u,node[1],depth+1)

def verify_small(data=None):
    if data is None:data=json.loads((ROOT/'data/cb_3.json').read_text())
    require(set(data)=={'denominator','records'},'small schema')
    den=data['denominator'];require(type(den) is int and den>0,'bad denominator')
    expect=[(k,M) for k in range(3,48) for M in range(3,k+1)]
    records=data['records'];require(type(records) is list and len(records)==len(expect),'small dimensions missing/extra')
    stats={'dimensions':len(expect),'full_first':0,'penultimate_first':0,'positive_leaves':0,'negative_leaves':0,'simple_root_intervals':0}
    schema={'k','M','kind','full_bracket','root_bracket','positive','prefix','attachment'}
    for rec,(k,M) in zip(records,expect):
        require(set(rec)==schema,'small record schema')
        require(type(rec['k']) is int and type(rec['M']) is int and (rec['k'],rec['M'])==(k,M),'small index omitted/duplicate/unexpected')
        _,fu=bracket(k,M,rec['full_bracket'],den,F(1))
        kind=rec['kind'];require(kind in ('full','penultimate'),'undecided first size')
        nodes=rec['positive'];require(type(nodes) is list,'invalid positive list')
        if kind=='full':
            require(rec['root_bracket'] is None and rec['prefix'] is None and rec['attachment'] is None,'unexpected full-first fields')
            require(len(nodes)==k-3,'missing partial size')
            for t,node in zip(range(3,k),nodes):stats['positive_leaves']+=pos_tree(k,min(t,M),k-t,F(1,2),fu,node)
            stats['full_first']+=1
        else:
            require(k>=4,'impossible penultimate first')
            a=min(k-1,M);rb=rec['root_bracket']
            require(type(rb) is list and len(rb)==2 and all(type(x) is int for x in rb),'malformed penultimate bracket')
            l,u=map(lambda x:F(x,den),rb)
            require(F(1,2)<l<u<fu<1,'penultimate bracket ordering')
            require(rate_sign(k,a,1,l)>0 and rate_sign(k,a,1,u)<0,('incorrect penultimate endpoint signs',k,M))
            require(rate_sign(k,M,0,u)>0,('full mechanism tied too early',k,M))
            band=I(I(l).lo,I(u).hi,raw=True)
            require(gap_derivative(k,a,1,band).hi<0,('non-simple or unisolated first root',k,M))
            require(len(nodes)==k-4,'missing nonfirst partial size')
            for t,node in zip(range(3,k-1),nodes):stats['positive_leaves']+=pos_tree(k,min(t,M),k-t,F(1,2),u,node)
            stats['positive_leaves']+=pos_tree(k,a,1,F(1,2),l,rec['prefix'])
            stats['negative_leaves']+=neg_tree(k,a,1,u,fu,rec['attachment'])
            stats['penultimate_first']+=1;stats['simple_root_intervals']+=1
    return stats

if __name__=='__main__':
    st=time.perf_counter();print(verify_small(),flush=True);print('seconds',time.perf_counter()-st)
