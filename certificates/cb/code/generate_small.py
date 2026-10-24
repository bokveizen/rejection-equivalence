"""Propose first-crossing / attached-tail certificates, not a root atlas."""
import math,json,time
from fractions import Fraction as F
from pathlib import Path
from scipy.optimize import brentq
from generate_high import jr,eta,fullgap,D
ROOT=Path(__file__).resolve().parents[1]
DEN=1<<26
counts={'positive_leaves':0,'negative_leaves':0,'full_first':0,'penultimate_first':0}

def gap(k,a,d,p):return D((k-d)/k,eta(a,d,p))-jr(k,p)

def rootbr(r):
    n=math.floor(r*DEN);return [n-2,n+3]

def cover(k,a,d,l,u,positive,depth=0):
    if positive:value=D((k-d)/k,eta(a,d,float(l)))-jr(k,float(u))
    else:value=jr(k,float(l))-D((k-d)/k,eta(a,d,float(u)))
    if value>1e-11:
        counts['positive_leaves' if positive else 'negative_leaves']+=1;return 0
    if depth>65:raise RuntimeError(('unresolved',k,a,d,l,u,positive,value))
    mid=(l+u)/2
    return [cover(k,a,d,l,mid,positive,depth+1),cover(k,a,d,mid,u,positive,depth+1)]

if __name__=='__main__':
    st=time.time();records=[];early=[]
    for k in range(3,48):
        for M in range(3,k+1):
            h=brentq(lambda p:fullgap(k,M,p),.5,.999999999,xtol=1e-14)
            fb=rootbr(h);fu=F(fb[1],DEN)
            a=min(k-1,M)
            is_partial=(k>=4 and gap(k,a,1,h)<0)
            rec={'k':k,'M':M,'kind':'penultimate' if is_partial else 'full','full_bracket':fb,'root_bracket':None,'positive':[], 'prefix':None,'attachment':None}
            if is_partial:
                th=brentq(lambda p:gap(k,a,1,p),.5,h,xtol=1e-14)
                rb=rootbr(th);lo,up=map(lambda n:F(n,DEN),rb)
                if float(up)>=h:raise RuntimeError(('refine root denominator',k,M,h-th))
                rec['root_bracket']=rb
                rec['prefix']=cover(k,a,1,F(1,2),lo,True)
                rec['attachment']=cover(k,a,1,up,fu,False)
                for t in range(3,k-1):rec['positive'].append(cover(k,min(t,M),k-t,F(1,2),up,True))
                counts['penultimate_first']+=1;early.append([k,M])
            else:
                for t in range(3,k):rec['positive'].append(cover(k,min(t,M),k-t,F(1,2),fu,True))
                counts['full_first']+=1
            records.append(rec)
        if k%10==0:print('through k',k,counts,flush=True)
    (ROOT/'data/cb_3.json').write_text(json.dumps({'denominator':DEN,'records':records},separators=(',',':'))+'\n')
    print(json.dumps({'dimensions':len(records),**counts,'seconds':time.time()-st,'penultimate_dimensions':early}))
