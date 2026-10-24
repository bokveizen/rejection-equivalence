"""Floating-point search ONLY. Certificate acceptance is verify_all.py's job."""
import json,math,time
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def D(x,y):
    if not 0<y<x<=1:return -10-abs(x-y)
    return x*math.log(x/y)+(0 if x==1 else (1-x)*math.log((1-x)/(1-y)))
def psi_mu(mu):return mu-math.log(mu)+mu*math.exp(-mu)-1

def compact_margin(box):
    xl,xu,ml,mu=map(float,box);s=math.sqrt(xu);c=(1-s)**2
    opt=min(mu,max(ml,1/(1-xu))) if xu<1 else mu
    U=min(xu/(1+xu),.5,s*math.exp(-ml*c),xu*mu*math.exp(-ml*c),
          xu*mu*math.exp(min(700,-ml+2/3*xu*mu*mu)),
          opt*(1+xu)/(opt*(1+xu)+(opt*(1-xu)+1)**2))
    V=min(-math.log1p(-mu/256),(max(psi_mu(ml),psi_mu(mu))+(mu*mu+2)/256)/256)
    return D(xl,U)-V

def large_margin(box):
    xl,xu=map(float,box);s=math.sqrt(xu)
    U=min(xu/(1+xu),.5,s*math.exp(-64*(1-s)**2),64*(1+xu)/(64*(1+xu)+(64*(1-xu)+1)**2))
    return D(xl,U)-math.log(4/3)

def children(box,axis):
    b=list(box);j=2*axis;m=(b[j]+b[j+1])/2
    l=b.copy();r=b.copy();l[j+1]=m;r[j]=m;return tuple(l),tuple(r)

def build(box,fn,nd,depth=0):
    global leaves
    if fn(box)>1e-9:
        leaves+=1;return 0
    if depth>60:raise RuntimeError(('unresolved',box,fn(box)))
    opts=[]
    for axis in range(nd):
        ll,rr=children(box,axis)
        opts.append((min(fn(ll),fn(rr)),axis,ll,rr))
    if nd==2:
        wx=float((box[1]-box[0])/(box[0]+F(1,100)))
        wm=float((box[3]-box[2])/(box[2]+F(1,2)))
        if wx < wm/4: opts=[opts[1]]
        elif wm < wx/4: opts=[opts[0]]
    _,axis,ll,rr=max(opts)
    return [axis,build(ll,fn,nd,depth+1),build(rr,fn,nd,depth+1)]

if __name__=='__main__':
    st=time.time();out={};counts={}
    for name,box,fn,nd in [('bounded_means',(F(1,100),F(1),F(1,2),F(64)),compact_margin,2),('large_means',(F(1,100),F(9,10)),large_margin,1)]:
        leaves=0;out[name]=build(box,fn,nd);counts[name]=leaves
        print(name,leaves,flush=True)
    (ROOT/'tests/data/compact.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print(json.dumps({'seconds':time.time()-st,'counts':counts}))
