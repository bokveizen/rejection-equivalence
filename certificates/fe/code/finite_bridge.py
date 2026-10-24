"""Exact partial-size parameter boxes, with independently checkable coverage.

All acceptance uses directed integer arithmetic. Floating-point scores only
choose generation splits. No stored margin is trusted by replay.
"""
import argparse,json,time,math,os
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
from dyadic import I,S,BITS,up,ent,kl
BASE=Path(__file__).resolve().parents[1];DIGIT=(2*BITS+16+7)//8

def rmin(k):
    if k<8:raise ValueError('k below bridge')
    return 8 if k==8 else 7 if k<=10 else 6 if k<=12 else 5 if k<=19 else 4 if k<=79 else 3

def metadata(k):
    if not 8<=k<=255:raise ValueError('k outside finite bridge')
    return {'kind':'fjr-partial-bridge-v1','bits':BITS,'k':k,'root_t':[2,k-1],
            'root_r':[rmin(k),k],'root_p':[str(F(1,k+1)),'1']}

def root(k):return (2,k-1,rmin(k),k,F(1,k+1),F(1))

@lru_cache(1024)
def point(n,p):
    if n<0 or not 0<=p<=1:raise ValueError('binomial parameters')
    if p in (0,1):
        lo=[0]*(n+1);lo[0 if p==0 else n]=S;hi=list(lo)
    else:
        a,b=p.numerator,p.denominator;c=b-a;m=min(n,(n+1)*a//b)
        q=comb(n,m)*a**m*c**(n-m)*S;den=b**n
        lo=[0]*(n+1);hi=[0]*(n+1);lo[m]=q//den;hi[m]=up(q,den)
        for i in range(m,n):
            rn,rd=(n-i)*a,(i+1)*c
            if rn>rd:raise ValueError('outward mode ratio exceeds one')
            lo[i+1]=lo[i]*rn//rd;hi[i+1]=up(hi[i]*rn,rd)
        for i in range(m,0,-1):
            rn,rd=i*c,(n-i+1)*a
            if rn>rd:raise ValueError('outward mode ratio exceeds one')
            lo[i-1]=lo[i]*rn//rd;hi[i-1]=up(hi[i]*rn,rd)
    clo=[];chi=[];sl=sh=0;tl=sum(lo);th=sum(hi)
    for a,b in zip(lo,hi):
        sl+=a;sh+=b;clo.append(max(0,sl,S-(th-sh)));chi.append(min(S,sh,S-(tl-sl)))
    return tuple(lo),tuple(hi),tuple(clo),tuple(chi)

@lru_cache(None)
def peak(n,a):
    if n==0:return S
    v=comb(n,a)*a**a*(n-a)**(n-a)*S;den=n**n
    return up(v,den)

@lru_cache(1024)
def atoms(n,L,H):
    a,b=point(n,L),point(n,H);lo=[];hi=[]
    for i in range(n+1):
        lo.append(min(a[0][i],b[0][i]));h=max(a[1][i],b[1][i])
        if n and L<F(i,n)<H:h=max(h,peak(n,i))
        hi.append(min(S,h))
    return tuple(lo),tuple(hi)

def convolution(a,b,upper):
    # Each input coefficient <= S, at most 256 summands: base-2**(8*DIGIT)
    # coefficients cannot carry into adjacent digits.
    if not a or not b:return []
    if min(a)<0 or min(b)<0 or max(a)>S or max(b)>S:raise ValueError('packing precondition')
    if min(len(a),len(b))>256 or min(len(a),len(b))*S*S >= 1<<(8*DIGIT):
        raise ValueError('packing coefficient/carry budget')
    A=int.from_bytes(b''.join(x.to_bytes(DIGIT,'little') for x in a),'little')
    B=int.from_bytes(b''.join(x.to_bytes(DIGIT,'little') for x in b),'little')
    length=len(a)+len(b)-1;raw=(A*B).to_bytes(length*DIGIT,'little');out=[]
    for i in range(length):
        v=int.from_bytes(raw[i*DIGIT:(i+1)*DIGIT],'little')
        out.append(min(S,up(v,S) if upper else v//S))
    return out

@lru_cache(2048)
def partial_upper(k,t,r,L,H):
    s=min(t,r);j=t-s;d=k-t
    # gain survival at H, lost CDF at L, shared atom upper extrema.
    gain=point(s,H);lost=point(s+d,L)
    kernel=[0]+[min(S,up((S-gain[2][a-1])*lost[3][a-1],S)) for a in range(1,s+1)]
    if j==0:return max(kernel[2:t+1])
    vals=convolution(atoms(j,L,H)[1],kernel,True)
    return max(vals[2:t+1])

@lru_cache(1024)
def full_lower(k,r,L,H):
    a=point(r,H)[2];b=point(r,L)[3]
    kernel=[0]+[min(x*(S-x),y*(S-y))//S for x,y in zip(a[:-1],b[:-1])]
    if k==r:return max(kernel)
    return max(convolution(atoms(k-r,L,H)[0],kernel,False))

@lru_cache(2048)
def jr_upper(k,H):
    if H>=1:raise ValueError('JR upper at endpoint one')
    x=I(F(1,k));p=I(H);e=I(1-H);u=p*(e**k)
    return (-ent(x)-x*p.log()-e.log()-(1-x)*(1-u).log()).hi

@lru_cache(512)
def quota_entropy(k,t):return ent(I(F(t,k)))

def rate_lower(k,t,q):
    if q<=0 or q*k>=t*S:return None
    x=I(F(t,k));v=I(q,raw=True)
    return (-quota_entropy(k,t)-x*v.log()-(1-x)*(1-v).log()).lo

def ray(k,box):
    ta,tb,ra,rb,L,H=box;d=k-tb;s=min(tb,rb);x=I(F(ta,k))
    if ta*(d+1)<=k:return None
    A=I(comb(d+s,s-1))
    return (((x*(d+1)-1)*(-I(1-L).log()))-x*A.log()-quota_entropy(k,ta)).lo

def assess(k,box,only=None):
    ta,tb,ra,rb,L,H=box
    if only is None or only==1:
        g=ray(k,box)
        if g is not None and g>0:return 1,g
        if only==1:return 0,g or -S
    if H==1:return 0,-S
    ju=jr_upper(k,H);best=-10**6*S;winner=2
    qs=None;rl=None
    if only is None or only in (2,3):
        qs=partial_upper(k,tb,tb,L,H);rl=rate_lower(k,ta,qs)
        if rl is not None:
            if only is None or only==2:
                g=rl-ju
                if g>0:return 2,g
                if g>best:best,winner=g,2
            if only is None or only==3:
                ql=full_lower(k,k,L,H)*ra//k
                if ql>0:
                    g=rl+I(ql,raw=True).log().lo
                    if g>0:return 3,g
                    if g>best:best,winner=g,3
        if only in (2,3):return 0,best
    if only is None or only in (4,5):
        qa=partial_upper(k,tb,rb,L,H);rl=rate_lower(k,ta,qa)
        if rl is not None:
            if only is None or only==4:
                g=rl-ju
                if g>0:return 4,g
                if g>best:best,winner=g,4
            if only is None or only==5:
                ql=full_lower(k,ra,L,H)
                if ql>0:
                    g=rl+I(ql,raw=True).log().lo
                    if g>0:return 5,g
                    if g>best:best,winner=g,5
    return 0,best

def children(box,dim):
    ta,tb,ra,rb,L,H=box
    if dim==1:
        if ta==tb:raise ValueError('split singleton t')
        m=(ta+tb)//2;return (ta,m,ra,rb,L,H),(m+1,tb,ra,rb,L,H)
    if dim==2:
        if ra==rb:raise ValueError('split singleton r')
        m=(ra+rb)//2;return (ta,tb,ra,m,L,H),(ta,tb,m+1,rb,L,H)
    if dim==3:
        m=(L+H)/2;return (ta,tb,ra,rb,L,m),(ta,tb,ra,rb,m,H)
    raise ValueError('split dimension')

def generate(k,lookahead=False,maxnodes=2000000):
    start=time.time();tokens=[];nodes=0;stats={'leaves':0,'depth':0,'methods':[0]*5};margins=[]
    def visit(box,depth,result=None):
        nonlocal nodes
        nodes+=1
        if nodes>maxnodes:raise ValueError('generation node budget; no certificate emitted')
        if nodes%10000==0:print('PROGRESS',k,nodes,stats['leaves'],round(time.time()-start,2),flush=True)
        m,g=assess(k,box) if result is None else result
        if m:
            tokens.append(-m);stats['leaves']+=1;stats['methods'][m-1]+=1;stats['depth']=max(stats['depth'],depth);return
        if depth>=70:raise ValueError(('unresolved box',k,box))
        ta,tb,ra,rb,L,H=box
        if H==1:
            dim=1 if ta<tb and F(ta*(k-tb+1),k)<F(3,2) else 3
            a,b=children(box,dim);tokens.append(dim);visit(a,depth+1);visit(b,depth+1);return
        dims=[3]+([1] if ta<tb else [])+([2] if ra<rb else [])
        if lookahead:
            choices=[]
            for dim in dims:
                a,b=children(box,dim);ar,br=assess(k,a),assess(k,b)
                score=min(ar[1],0)+min(br[1],0)
                choices.append((score,-dim,a,b,ar,br))
            _,nd,a,b,ar,br=max(choices,key=lambda x:x[:2]);tokens.append(-nd)
            visit(a,depth+1,ar);visit(b,depth+1,br)
        else:
            p=float((L+H)/2);pwidth=float(H-L)
            scores={3:pwidth*math.sqrt(k/max(1e-14,p*(1-p)))}
            if ta<tb:scores[1]=3*math.log(tb/ta)
            if ra<rb:scores[2]=0.65*math.log(rb/ra)
            dim=max(dims,key=lambda d:(scores[d],-d));a,b=children(box,dim)
            tokens.append(dim);visit(a,depth+1);visit(b,depth+1)
    visit(root(k),0)
    data={'meta':metadata(k),'stats':stats,'tokens':tokens}
    path=BASE/'data/fe_1'/f'k{k:03d}.json';path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print(json.dumps({'operation':'generation','k':k,'seconds':time.time()-start,**stats}),flush=True)
    return data

def verify(k,data=None):
    if data is None:data=json.loads((BASE/'data/fe_1'/f'k{k:03d}.json').read_text())
    if set(data)!={'meta','stats','tokens'} or data['meta']!=metadata(k):raise ValueError('bridge metadata')
    tokens=data['tokens'];pos=0;stats={'leaves':0,'depth':0,'methods':[0]*5};margin=None
    def visit(box,depth):
        nonlocal pos,margin
        if pos>=len(tokens):raise ValueError('missing child')
        t=tokens[pos];pos+=1
        if type(t) is not int:raise ValueError('token type')
        if t in (1,2,3):
            if depth>=70:raise ValueError('tree depth')
            a,b=children(box,t);visit(a,depth+1);visit(b,depth+1)
        elif t in (-1,-2,-3,-4,-5):
            method,g=assess(k,box,-t)
            if method!=-t or g<=0:raise ValueError(('uncertified leaf',k,box,t))
            stats['leaves']+=1;stats['methods'][-t-1]+=1;stats['depth']=max(stats['depth'],depth)
            margin=g if margin is None else min(margin,g)
        else:raise ValueError('malformed token')
    visit(root(k),0)
    if pos!=len(tokens) or stats!=data['stats']:raise ValueError('coverage/count mismatch')
    return {**stats,'minimum_margin':str(F(margin,S))}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--k',type=int,required=True);ap.add_argument('--generate',action='store_true');ap.add_argument('--lookahead',action='store_true');a=ap.parse_args();start=time.time()
    if a.generate:generate(a.k,a.lookahead)
    start=time.time();result=verify(a.k)
    print(json.dumps({'operation':'full replay','k':a.k,'seconds':time.time()-start,'stats':result}),flush=True)
