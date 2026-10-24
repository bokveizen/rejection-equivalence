"""Independent bridge coverage and alternate exact inequality replay.

Every tree is structurally replayed. Default arithmetic audit: every leaf for
k=8..12, and first/last/deepest leaf of every used method for every other k.
--all-leaves additionally re-proves all inequalities by this slower route.
No primary arithmetic, binomial recurrence, convolution, or rate code is used.
Exact binomial numerators + direct convolution; rational rate keys, no logs.
"""
import argparse,json,time
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import comb
BASE=Path(__file__).resolve().parents[1];U=1<<192

def ceiling(a,b):return -((-a)//b)
def minimum(k):return 8 if k==8 else 7 if k<=10 else 6 if k<=12 else 5 if k<=19 else 4 if k<=79 else 3

def metadata(k):
    return {'kind':'fjr-partial-bridge-v1','bits':128,'k':k,'root_t':[2,k-1],'root_r':[minimum(k),k],'root_p':[str(F(1,k+1)),'1']}

def leaves(k,data):
    if set(data)!={'meta','stats','tokens'} or data['meta']!=metadata(k):raise ValueError('independent bridge metadata')
    stack=[((2,k-1,minimum(k),k,F(1,k+1),F(1)),0)];pos=0
    count=depthmax=0;methods=[0]*5
    while stack:
        box,depth=stack.pop();ta,tb,ra,rb,L,H=box
        if pos>=len(data['tokens']):raise ValueError('missing independent child')
        index=pos;tag=data['tokens'][pos];pos+=1
        if type(tag) is not int:raise ValueError('tree token type')
        if tag in (1,2,3):
            if depth>=70:raise ValueError('tree depth')
            a=list(box);b=list(box)
            if tag==1:
                if ta>=tb:raise ValueError('empty integer t child')
                m=(ta+tb)//2;a[1]=m;b[0]=m+1
            elif tag==2:
                if ra>=rb:raise ValueError('empty integer r child')
                m=(ra+rb)//2;a[3]=m;b[2]=m+1
            else:
                if L>=H:raise ValueError('density interval')
                m=(L+H)/2;a[5]=m;b[4]=m
            stack.extend([(tuple(b),depth+1),(tuple(a),depth+1)])
        elif tag in (-1,-2,-3,-4,-5):
            count+=1;depthmax=max(depthmax,depth);methods[-tag-1]+=1
            yield index,box,-tag,depth
        else:raise ValueError('unknown tree token')
    if pos!=len(data['tokens']) or data['stats']!={'leaves':count,'depth':depthmax,'methods':methods}:raise ValueError('independent coverage/count discrepancy')

@lru_cache(512)
def binomial(n,p):
    if n<0 or not 0<=p<=1:raise ValueError('reference binomial parameters')
    a,b=p.numerator,p.denominator;c=b-a;den=b**n
    pa=[1];pc=[1]
    for _ in range(n):pa.append(pa[-1]*a);pc.append(pc[-1]*c)
    nums=[comb(n,i)*pa[i]*pc[n-i] for i in range(n+1)]
    if sum(nums)!=den:raise ArithmeticError('binomial normalization identity')
    low=[q*U//den for q in nums];high=[ceiling(q*U,den) for q in nums]
    cum=0;fl=[];fh=[]
    for q in nums:
        cum+=q;fl.append(cum*U//den);fh.append(ceiling(cum*U,den))
    return low,high,fl,fh

@lru_cache(512)
def atom_interval(n,L,H):
    a=binomial(n,L);b=binomial(n,H)
    low=[min(x,y) for x,y in zip(a[0],b[0])];high=[max(x,y) for x,y in zip(a[1],b[1])]
    for i in range(n+1):
        if n and L<F(i,n)<H:
            v=comb(n,i)*i**i*(n-i)**(n-i)*U
            high[i]=max(high[i],ceiling(v,n**n))
    return low,high

def direct_convolution(a,b,upper):
    # Schoolbook multiplication, deliberately not packed integer arithmetic.
    vals=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):vals[i+j]+=x*y
    return [min(U,ceiling(v,U) if upper else v//U) for v in vals]

@lru_cache(512)
def partial(k,t,r,L,H):
    s=min(t,r);d=k-t;j=t-s
    gain=binomial(s,H)[2];lost=binomial(s+d,L)[3]
    cut=[0]+[ceiling((U-gain[h-1])*lost[h-1],U) for h in range(1,s+1)]
    vals=cut if j==0 else direct_convolution(atom_interval(j,L,H)[1],cut,True)
    return F(max(vals[2:t+1]),U)

@lru_cache(512)
def full(k,r,L,H):
    low=binomial(r,H)[2];high=binomial(r,L)[3]
    cut=[0]+[min(x*(U-x),y*(U-y))//U for x,y in zip(low[:-1],high[:-1])]
    vals=cut if r==k else direct_convolution(atom_interval(k-r,L,H)[0],cut,False)
    return F(max(vals),U)

def rate_key(k,t,q):
    if not 0<q<F(t,k):raise ValueError('independent subcriticality')
    d=k-t
    return F(t**t*(d**d if d else 1),k**k)/(q**t*(1-q)**d)

def inequality(k,box,method):
    ta,tb,ra,rb,L,H=box
    if method==1:
        d=k-tb;s=min(tb,rb);A=comb(d+s,s-1);power=ta*(d+1)-k
        if power<=0:raise ValueError('nonpositive ray coefficient')
        left=F(ta**ta*(k-ta)**(k-ta),k**k*A**ta)/(1-L)**power
        if left<=1:raise ValueError('independent rational ray sign')
        return
    if H==1:raise ValueError('non-ray endpoint leaf')
    q=partial(k,tb,tb if method in (2,3) else rb,L,H)
    left=rate_key(k,ta,q)
    if method in (2,4):right=rate_key(k,1,H*(1-H)**k)
    elif method==3:right=rate_key(k,k,full(k,k,L,H)*F(ra,k))
    elif method==5:right=rate_key(k,k,full(k,ra,L,H))
    else:raise ValueError('leaf method')
    if left<=right:raise ValueError(('independent rate-key sign',k,box,method))

def verify(all_leaves=False):
    files=sorted(p.name for p in (BASE/'data/fe_1').glob('*.json'))
    expected=[f'k{k:03d}.json' for k in range(8,256)]
    if files!=expected:raise ValueError('missing/extra bridge dimension file')
    total=selected_count=0;methods=[0]*5;audit_index=[]
    for k in range(8,256):
        data=json.loads((BASE/'data/fe_1'/f'k{k:03d}.json').read_text())
        chosen={};first={};last={};deep={};count=0
        for rec in leaves(k,data):
            index,box,method,depth=rec;count+=1
            if all_leaves or k<=12:chosen[index]=rec
            else:
                first.setdefault(method,rec);last[method]=rec
                if method not in deep or depth>deep[method][3]:deep[method]=rec
        for rec in list(first.values())+list(last.values())+list(deep.values()):chosen[rec[0]]=rec
        for index,box,method,depth in sorted(chosen.values()):
            inequality(k,box,method);methods[method-1]+=1
        audit_index.append({'k':k,'structural_leaves':count,'arithmetic_leaf_token_indices':sorted(chosen)})
        total+=count;selected_count+=len(chosen)
        for fn in (binomial,atom_interval,partial,full):fn.cache_clear()
        if k%32==0:print('INDEPENDENT_BRIDGE',k,total,selected_count,flush=True)
    return {'status':'PASS','all_integer_pairs':sum(k-minimum(k)+1 for k in range(8,256)),
            'trees':248,'coverage_leaves':total,'independent_inequality_leaves':selected_count,
            'all_inequalities_independent':all_leaves,'method_counts':methods,
            'arithmetic':'exact binomial numerators; 192-bit rounding; direct convolution; rational KL keys',
            'audit_index':audit_index}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--all-leaves',action='store_true');p.add_argument('--report');a=p.parse_args()
    start=time.time();out=verify(a.all_leaves);out['seconds']=time.time()-start
    if a.report:Path(a.report).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='audit_index'},indent=2),flush=True)
