"""Exact IC row probabilities and rate orderings. Python standard library only."""
from fractions import Fraction as F
from math import comb
from functools import lru_cache


def check_parameters(k, M):
    if not isinstance(k,int) or not isinstance(M,int) or k<2 or M<1:
        raise ValueError('Require integer k>=2, M>=1.')

@lru_cache(None)
def row_counts(k,t,r,beta):
    """Accepted ballot counts by total approvals, in the k+r relevant bits."""
    j=t-r;b=k-j
    if not(1<=r<=t<=k and 1<=beta<=t):raise ValueError('Invalid witness type')
    if beta==t:return tuple(comb(b,s) for s in range(r))
    c=[0]*r
    for z in range(max(0,beta-r),min(j,beta-1)+1):
        for x in range(max(0,beta-z),r+1):
            for y in range(min(b,beta-z-1)+1):
                s=z+x+y-beta
                assert 0<=s<r
                c[s]+=comb(j,z)*comb(r,x)*comb(b,y)
    return tuple(c)

def row_q(k,t,r,beta,p):
    p=F(p)
    if not 0<p<1:raise ValueError('p must lie strictly between zero and one')
    u,v=p.numerator,p.denominator;e=v-u
    c=row_counts(k,t,r,beta)
    h=sum(a*u**s*e**(r-1-s) for s,a in enumerate(c))
    return F(u**beta*e**(k-beta+1)*h,v**(k+r))

def ejr_q(k,M,t,p):
    if t==1:return p*(1-p)**k
    return row_q(k,t,min(t,M),t,p)

def key(t,k,q):
    """The rational exp(k D(t/k||q)); includes the full quota."""
    q=F(q);d=k-t
    if not(0<q<F(t,k)):raise ValueError('Rate key requires a subcritical q')
    return F(t**t*(d**d if d else 1),k**k)/(q**t*(1-q)**d)

def compare(t,k,q,s,v):
    """Return the exact sign of I(t,q)-I(s,v), without logarithms."""
    if t==s:return (v>q)-(v<q)
    a=key(t,k,q);b=key(s,k,v)
    return (a>b)-(a<b)

def terminal_polynomial(k,r,z):
    return k*((1+z)**r-1)-r*(1+r*z)

def terminal_bracket(k,M,steps=110):
    r=min(k,M);lo=F(0);hi=F(1)
    assert terminal_polynomial(k,r,lo)<0<terminal_polynomial(k,r,hi)
    for _ in range(steps):
        mid=(lo+hi)/2
        if terminal_polynomial(k,r,mid)<0:lo=mid
        else:hi=mid
    return 1/(1+hi),1/(1+lo)

def monomial_bounds(N,a,L,U):
    """Exact range bounds for p**a (1-p)**(N-a) on a rational interval."""
    vl=L**a*(1-L)**(N-a);vu=U**a*(1-U)**(N-a)
    mode=F(a,N)
    high=mode**a*(1-mode)**(N-a) if L<mode<U else max(vl,vu)
    return min(vl,vu),high

def row_bounds(k,t,r,beta,L,U,cache=None):
    N=k+r;lo=F(0);hi=F(0)
    for s,c in enumerate(row_counts(k,t,r,beta)):
        a=beta+s
        if cache is None:v,w=monomial_bounds(N,a,L,U)
        else:
            if (N,a) not in cache:cache[N,a]=monomial_bounds(N,a,L,U)
            v,w=cache[N,a]
        lo+=c*v;hi+=c*w
    return lo,hi

def strF(x):return str(x.numerator)+'/'+str(x.denominator)
