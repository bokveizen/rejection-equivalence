"""Exact sufficient predicates for EJR/JR prefix certificates."""
from functools import lru_cache
from fractions import Fraction
from math import comb
from rigorous import IV,S

@lru_cache(maxsize=None)
def entropy_ratio(n,d):
    if n==0 or n==d:return IV.rational(0)
    a=IV.rational(n,d)
    return -a*a.log()-(1-a)*(1-a).log()

@lru_cache(maxsize=None)
def sharp_test(k,t):
    a=IV.rational(t,k);y=IV.rational(t-1,k)
    A=IV.rational(t*(2*t-1),k)
    B=IV.rational((t-1)*(k-t),k)
    C=A+B
    # Avoid entropy at an interval-valued quota:
    return C*C.log()-A*A.log()-B*B.log()-t*entropy_ratio(t-1,k)-entropy_ratio(t,k)

def point(p):
    return IV.rational(p.numerator,p.denominator)

def jr(k,p):
    p=point(p);q=1-p;j=p*q**k
    return -entropy_ratio(1,k)-p.log()/k-q.log()-IV.rational(k-1,k)*(1-j).log()

def full_gap(k,r,p):
    p=point(p);q=1-p;j=p*q**k
    sr=(1-p**r)/q
    return entropy_ratio(1,k)-IV.rational(k*k-1,k)*p.log()-sr.log()+IV.rational(k-1,k)*(1-j).log()

def tail_at(nu,d,p):
    """NB tail T_{d+1}=1-p^nu*sum_{j=0}^d C(nu+j-1,j)(1-p)^j."""
    p=point(p);q=1-p
    pol=IV.rational(comb(nu+d-1,d))
    for j in range(d-1,-1,-1):
        pol=pol*q+comb(nu+j-1,j)
    return (1-p**nu*pol).clamp01()

def gap_lower(k,t,nu,l,u, method='tail'):
    """Lower bound for I_t(p)-J(p) on [l,u], l>=1/(k+1).
    eta_t(p) <= u^t*T_{d+1}(nu,l).  J increases after 1/(k+1).
    """
    if l>u or l<Fraction(1,k+1) or not 0<u<1:raise ValueError('bad interval')
    a=IV.rational(t,k)
    up=point(u)**t
    if method=='tail':up=up*tail_at(nu,k-t,l)
    elif method!='power':raise ValueError('unknown method')
    # up.hi is an exact dyadic upper bound, not a point estimate.
    if up.hi<=0 or up.hi>=a.lo or up.hi>=S:return None
    ep=IV(up.hi,up.hi)
    rate=-entropy_ratio(t,k)-a*ep.log()-IV.rational(k-t,k)*(1-ep).log()
    return (rate-jr(k,u)).lo

def exact_gap(k,t,M,p):
    """Outward interval for a single exact rational-density gap (audit only)."""
    a=IV.rational(t,k)
    eta=point(p)**t*tail_at(min(t,M),k-t,p)
    return -entropy_ratio(t,k)-a*eta.log()-IV.rational(k-t,k)*(1-eta).log()-jr(k,p)
