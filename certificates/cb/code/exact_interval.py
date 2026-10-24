"""Outward fixed-point intervals, using only Python integers.
All endpoints are multiples of 2**-384. No floating-point acceptance.
"""
from math import isqrt, factorial
from functools import lru_cache
from fractions import Fraction
BITS=384
S=1<<BITS

def ceildiv(a,b):
    assert b>0
    return -((-a)//b)

class I:
    __slots__=('lo','hi')
    def __init__(self, lo, hi=None, *, raw=False):
        if raw:
            self.lo=lo; self.hi=lo if hi is None else hi
        elif isinstance(lo,I):
            self.lo=lo.lo; self.hi=lo.hi
        elif isinstance(lo,Fraction):
            self.lo=lo.numerator*S//lo.denominator
            self.hi=ceildiv(lo.numerator*S,lo.denominator)
        elif type(lo) is int:
            self.lo=lo*S; self.hi=lo*S if hi is None else hi*S
        else:
            raise TypeError(type(lo))
        assert self.lo<=self.hi
    def __add__(a,b):
        b=I(b);return I(a.lo+b.lo,a.hi+b.hi,raw=True)
    __radd__=__add__
    def __neg__(a):return I(-a.hi,-a.lo,raw=True)
    def __sub__(a,b):return a+-I(b)
    def __rsub__(a,b):return I(b)+-a
    def __mul__(a,b):
        b=I(b);v=[a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi]
        return I(min(v)//S,ceildiv(max(v),S),raw=True)
    __rmul__=__mul__
    def __truediv__(a,b):
        b=I(b);assert b.lo>0 or b.hi<0
        if b.hi<0:return (-a)/(-b)
        v=[(a.lo*S,b.lo),(a.lo*S,b.hi),(a.hi*S,b.lo),(a.hi*S,b.hi)]
        return I(min(n//d for n,d in v),max(ceildiv(n,d) for n,d in v),raw=True)
    def __rtruediv__(a,b):return I(b)/a
    def __pow__(a,n):
        assert type(n) is int and n>=0
        if n==0:return I(1)
        # Endpoint monotonicity; even powers include zero when appropriate.
        den=S**(n-1)
        v=[a.lo**n,a.hi**n]
        lo=0 if n%2==0 and a.lo<=0<=a.hi else min(v)
        return I(lo//den,ceildiv(max(v),den),raw=True)
    def log(a):
        assert a.lo>0
        return I(logpoint(a.lo).lo,logpoint(a.hi).hi,raw=True)
    def exp(a):return I(exppoint(a.lo).lo,exppoint(a.hi).hi,raw=True)
    def sqrt(a):
        assert a.lo>=0
        l=isqrt(a.lo*S);u=isqrt(a.hi*S)
        return I(l,u+(u*u<a.hi*S),raw=True)
    def contains(a,q):
        q=Fraction(q);return a.lo*q.denominator<=q.numerator*S<=a.hi*q.denominator
    def __repr__(a):return f'I({a.lo}, {a.hi}, raw=True)'
    def diagnostic(a):return (float(Fraction(a.lo,S)),float(Fraction(a.hi,S)))

def rat(n,d=1):return I(Fraction(n,d))
def point(n):return I(n,raw=True)

def min_upper(*vals):return point(min(I(v).hi for v in vals))
def max_upper(*vals):return point(max(I(v).hi for v in vals))

def atanhlog(y):
    # y is in [1,2+2^-383]; |z| <= 334/1000.
    z=(y-1)/(y+1); z2=z*z;term=z;total=I(0)
    assert z.lo>=0 and z.hi*1000<=334*S
    for j in range(150):
        total=total+term/(2*j+1);term=term*z2
    return 2*total+I(0,1,raw=True)

LOG2=atanhlog(I(2))

@lru_cache(maxsize=32768)
def logpoint(q):
    assert q>0
    e=q.bit_length()-1-BITS
    if e>=0:y=I(q//(1<<e),ceildiv(q,1<<e),raw=True)
    else:y=I(q<<(-e),raw=True)
    assert y.lo>=S and y.hi<=2*S+1
    return atanhlog(y)+e*LOG2

@lru_cache(maxsize=16384)
def exppoint(q):
    if q<0:return 1/exppoint(-q)
    if q==0:return I(1)
    e=max(0,q.bit_length()-BITS+1)
    y=I(q//(1<<e),ceildiv(q,1<<e),raw=True)
    assert y.hi<=S//2+1
    term=I(1);total=I(1)
    for j in range(1,101):
        term=term*y/j;total=total+term
    total=total+I(0,1,raw=True)
    for _ in range(e):total=total*total
    return total

def check_remainders():
    z=Fraction(334,1000)
    # after j=0,...,149, logarithmic tail <= this value.
    assert 2*z**301/(301*(1-z*z))<Fraction(1,S)
    y=Fraction(1,2)+Fraction(1,S)
    assert y**101/factorial(101)/(1-y/102)<Fraction(1,S)
    assert BITS==384
    return 2

def divergence(x,q):
    x=I(x);q=I(q)
    assert 0<q.lo<=q.hi<S and 0<x.lo<=x.hi<=S
    a=x*(x/q).log()
    if x.lo==x.hi==S:return a
    assert x.hi<S
    return a+(1-x)*((1-x)/(1-q)).log()

def entropy(x):
    x=I(x)
    if x.lo==x.hi and x.lo in [0,S]:return I(0)
    return -x*x.log()-(1-x)*(1-x).log()

def psi(x):return -I(x).log()+I(x)-1

@lru_cache(maxsize=8192)
def binomial(n,pl,ph):
    p=I(pl,ph,raw=True); assert 0<p.lo<=p.hi<S
    mode=min(n,((n+1)*(p.lo+p.hi))//(2*S))
    w=[I(0) for _ in range(n+1)];w[mode]=I(1)
    for j in range(mode-1,-1,-1):w[j]=w[j+1]*(j+1)/(n-j)*(1-p)/p
    for j in range(mode+1,n+1):w[j]=w[j-1]*(n-j+1)/j*p/(1-p)
    z=sum(w,I(0))
    return tuple(v/z for v in w)

def row(a,b,pg,pl=None):
    pg=I(pg);pl=pg if pl is None else I(pl)
    wx=binomial(a,pg.lo,pg.hi);wy=binomial(b,pl.lo,pl.hi)
    cdf=I(0);out=I(0)
    for j in range(1,a+1):
        if j-1<=b:cdf=cdf+wy[j-1]
        out=out+wx[j]*cdf
    return out

def row_derivative(a,b,p):
    p=I(p)
    wa=binomial(a,p.lo,p.hi);wb=binomial(b,p.lo,p.hi)
    vam=binomial(a-1,p.lo,p.hi);vbm=binomial(b-1,p.lo,p.hi)
    return a*sum((vam[j]*wb[j] for j in range(min(a-1,b)+1)),I(0))-b*sum((wa[j]*vbm[j-1] for j in range(1,min(a,b)+1)),I(0))

def jr(k,p):
    p=I(p);q=p*(1-p)**k
    # Stable formula: does not take log(q) when q is tiny.
    return -(1-p).log()+(-(k*p).log()+(k-1)*rat(k-1,k).log()-(k-1)*(1-q).log())/k

def jr_derivative(k,p):
    p=I(p);q=p*(1-p)**k
    return ((q-rat(1,k))/(1-q))*(1/p-k/(1-p))

def gap_derivative(k,a,d,p):
    x=rat(k-d,k);eta=row(a,a+d,p)
    return row_derivative(a,a+d,p)*(eta-x)/(eta*(1-eta))-jr_derivative(k,p)

if __name__=='__main__':
    print('Exact elementary remainders checked:',check_remainders())
