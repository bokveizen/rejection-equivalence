"""Directed fixed-point intervals and logarithms, using only Python integers.
No float, Decimal, transcendental-library, or third-party dependency is used.
"""
from dataclasses import dataclass
from functools import lru_cache

BITS=128
S=1<<BITS
NTERMS=(BITS+2)//3+3

def ceildiv(a,b):
    return -((-a)//b)

def atanh_log_bounds(num,den):
    """Enclose 2*atanh(num/den), for 0 <= num/den <= 1/3."""
    assert 0<=3*num<=den
    zl=(num*S)//den; zu=ceildiv(num*S,den)
    zl2=(zl*zl)//S;zu2=ceildiv(zu*zu,S)
    pl,pu=zl,zu
    al=au=0
    for j in range(NTERMS):
        al+=pl//(2*j+1);au+=ceildiv(pu,2*j+1)
        pl=(pl*zl2)//S;pu=ceildiv(pu*zu2,S)
    # Remaining 2*sum_{j=N} z^(2j+1)/(2j+1)
    # is <= 9*z^(2N+1)/(4*(2N+1)).
    tail=ceildiv(9*pu,4*(2*NTERMS+1))
    return 2*al,2*au+tail

LN2=atanh_log_bounds(1,3)

@lru_cache(maxsize=200000)
def logpoint(n):
    assert n>0
    b=n.bit_length()-1;e=b-BITS
    base=1<<b
    l,u=atanh_log_bounds(n-base,n+base)
    if e>=0:return l+e*LN2[0],u+e*LN2[1]
    return l+e*LN2[1],u+e*LN2[0]

@dataclass(frozen=True,slots=True)
class IV:
    lo:int
    hi:int
    def __post_init__(self):
        if self.lo>self.hi:raise ValueError('reversed interval')
    @staticmethod
    def rational(n,d=1):
        assert d>0
        return IV(n*S//d,ceildiv(n*S,d))
    @staticmethod
    def coerce(v):
        return v if isinstance(v,IV) else IV.rational(v)
    def __add__(self,b):
        b=self.coerce(b);return IV(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __neg__(self):return IV(-self.hi,-self.lo)
    def __sub__(self,b):return self+-self.coerce(b)
    def __rsub__(self,b):return self.coerce(b)+-self
    def __mul__(self,b):
        b=self.coerce(b)
        vals=(self.lo*b.lo,self.lo*b.hi,self.hi*b.lo,self.hi*b.hi)
        return IV(min(vals)//S,ceildiv(max(vals),S))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=self.coerce(b)
        if b.lo<=0<=b.hi:raise ZeroDivisionError
        if b.hi<0:return (-self)/(-b)
        nums=(self.lo*S//b.lo,self.lo*S//b.hi,self.hi*S//b.lo,self.hi*S//b.hi)
        ups=(ceildiv(self.lo*S,b.lo),ceildiv(self.lo*S,b.hi),ceildiv(self.hi*S,b.lo),ceildiv(self.hi*S,b.hi))
        return IV(min(nums),max(ups))
    def __rtruediv__(self,b):return self.coerce(b)/self
    def __pow__(self,n):
        if not isinstance(n,int) or n<0:raise ValueError('nonnegative integer exponent required')
        ans=self.coerce(1);base=self
        while n:
            if n&1:ans=ans*base
            base=base*base;n//=2
        return ans
    def log(self):
        if self.lo<=0:raise ValueError('log requires a positive lower endpoint')
        return IV(logpoint(self.lo)[0],logpoint(self.hi)[1])
    def clamp01(self):return IV(max(0,self.lo),min(S,self.hi))
    def floating(self):return (self.lo/S,self.hi/S)

if __name__=='__main__':
 import time, math, random
 t=time.perf_counter()
 for i in range(10000):
  v=IV.rational(500000000+i,1000000007).log()
 print('10000 logs seconds',time.perf_counter()-t)
 print('ln2 interval',IV(*LN2).floating())
