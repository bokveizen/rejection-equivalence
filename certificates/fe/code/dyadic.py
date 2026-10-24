"""Outward fixed-point integer intervals; no floating acceptance decisions."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
BITS=128
S=1<<BITS

def up(a,b):
    if b<=0:raise ValueError('nonpositive denominator')
    return -((-a)//b)

class I:
    __slots__=('lo','hi')
    def __init__(self,a,b=None,raw=False):
        if raw:self.lo,self.hi=int(a),int(a if b is None else b)
        else:
            a=F(a);b=a if b is None else F(b)
            self.lo=a.numerator*S//a.denominator;self.hi=up(b.numerator*S,b.denominator)
        if self.lo>self.hi:raise ValueError('reversed interval')
    @staticmethod
    def cast(a):return a if isinstance(a,I) else I(a)
    def __add__(a,b):
        b=I.cast(b);return I(a.lo+b.lo,a.hi+b.hi,True)
    __radd__=__add__
    def __neg__(a):return I(-a.hi,-a.lo,True)
    def __sub__(a,b):return a+-I.cast(b)
    def __rsub__(a,b):return I.cast(b)+-a
    def __mul__(a,b):
        b=I.cast(b);v=(a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi)
        return I(min(v)//S,up(max(v),S),True)
    __rmul__=__mul__
    def inv(a):
        if a.lo<=0<=a.hi:raise ZeroDivisionError('interval contains zero')
        if a.hi<0:return -(-a).inv()
        return I(S*S//a.hi,up(S*S,a.lo),True)
    def __truediv__(a,b):
        if isinstance(b,int) and b>0:return I(a.lo//b,up(a.hi,b),True)
        return a*I.cast(b).inv()
    def __rtruediv__(a,b):return I.cast(b)*a.inv()
    def square(a):
        l=0 if a.lo<=0<=a.hi else min(a.lo*a.lo,a.hi*a.hi)
        return I(l//S,up(max(a.lo*a.lo,a.hi*a.hi),S),True)
    def __pow__(a,n):
        if not isinstance(n,int):raise ValueError('noninteger power')
        if n<0:return (a**(-n)).inv()
        v=I(1)
        while n:
            if n&1:v=v*a
            n//=2
            if n:a=a.square()
        return v
    def sqrt(a):
        if a.lo<0:raise ValueError('negative sqrt')
        l=isqrt(a.lo*S);h=isqrt(a.hi*S)
        return I(l,h+(h*h<a.hi*S),True)
    def log(a):
        if a.lo<=0:raise ValueError('nonpositive log')
        return I(logpoint(a.lo).lo,logpoint(a.hi).hi,True)
    def exp(a):return I(exppoint(a.lo).lo,exppoint(a.hi).hi,True)
    def bounds(a):return [str(F(a.lo,S)),str(F(a.hi,S))]

@lru_cache(1)
def logtwo():
    z=F(1,3);v=z;s=F(0)
    for j in range(96):s+=2*v/(2*j+1);v*=z*z
    return I(s,s+2*v/(193*(1-z*z)))

@lru_cache(8192)
def logpoint(x):
    if x<=0:raise ValueError('nonpositive log')
    a=x.bit_length()-1-BITS
    num,den=(x,S<<a) if a>=0 else (x<<(-a),S)
    yl=(num-den)*S//(num+den);yh=up((num-den)*S,num+den)
    vl,vh=yl,yh;sl=sh=0;y2l=yl*yl//S;y2h=up(yh*yh,S)
    for j in range(48):
        sl+=vl//(2*j+1);sh+=up(vh,2*j+1)
        vl=vl*y2l//S;vh=up(vh*y2h,S)
    lo,hi=2*sl,2*sh+1;t=logtwo()
    if a>=0:lo+=a*t.lo;hi+=a*t.hi
    else:lo+=a*t.hi;hi+=a*t.lo
    return I(lo,hi,True)

@lru_cache(8192)
def exppoint(x):
    if x==0:return I(1)
    if x<0:return exppoint(-x).inv()
    a=max(0,x.bit_length()-BITS+4);z=I(F(x,S*(1<<a)))
    if z.hi>S//16:raise ValueError('exp range reduction')
    term=out=I(1)
    for j in range(1,41):term=term*z/j;out=out+term
    out=out+I(0,1,True)
    for _ in range(a):out=out.square()
    return out

def imin(*aa):
    aa=[I.cast(a) for a in aa];return I(min(a.lo for a in aa),min(a.hi for a in aa),True)
def imax(*aa):
    aa=[I.cast(a) for a in aa];return I(max(a.lo for a in aa),max(a.hi for a in aa),True)
def ent(x):
    x=I.cast(x)
    def at(a):
        if a in (0,S):return I(0)
        q=I(a,raw=True);return -q*q.log()-(1-q)*(1-q).log()
    a,b=at(x.lo),at(x.hi)
    h=logtwo() if x.lo<=S//2<=x.hi else imax(a,b)
    return I(min(a.lo,b.lo),h.hi,True)
def kl(x,q):
    x=I.cast(x);q=I.cast(q)
    out=-ent(x)-x*q.log()
    return out if x.lo==x.hi==S else out-(1-x)*(1-q).log()
