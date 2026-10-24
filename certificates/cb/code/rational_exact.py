"""Direct integer rate keys for rational endpoint signs.
Independent of the fixed-point logarithm / exponential kernel.
"""
from fractions import Fraction as F
from functools import lru_cache

@lru_cache(maxsize=4096)
def binomial_numerators(n,num,den):
    if not (type(n) is int and n>=0 and 0<num<den):raise ValueError('binomial input')
    q=den-num;w=[q**n]
    for j in range(n):
        z,rem=divmod(w[-1]*(n-j)*num,(j+1)*q)
        if rem:raise ArithmeticError('nonintegral binomial recurrence')
        w.append(z)
    if sum(w)!=den**n:raise ArithmeticError('binomial normalization')
    return tuple(w)

@lru_cache(maxsize=16384)
def row_numerator(a,b,p):
    p=F(p);num,den=p.numerator,p.denominator
    wx=binomial_numerators(a,num,den);wy=binomial_numerators(b,num,den)
    cdf=0;out=0
    for j in range(1,a+1):
        if j-1<=b:cdf+=wy[j-1]
        out+=wx[j]*cdf
    return out,den**(a+b)

@lru_cache(maxsize=16384)
def rate_sign(k,a,d,p):
    p=F(p);num,den=p.numerator,p.denominator;t=k-d
    if not (1<=a<=t<=k and 0<num<den):raise ValueError('rate sign input')
    N=max(2*a+d,k+1);A=den**N
    rn,_=row_numerator(a,a+d,p)
    Q=rn*den**(N-(2*a+d))
    J=num*(den-num)**k*den**(N-(k+1))
    left=t**t*(k-t)**(k-t)*J*(A-J)**(k-1)
    right=(k-1)**(k-1)*Q**t*(A-Q)**(k-t)
    return (left>right)-(left<right)

def key(k,t,eta):
    eta=F(eta)
    if not 0<eta<F(t,k):raise ValueError('row is not below quota')
    return (F(t,k)/eta)**t*(F(k-t,k)/(1-eta))**(k-t)
