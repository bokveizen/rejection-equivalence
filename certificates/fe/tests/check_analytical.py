#!/usr/bin/env python3
"""Exact scalar and symbolic transcription checks, not an infinite-range proof."""
from fractions import Fraction as F
import json
from math import comb
import sympy as sp


def require(value, label):
    if not value:
        raise ValueError(label)


def run():
    log2_lower = F(2,3)
    log2_upper = F(2,3)+F(2,81)+F(1,540)
    log3_lower = 2*(F(1,2)+F(1,24)+F(1,160))
    log3_upper = log3_lower+F(1,336)
    checks = {
        'log2_upper':log2_upper < F(7,10),
        'log3_lower':log3_lower > F(109,100),
        'log3_upper':log3_upper < F(11,10),
        'small_r_tail_margin':F(33,1280)+F(23,496)-F(9,100) == -F(3541,198400),
        'large_r_tail_margin':F(33,1280)+2-F(109,50) == -F(987,6400),
        'concavity_at_cutoff':-F(109,50)+2+F(1,64) < 0,
        'small_endpoint_entropy':F(1,16)*(1+4*F(7,10)) == F(19,80) < F(1,4),
        'small_endpoint_logterm':F(9,256)*F(11,10) < F(1,20),
        'small_endpoint_margin':F(8,3)-F(1,20)-1 == F(97,60) > 0,
        'large_endpoint_margin':F(256,14)-F(21,10) > 0,
    }
    for label,value in checks.items():
        require(value,label)
    x,k=sp.symbols('x k', positive=True)
    entropy=-x*sp.log(x)-(1-x)*sp.log(1-x)
    divergence=x*sp.log(x/sp.Rational(3,4))+(1-x)*sp.log((1-x)/sp.Rational(1,4))
    W=k*x*divergence-entropy-sp.log(4)
    expected=2*(sp.log(x)-sp.log(3)-sp.log(1-x))+(1+1/(k*x))/(1-x)
    require(sp.simplify(sp.expand_log(sp.diff(W,x,2)/k-expected,force=True))==0,'W second derivative')
    require(sp.simplify(2+4/k-4*k/(3*(k-3))-2*(k-6)*(k+3)/(3*k*(k-3)))==0, 'rational endpoint difference')
    p,t=sp.symbols('p t', positive=True)
    D=x*sp.log(x/p)+(1-x)*sp.log((1-x)/(1-p))
    require(sp.simplify(sp.diff(t*D-entropy+sp.log(1-p),p)-((t-1)*p-t*x)/(p*(1-p)))==0,'density derivative')
    r=sp.symbols('r', positive=True)
    quadratic=32*r*r-(36*k+96)*r+27*k*k-72*k+64
    completed=32*(r-(9*k+24)/16)**2+64+(k-8)*(135*k/8+9)
    require(sp.expand(quadratic-completed)==0,'root upper-bound square')
    # Representative exact identities; the general positive-sum argument is written.
    for kk,rr in [(256,3),(256,8),(257,3),(512,8)]:
        z=F(1,kk-rr)
        polynomial=kk*((1+z)**rr-1)-rr-rr*rr*z
        tail=sum(kk*comb(rr,j)*z**j for j in range(2,rr+1))
        require(polynomial==tail and tail>0,'positive test value')
    return {'status':'PASS','rational_scalar_checks':len(checks),'symbolic_identities':4,
            'representative_exact_root_identities':4,
            'scope':'Transcription and constant checks. Infinite-range validity is established by the written proof, not these tests.'}

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
