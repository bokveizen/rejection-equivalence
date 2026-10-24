"""Small direct checks; no interval atlas or stored success flag is used."""
from fractions import Fraction as F
from math import comb
import runpy
from pathlib import Path
from exact_interval import I,row,gap_derivative,check_remainders
from rational_exact import key,row_numerator,rate_sign
ROOT=Path(__file__).resolve().parents[1]

def verify_supplied_support():
    # Replays the supplied, unmodified independent support verifier first.
    env=runpy.run_path(str(ROOT/'tests/support/verify_core_support.py'))
    return env['verify']()

def verify_plus_points():
    for k in range(5,50):
        p=F(227,100*k);j=p*(1-p)**k
        eta=p*(1-p)**(k-1)*(1+(k-1)*p)
        if not (p<F(1,2) and key(k,2,eta)<key(k,1,j)):
            raise ArithmeticError(('plus departure point failed',k))
    return {'sizes':[5,49],'exact_rate_comparisons':45}

def verify_kernel_tests():
    n=0
    for a in range(1,7):
        for d in range(4):
            for p in (F(1,7),F(1,2),F(4,5)):
                num,den=row_numerator(a,a+d,p);exact=F(num,den)
                if not row(a,a+d,I(p)).contains(exact):raise ArithmeticError('row enclosure')
                n+=1
    # Independently reconstruct endpoint rate signs in the original support.
    for k,M,p in [(47,46,F(291,500)),(8,8,F(71,100))]:
        if rate_sign(k,min(k-1,M),1,p)!=-1 or rate_sign(k,min(k,M),0,p)!=1:
            raise ArithmeticError('sharpness reconstruction')
    # Both written hazard bases, rather than a finite atlas.
    for a in (2,3):
        c=F(comb(2*a,a),4**a);kap=2*a*c/((a+1)*(1-c))
        if not a*kap*kap>F(81,64):raise ArithmeticError('hazard base')
    return {'rational_row_enclosures':n,'independent_sharpness_signs':4,'written_hazard_bases':2,'exact_series_remainders':check_remainders()}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    print(verify_supplied_support())
    print(verify_plus_points());print(verify_kernel_tests())
