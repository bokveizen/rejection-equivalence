#!/usr/bin/env python3
"""Exact audits of the printed analytical proof; not a continuum certificate.

Standard library only. All continuum quantifiers are proved in the note.
The eight fixed scalar rows and their logarithm rules are printed there.
The remaining loops below are explicitly finite formula regressions.
"""
from __future__ import annotations
import argparse
import json
import math
import platform
import sys
import time
from fractions import Fraction as F
from pathlib import Path

COUNTS: dict[str, int] = {}

def check(condition: bool, family: str, detail: object = None) -> None:
    if not condition:
        raise ArithmeticError(f"{family}: {detail!r}")
    COUNTS[family] = COUNTS.get(family, 0) + 1

def basic_log_bounds(y: F, terms: int = 8) -> tuple[F, F]:
    """The displayed atanh-series enclosure, for 1 <= y <= 2."""
    y = F(y)
    if not 1 <= y <= 2:
        raise ValueError("basic logarithm argument must lie in [1,2]")
    z = (y - 1) / (y + 1)
    lower = 2 * sum((z ** (2*a+1) / (2*a+1) for a in range(terms)), F(0))
    error = 2*z**(2*terms+1) / ((2*terms+1)*(1-z*z))
    return lower, lower + error

def log_bounds(y: F, terms: int = 8) -> tuple[F, F]:
    """Exact binary range reduction; no floating-point split decisions."""
    y = F(y)
    if y <= 0:
        raise ValueError("positive logarithm argument required")
    power = 0
    while y < 1:
        y *= 2
        power -= 1
    while y >= 2:
        y /= 2
        power += 1
    l2, u2 = basic_log_bounds(F(2), terms)
    lw, uw = basic_log_bounds(y, terms)
    if power >= 0:
        return power*l2+lw, power*u2+uw
    return power*u2+lw, power*l2+uw

def exp_upper(y: F, degree: int) -> F:
    y = F(y)
    if not 0 <= y < degree+2:
        raise ValueError("invalid geometric-tail exponential parameters")
    return sum((y**j / math.factorial(j) for j in range(degree+1)), F(0)) + (
        y**(degree+1) / math.factorial(degree+1) / (1-y/F(degree+2)))

def binomial(n: int, p: F) -> list[F]:
    if n < 0 or not 0 <= p <= 1:
        raise ValueError("invalid binomial parameters")
    return [F(math.comb(n,i))*p**i*(1-p)**(n-i) for i in range(n+1)]

def cdf(values: list[F]) -> list[F]:
    out: list[F] = []
    total = F(0)
    for val in values:
        total += val
        out.append(total)
    return out

def row_sequence(k: int, r: int, t: int, p: F) -> list[F]:
    """Independent missing-approval convolution, deficits 0..t-1."""
    if not 1 <= r <= k or not 1 <= t <= k or not 0 < p < 1:
        raise ValueError("invalid row parameters")
    s = min(t,r)
    j, d = t-s, k-t
    fg = cdf(binomial(s,1-p))
    fl = cdf(binomial(s+d,1-p))
    shared = binomial(j,1-p)
    h = [fg[v]*(1-fl[v+d]) for v in range(s)]
    out = [F(0)]*t
    for a, ba in enumerate(shared):
        for v, hv in enumerate(h):
            out[a+v] += ba*hv
    return out

def rate_key(k: int, t: int, q: F) -> F:
    if not 1 <= t <= k or not 0 < q < 1:
        raise ValueError("invalid rate-key parameters")
    d = k-t
    return F(t**t * (d**d if d else 1), k**k) / (q**t * (1-q)**d)

def scalar_checks() -> dict[str, object]:
    c = F(29,25)
    checks = [
        (2, F(69,100), F(7,10)),
        (3, F(549,500), F(11,10)),
        (5, None, F(161,100)),
        (F(3,2), F(81,200), None),
        (F(4,3), F(2,7), F(1151,4000)),
        (10, None, F(7,3)),
        (13, F(5,2), None),
        (F(128,3), None, F(4)),
        (640, None, F(13,2)),
    ]
    for y, lower, upper in checks:
        lo, hi = log_bounds(F(y))
        if lower is not None:
            check(lo > lower, 'displayed_log_bounds', (str(y),'lower'))
        if upper is not None:
            check(hi < upper, 'displayed_log_bounds', (str(y),'upper'))
    for y, bound, direction in [(2,F(10,7),'upper'),(3,F(26,15),'upper'),
                                (F(32,5),F(5,2),'lower'),(127,F(45,4),'lower')]:
        check(bound*bound > y if direction=='upper' else bound*bound < y,
              'displayed_sqrt_bounds', (y,str(bound),direction))
    check(F(163,60) > F(19,7), 'elementary_constants')
    check(F(1811,4845) < F(3,8), 'elementary_constants')
    check(F(65,24) > 2*c*c, 'elementary_constants')
    v1 = []
    for a, expected in [(F(11,8),F(7267239426169,590241597390720)),
                        (F(13,8),F(13969453218671,2729628936328320))]:
        y=2*a*a
        z=(y-1)/(y+1)
        gap=2*(z+z**3/3+z**5/5)-(a*a+1/a)/2
        check(gap==expected and gap>0,'elasticity_v1_printed_fractions',str(a))
        v1.append(str(gap))
    exp_gap=F(31,3)-exp_upper(F(7,3),14)
    check(exp_gap==F(10026662116915423,475764757947648000) and exp_gap>0,
          'elasticity_v2_exponential')
    for a, expected in [(F(3,4),F(227,144)),(F(1),F(8,27))]:
        l=F(7,3)
        val=a*l**3/2-a*(2*a-1)*l*l/2-(2*a-1)*l-1
        check(val==expected and val>0,'elasticity_v2_endpoint',str(a))
    # A degree-four identity is established by five distinct exact values;
    # the degree bound follows after the displayed denominator is cleared.
    for n in range(4,9):
        a=F(n-1,n); b=2*a-1; l=F(7,3)
        pp=1+b*l+a*b*l*l/2+a*l**3/2
        delta=F(7*(5*n-14),6*n*(3*n-7))
        w=n-4
        numerator=1008*w**4+16177*w**3+70798*w*w+97671*w+20790
        check((pp*(1+delta)-F(31,3))*162*n**3*(3*n-7)==numerator,
              'elasticity_v2_polynomial_identity',n)
    rows = [
        (3,'0.0884','0.0884','1.316','-2.425',F(83,25)),
        (4,'0.1251','0.0938','1.299','-2.366',F(999,250)),
        (5,'0.1531','0.1021','1.308','-2.281',F(2129,500)),
        (6,'0.1768','0.1105','1.329','-2.202',F(2109,500)),
        (7,'0.1977','0.1186','1.355','-2.131',F(3927,1000)),
        (8,'0.2166','0.1263','1.384','-2.069',F(3417,1000)),
        (9,'0.2339','0.1337','1.415','-2.012',F(1339,500)),
        (10,'0.2501','0.1407','1.447','-1.961',F(871,500))]
    table=[]
    for t,theta,au,U,V,margin in rows:
        theta,au,U,V=map(F,(theta,au,U,V))
        check(theta*theta >= F(t-2,128),'small_t_table_sqrt',t)
        check(au*au >= F((t-1)**2,512*(t-2)),'small_t_table_sqrt',t)
        bm=t*(1-theta)**2-F(1151,1000)
        check(bm>0,'small_t_positive_b',t)
        check(log_bounds(F(2*t-1)/bm)[1]<U,'small_t_table_logs',(t,'U'))
        check(log_bounds(au)[1]<V,'small_t_table_logs',(t,'V'))
        actual=F(t)-(2*t-1)*U-t*V-F(3,8)
        check(actual==margin and margin>0,'small_t_table_margin',t)
        table.append({'t':t,'theta':str(theta),'a_upper':str(au),'b_lower':str(bm),
                      'log_ratio_upper':str(U),'log_a_upper':str(V),'margin':str(margin)})
    for name,value,threshold in [
        ('Gleft',F(87,100)*F(7,2)-F(17,100)-F(3,50)-F(7,5)-F(7,27)-F(1,9),F(1)),
        ('Gtip',F(3915,400)-F(17,100)-F(1,50)-1-F(63,10),F(2)),
        ('Lleft',F(69,500)-F(1,3)-F(3,10)+F(29,100)*F(7,2)*F(9,10)-F(153,1000),F(1,4)),
        ('Lhalf',-F(3,10)+F(29,100)*4-F(17,200),F(3,4)),
        ('F9',6*F(69,100)+F(109,10)*F(549,500)-10*F(161,100),F(0)),
        ('F3',F(4,7)-F(60,128),F(0)),
        ('densehalf',F('6.96')-F('.17')-F('.025')-F('3.5')-F('1.61')-F('.016'),F(3,2)),
        ('densetip',F(3915,400)-F(17,100)-F(1,50)-3-F(13,2)-F(1,60),F(0)),
        ('verydense',F(3,11)-(1+14*F(7,10)+1)/128,F(0)),
    ]:
        check(value>threshold,'rate_endpoint_arithmetic',(name,str(value)))
    check(F(27,256)+F(1024,3125)+F(12500,46656)<F(7,8),'size_two_bases',3)
    check(F(108,3125)+F(32,243)+F(112500,823543)<F(1,3),'size_two_bases',4)
    check(F(43531,43200)>1,'size_two_bases',5)
    check(F(841,5000)+F(15,14)*F(24389,125000)<F(19,50),'dense_derivative_constants')
    check(F(9,10)*c*c*F(36,49)<1,'middle_concavity_constant')
    check(F(7,8)**7<F(2,5),'dense_atom_endpoint')
    return {'small_size_table':table,'v1_margins':v1,'v2_exponential_margin':str(exp_gap)}

def finite_binomial_regressions() -> dict[str, object]:
    ps=sorted({F(a,b) for b in range(2,17) for a in range(1,b)})
    for p in ps:
        a,b=p.numerator,p.denominator
        tables={}
        for n in range(2,65):
            atoms=[math.comb(n,v)*a**v*(b-a)**(n-v) for v in range(n+1)]
            denominator=b**n
            sums=[];total=0
            for atom in atoms:
                total+=atom;sums.append(total)
            tables[n]=(sums,denominator)
            for v in range(1,n):
                check(n*a*atoms[v]>b*min(sums[v],denominator-sums[v]),
                      'finite_cut_elasticity_regression',(n,v,str(p)))
        for k in range(3,33):
            fk,dk=tables[k]
            for t in range(2,k):
                ft,dt=tables[t]
                for v in range(1,t):
                    check(4*k*fk[v]*(dt-ft[v])<t*dk*dt,
                          'finite_scaled_quarter_regression',(k,t,v,str(p)))
    return {'p_values':len(ps),'p_spec':'all distinct a/b with 1<=a<b<=16',
            'cut_n_range':[2,64],'quarter_k_range':[3,32]}

def exact_model_regressions() -> dict[str, object]:
    ps=[F(1,10),F(1,4),F(1,2),F(3,4),F(9,10)]
    for k in list(range(3,21))+[32,64,128]:
        for p in ps:
            eta=p*p*(1-p)**(k-1)*(1+(k-1)*p)
            u=p*(1-p)**k
            check(rate_key(k,2,eta)>rate_key(k,1,u),'size_two_exact_rate_regression',(k,str(p)))
    for k in [3,4,8,12,16]:
        for r in sorted({2,min(3,k),k}):
            for t in range(2,k):
                for divisor in [1,2]:
                    e=F(1,divisor*k);p=1-e
                    seq=row_sequence(k,r,t,p)
                    q0=p**k*(1-p**r)
                    check(max(seq)==seq[0],'very_dense_deficit_regression',(k,r,t,str(p)))
                    check(seq[0]/q0 <= (k*e/p)**(k-t)/math.factorial(k-t+1),
                          'negative_binomial_ratio_regression',(k,r,t,str(p)))
    beta1 = F(3,4)**3 * (1-F(3,4)**2)
    check(beta1 == F(189,1024) and beta1 > F(1,6), 'threshold_one_counterexample')
    # A deliberately false stronger statement outside the candidate domain.
    k,r,t,p=8,7,7,F(6,7)
    eta=row_sequence(k,r,t,p)[0]
    full=row_sequence(k,r,k,p)
    q=max(full); u=p*(1-p)**k
    check(eta==F(73811005056,678223072849),'outside_domain_counterexample_probability')
    check(q==F(134561316096,678223072849) and full.index(q)==1,
          'outside_domain_counterexample_envelope')
    rj=rate_key(k,1,u)/rate_key(k,t,eta)
    rq=rate_key(k,k,q)/rate_key(k,t,eta)
    check(rj>F(27,25) and rq>F(4,3),'outside_domain_counterexample_rate_keys')
    return {'outside_candidate_domain':{'k':k,'M':r,'t':t,'beta':t,'p':str(p),
                'eta':str(eta),'Qbar':str(q),'maximizing_full_deficit':1,
                'JR_key_over_partial_key_lower':'27/25',
                'full_key_over_partial_key_lower':'4/3',
                'interpretation':'A false stronger extension, not a defect in candidate-domain P.'}}

def inventory(root: Path) -> dict[str, object]:
    """Current finite inventory; no historical manuscript/archive dependency."""
    result={}
    for lo,hi in [(8,127),(128,255)]:
        data=[json.loads((root/f'data/fe_1/k{k:03}.json').read_text()) for k in range(lo,hi+1)]
        result[f'{lo}-{hi}']={'trees':len(data),'pairs':sum(x['meta']['root_r'][1]-x['meta']['root_r'][0]+1 for x in data),
            'leaves':sum(x['stats']['leaves'] for x in data),
            'methods':[sum(x['stats']['methods'][j] for x in data) for j in range(5)]}
    check(result['8-127']['leaves']==218102,'finite_counts')
    check(result['128-255']['leaves']==976621,'finite_counts')
    data=[json.loads(f.read_text()) for f in sorted((root/'data/fe_4').glob('*.json'))]
    result['nonseparation']={'required_pairs':len(data),'required_records':sum(len(a['records']) for a in data)}
    check(result['nonseparation']=={'required_pairs':107,'required_records':124390},'nonseparation_inventory')
    return result

def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,help='optional external JSON log path')
    args=parser.parse_args()
    start=time.time()
    if not __debug__:
        raise RuntimeError('Run without -O, consistently with the retained replay.')
    root=Path(__file__).resolve().parents[1]
    report={'status':'RUNNING','kind':'exact printed arithmetic plus finite regressions; not a continuum certificate',
            'python':sys.version,'platform':platform.platform()}
    try:
        report['scalar_arithmetic']=scalar_checks()
        report['binomial_regression_scope']=finite_binomial_regressions()
        report['model_regressions']=exact_model_regressions()
        report['retained_inventory']=inventory(root)
        report['status']='PASS'
    except Exception as exc:
        report['status']='FAIL';report['error']=repr(exc)
        raise
    finally:
        report['counts']=COUNTS
        report['seconds']=time.time()-start
        text=json.dumps(report,indent=2)+'\n'
        if args.output:
            args.output.parent.mkdir(parents=True,exist_ok=True)
            args.output.write_text(text)
        print(text)

if __name__=='__main__':
    main()
