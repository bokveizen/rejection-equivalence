#!/usr/bin/env python3
"""Standalone verification; Python standard library only.
Reconstructs all index sets and density partitions independently of the builder.
No floating-point value is used in any acceptance decision.
"""
import argparse,hashlib,json,time
from fractions import Fraction as Q
from pathlib import Path
from rigorous import BITS,S
from predicates import full_gap,gap_lower,sharp_test

def require(condition,message):
    if not condition:raise ValueError(message)

def unique_pairs(rows,name):
    out=set()
    for row in rows:
        require(isinstance(row,list) and len(row)==2 and all(type(v) is int for v in row),f'{name}: invalid pair')
        pair=tuple(row)
        require(pair not in out,f'{name}: duplicate {pair}')
        out.add(pair)
    return out

class Verifier:
 def __init__(self,data):
  self.data=data;self.roots={};self.leaves=0;self.groups=0
  self.minimum_prefix=None;self.minimum_root=None;self.root_min_at=None
  self.used_roots=set();self.power_leaves=0;self.tail_leaves=0;self.maxdepth=0
 def getroot(self,k,r):
  self.used_roots.add((k,r));return self.roots[k,r]
 def verify_roots(self):
  den=self.data['root_denominator']
  require(type(den) is int and den==2**44,'unexpected root denominator')
  for key,ab in self.data['roots'].items():
   k,r=map(int,key.split(','))
   require(4<=k<256 and 3<=r<=k,'root index outside finite domain')
   require(isinstance(ab,list) and len(ab)==2 and all(type(v) is int for v in ab),'bad root data')
   l,u=Q(ab[0],den),Q(ab[1],den)
   require(Q(1,2)<l<u<1,'bad root enclosure')
   require(full_gap(k,r,l).lo>0,f'root lower sign {k,r}')
   require(full_gap(k,r,u).hi<0,f'root upper sign {k,r}')
   require((k,r) not in self.roots,'duplicate root')
   self.roots[k,r]=(l,u)
 def verify_groups(self,row,end):
  k,t=row['k'],row['t'];next_m=3
  require(isinstance(row['groups'],list) and row['groups'],'empty outsider coverage')
  for group in row['groups']:
   ml,mh=group['lo'],group['hi']
   require(type(ml) is int and type(mh) is int and ml==next_m and ml<=mh<=end,'outsider coverage gap or overlap')
   next_m=mh+1;self.groups+=1
   _,top=self.getroot(k,ml);a=Q(1,k+1);last=a
   require(group['cells'],'empty density coverage')
   for cell in group['cells']:
    require(isinstance(cell,list) and len(cell)==3,'bad cell')
    i,depth,method=cell
    require(type(i) is int and type(depth) is int and 0<=depth<=60 and 0<=i<2**depth,'bad dyadic cell')
    require(method in ('p','t'),'unknown bound')
    l=a+(top-a)*Q(i,2**depth);u=a+(top-a)*Q(i+1,2**depth)
    require(l==last and l<u<=top,'density gap, overlap, or wrong endpoint')
    margin=gap_lower(k,t,min(t,mh),l,u,'power' if method=='p' else 'tail')
    require(margin is not None and margin>0,f'nonpositive leaf {k,t,ml,mh,i,depth}')
    self.minimum_prefix=margin if self.minimum_prefix is None else min(self.minimum_prefix,margin)
    last=u;self.leaves+=1;self.maxdepth=max(self.maxdepth,depth)
    if method=='p':self.power_leaves+=1
    else:self.tail_leaves+=1
   require(last==top,'density partition does not reach root upper bound')
  require(next_m==end+1,'incomplete outsider index set')
 def run(self):
  d=self.data
  require(d['schema']=='EB-prefix-v1' and d['cutoff']==256,'unexpected certificate domain')
  require(d['arithmetic_bits']==BITS==128,'unexpected arithmetic precision')
  self.verify_roots()
  expected={(k,t) for k in range(4,256) for t in range(3,k-1)}
  glob=unique_pairs(d['global'],'global')
  require(glob<=expected,'unexpected global pair')
  for k,t in sorted(glob):require(sharp_test(k,t).lo>0,f'global entropy test {k,t}')
  covered=set()
  for row in d['intermediate']:
   pair=(row['k'],row['t'])
   require(pair in expected and pair not in glob and pair not in covered,'duplicate or invalid intermediate pair')
   covered.add(pair);self.verify_groups(row,row['t'])
  require(glob|covered==expected,'missing intermediate-size index')
  expected_attachment=set(range(4,256));actual=set()
  for row in d['attachment']:
   k=row['k'];require(k in expected_attachment and k not in actual and row['t']==k-1,'invalid attachment row')
   actual.add(k);self.verify_groups(row,k if k<=5 else (4 if k==6 else 3))
  require(actual==expected_attachment,'missing attachment committee size')
  pen=unique_pairs(d['penultimate'],'penultimate')
  require(pen=={(k,M) for k in range(56,256) for M in range(3,k+1)},'missing or additional root comparison')
  for k,M in sorted(pen):
   l,u=self.getroot(k,M);margin=gap_lower(k,k-1,min(k-1,M),l,u)
   require(margin is not None and margin>0,f'penultimate root comparison {k,M}')
   if self.minimum_root is None or margin<self.minimum_root:self.minimum_root=margin;self.root_min_at=[k,M]
  return {'status':'PASS','cutoff':256,'fixed_point_bits':BITS,'finite_intermediate_pairs':len(expected),'global_entropy_pairs':len(glob),'interval_intermediate_pairs':len(covered),'attachment_rows':len(actual),'attachment_integer_pairs':256,'outsider_groups':self.groups,'density_leaves':self.leaves,'power_leaves':self.power_leaves,'tail_leaves':self.tail_leaves,'max_density_depth':self.maxdepth,'root_brackets_verified':len(self.roots),'root_brackets_used':len(self.used_roots),'penultimate_root_tests':len(pen),'minimum_prefix_leaf_gap_lower':[self.minimum_prefix,S],'minimum_penultimate_root_gap_lower':[self.minimum_root,S],'minimum_penultimate_root_gap_at':self.root_min_at,'coverage':'all required integer indices; exact closed density partitions; full-root endpoints included; outsider saturation handled analytically','proof_arithmetic':'integer directed rounding and atanh-series logarithm enclosures; no floating point'}

def main():
 if not __debug__:raise RuntimeError('Assertions must be enabled; do not use python -O')
 p=argparse.ArgumentParser();p.add_argument('certificate',nargs='?',default=str(Path(__file__).resolve().parents[1]/'data/eb_shared.json'));p.add_argument('--report',default='verification.json');args=p.parse_args()
 start=time.perf_counter();raw=Path(args.certificate).read_bytes();d=json.loads(raw)
 result=Verifier(d).run();result['seconds']=time.perf_counter()-start
 result['certificate_sha256']=hashlib.sha256(raw).hexdigest()
 Path(args.report).write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
