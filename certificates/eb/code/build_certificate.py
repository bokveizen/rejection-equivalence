#!/usr/bin/env python3
"""Untrusted search/construction. Run verify_certificate.py independently."""
import json, math, time, argparse
from fractions import Fraction as Q
from pathlib import Path
from rigorous import S,BITS
from predicates import full_gap,gap_lower,sharp_test

class Builder:
 def __init__(self,cutoff=256):
  self.data={'schema':'EB-prefix-v1','cutoff':cutoff,'arithmetic_bits':BITS,'root_denominator':2**44,'roots':{},'global':[],'intermediate':[],'attachment':[],'penultimate':[]}
  self.roots={};self.start=time.perf_counter();self.nleaf=0;self.minmargin=None
 def root(self,k,r):
  if (k,r) in self.roots:return self.roots[k,r]
  ent=math.log(k)-(1-1/k)*math.log(k-1)
  def f(p):
   return ent-(k-1/k)*math.log(p)-math.log(-math.expm1(r*math.log(p))/(1-p))+(1-1/k)*math.log1p(-p*(1-p)**k)
  a=.5;b=1-1e-15
  for _ in range(56):
   m=(a+b)/2
   if f(m)>0:a=m
   else:b=m
  den=self.data['root_denominator'];n=math.floor((a+b)/2*den)
  w=2
  while True:
   l=Q(n-w,den);u=Q(n+w+1,den)
   if full_gap(k,r,l).lo>0 and full_gap(k,r,u).hi<0:break
   w*=2
   if w>65536:raise RuntimeError(('root bracket failed',k,r))
  self.roots[k,r]=(l,u);self.data['roots'][f'{k},{r}']=[n-w,n+w+1]
  return l,u
 def record_margin(self,v):
  if v is not None and (self.minmargin is None or v<self.minmargin):self.minmargin=v
 def cover(self,k,t,nu,upper,maxdepth=34,maxleaves=2000):
  a=Q(1,k+1);leaves=[];stack=[(0,0)];minimum=None
  while stack:
   i,dep=stack.pop();l=a+(upper-a)*Q(i,2**dep);u=a+(upper-a)*Q(i+1,2**dep)
   v=gap_lower(k,t,nu,l,u,'power');method='p'
   if v is None or v<=0:
    v=gap_lower(k,t,nu,l,u,'tail');method='t'
   if v is not None and v>0:
    leaves.append([i,dep,method]);minimum=v if minimum is None else min(minimum,v)
   else:
    if dep>=maxdepth or len(leaves)+len(stack)>maxleaves:return None
    stack.append((2*i+1,dep+1));stack.append((2*i,dep+1))
  return leaves,minimum
 def groups(self,k,t,lo,hi):
  l,u=self.root(k,lo)
  v=gap_lower(k,t,min(t,hi),l,u)
  got=None
  if v is not None and v>0:got=self.cover(k,t,min(t,hi),u)
  if got is None:
   if lo==hi:raise RuntimeError(('unresolved singleton',k,t,lo))
   m=(lo+hi)//2
   return self.groups(k,t,lo,m)+self.groups(k,t,m+1,hi)
  leaves,minimum=got;self.nleaf+=len(leaves);self.record_margin(minimum)
  return [{'lo':lo,'hi':hi,'cells':leaves}]
 def run(self,out):
  K=self.data['cutoff']
  for k in range(4,K):
   for t in range(3,k-1):
    j=sharp_test(k,t)
    if j.lo>0:self.data['global'].append([k,t])
    else:self.data['intermediate'].append({'k':k,'t':t,'groups':self.groups(k,t,3,t)})
   if k%10==0:print('A k',k,'global',len(self.data['global']),'pairs',len(self.data['intermediate']),'leaves',self.nleaf,'roots',len(self.roots),'seconds',round(time.perf_counter()-self.start,2),flush=True)
  for k in range(4,K):
   hi=k if k<=5 else (4 if k==6 else 3)
   self.data['attachment'].append({'k':k,'t':k-1,'groups':self.groups(k,k-1,3,hi)})
  print('C complete','leaves',self.nleaf,'seconds',round(time.perf_counter()-self.start,2),flush=True)
  for k in range(56,K):
   for M in range(3,k+1):
    l,u=self.root(k,M)
    margin=gap_lower(k,k-1,min(k-1,M),l,u)
    if margin is None or margin<=0:raise RuntimeError(('B failed',k,M,margin))
    self.record_margin(margin);self.data['penultimate'].append([k,M])
   if k%10==0:print('B k',k,'root tests',len(self.data['penultimate']),'roots',len(self.roots),'seconds',round(time.perf_counter()-self.start,2),flush=True)
  self.data['construction']={'seconds':time.perf_counter()-self.start,'prefix_leaves':self.nleaf,'minimum_checked_gap_lower':[self.minmargin,S]}
  Path(out).write_text(json.dumps(self.data,separators=(',',':'))+'\n')
  print('BUILT',out,'bytes',Path(out).stat().st_size,'seconds',self.data['construction']['seconds'],flush=True)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--cutoff',type=int,default=256);p.add_argument('--output',default='certificate.json');args=p.parse_args()
 Builder(args.cutoff).run(args.output)
