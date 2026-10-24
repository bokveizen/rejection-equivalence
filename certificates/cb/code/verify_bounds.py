"""Independent exact reconstruction of compact and scalar obligations."""
from fractions import Fraction as F
from pathlib import Path
import json,time
from exact_interval import I,S,rat,point,min_upper,max_upper,divergence,entropy,psi,check_remainders
ROOT=Path(__file__).resolve().parents[1]

def require(ok,msg):
    if not ok:raise ValueError(msg)

def tree(node,box,nd,accept,depth=0):
    require(depth<=100,'excessive subdivision depth')
    if type(node) is int and node==0:
        accept(box);return 1
    require(type(node) is list and len(node)==3,'malformed binary subdivision')
    axis=node[0];require(type(axis) is int and 0<=axis<nd,'bad axis')
    j=2*axis;m=(box[j]+box[j+1])/2
    l=list(box);r=list(box);l[j+1]=m;r[j]=m
    return tree(node[1],tuple(l),nd,accept,depth+1)+tree(node[2],tuple(r),nd,accept,depth+1)

def compact_accept(box):
    xl,xu,ml,mu=map(I,box);s=xu.sqrt();c=(1-s)**2
    opt=min(box[3],max(box[2],1/(1-box[1]))) if box[1]<1 else box[3]
    opt=I(opt)
    qu=min_upper(xu/(1+xu),rat(1,2),s*(-ml*c).exp(),xu*mu*(-ml*c).exp(),
          xu*mu*(-ml+rat(2,3)*xu*mu**2).exp(),
          opt*(1+xu)/(opt*(1+xu)+(opt*(1-xu)+1)**2))
    def psim(z):return z-z.log()+z*(-z).exp()-1
    v=min_upper(-(1-mu/256).log(),(max_upper(psim(ml),psim(mu))+(mu**2+2)/256)/256)
    require(qu.hi<xl.lo,('compact q not below quota',box))
    require((divergence(xl,qu)-v).lo>0,('compact positivity failed',box))

def large_accept(box):
    xl,xu=map(I,box);s=xu.sqrt()
    qu=min_upper(xu/(1+xu),rat(1,2),s*(-64*(1-s)**2).exp(),
                 64*(1+xu)/(64*(1+xu)+(64*(1-xu)+1)**2))
    require(qu.hi<xl.lo,('large q not below quota',box))
    require((divergence(xl,qu)-rat(4,3).log()).lo>0,('large positivity failed',box))

def verify_compact(data=None):
    if data is None:data=json.loads((ROOT/'tests/data/compact.json').read_text())
    require(set(data)=={'bounded_means','large_means'},'compact expected domains')
    return {'bounded_means':tree(data['bounded_means'],(F(1,100),F(1),F(1,2),F(64)),2,compact_accept),
            'large_means':tree(data['large_means'],(F(1,100),F(9,10)),1,large_accept)}

def verify_scalars():
    log2=I(2).log(); L=lambda p:-(1-p).log()
    B=lambda z:(1-z)*(log2+rat(9,2)*z)-entropy(z)
    pairs={
      'small_mean':2*(-I(1)).exp()-rat(16,50)-rat(18,256),
      'intermediate_mean':rat(143,100)*4-2*I(4).log()-2-4*(-I(4)).exp()-rat(18,256),
      'large_mean':3*(rat(81,100)*64-I(64).log()-1)-rat(4,3)*64,
      'large_fraction':divergence(rat(9,10),rat(1,2))-rat(4,3).log(),
      'small_witness_compact':3*divergence(rat(1,25),rat(1,4))-entropy(rat(1,25))-L(rat(1,4)),
      'middle_witness_compact':rat(16,625)*256/4-log2-L(rat(1,4)),
      'near_full_low_1':log2-2*(-rat(27,8)).exp()-rat(12,7).log(),
      'near_full_low_2':B(rat(1,4))-rat(12,7).log(),
      'near_full_low_3':B(rat(1,2))-rat(12,7).log(),
      'near_mid_d1':rat(15*255,32*16)-log2-1-I(256).log(),
      'near_mid_half':rat(15*128,32*16)-2*log2-1,
      'near_high_d1':rat(9*255,256)-rat(5,2)-I(256).log(),
      'near_high_half':rat(9,2)-rat(5,2)-log2,
      # A slightly extended analytical small-witness bridge, k>=48.
      'high_bridge_small':rat(3,2)*rat(45,48)**2/(1+rat(3,48))-entropy(rat(1,10))-log2,
      'high_bridge_middle':rat(48*81,2200)-2*log2,
      'full_root_at_20':rat(152,125).log()-(I(16).log()+1)/20,
      'full_row_lower':rat(3,2)+rat(152,625).log(),
      'm2_large_d':1-rat(25,6)*(-rat(3,2)).exp(),
    }
    for key,val in pairs.items():require(val.lo>0,('scalar failed',key,val))
    return len(pairs)

if __name__=='__main__':
    st=time.perf_counter();print('remainders',check_remainders(),flush=True)
    print('compact',verify_compact(),flush=True);print('scalars',verify_scalars(),flush=True)
    print('seconds',time.perf_counter()-st)

# Finite bridge: every integer k=3,...,255, t>=3, p<=1/2.
def lower_quotas(box):
    from math import ceil,floor
    kl,ku,xl,xu,pl,pu=box
    if kl==ku:
        low=max(3,ceil(xl*kl));high=min(kl,floor(xu*kl))
        if low>high:return None
        return F(low,kl),F(high,kl)
    low=max(xl,F(3,ku));high=min(xu,F(1))
    return None if low>high else (low,high)

def lower_leaf(box,code):
    from exact_interval import row
    from math import floor
    kl,ku,xl,xu,pl,pu=box
    qs=lower_quotas(box)
    if code==3:
        require(qs is None,('false empty box',box));return
    if code==2:
        require(pu<=F(1,ku+1),('false sparse box',box));return
    require(code in (0,1) and qs is not None,('bad lower leaf',box,code))
    xl,xu=map(I,qs);l,h=I(pl),I(pu)
    qu=min_upper(rat(1,2),xu/(1+xu),rat(1,2)*(-rat(9,8)*l*(1-xu)*I(kl).sqrt()).exp())
    if code==1:qu=min_upper(qu,row(floor(qs[1]*ku),kl,h,l))
    eta1=l*(1-l)**ku;eta2=h*(1-h)**ku
    # A lower endpoint is needed because D(x||eta) decreases in eta<x.
    el=min(eta1.lo,eta2.lo)
    candidates=[]
    if el>0:candidates.append(divergence(rat(1,kl),point(el)))
    if kl>=4:candidates.append(-(1-h).log())
    require(bool(candidates),('no upper JR bound',box))
    upper=min_upper(*candidates)
    require(qu.hi<xl.lo,('lower q not below quota',box))
    require((divergence(xl,qu)-upper).lo>0,('lower gap not positive',box,code))

def lower_tree(node,box,counts,depth=0):
    require(depth<=100,'excessive lower depth')
    if type(node) is int:
        lower_leaf(box,node);counts[node]+=1;return
    require(type(node) is list and len(node)==3,'incomplete lower tree')
    axis=node[0];require(type(axis) is int and axis in (0,1,2),'bad lower split')
    l=list(box);r=list(box)
    if axis==0:
        require(box[0]<box[1],'splitting singleton integer range')
        m=(box[0]+box[1])//2;l[1]=m;r[0]=m+1
    else:
        j=2*axis;m=(box[j]+box[j+1])/2;l[j+1]=m;r[j]=m
    lower_tree(node[1],tuple(l),counts,depth+1);lower_tree(node[2],tuple(r),counts,depth+1)

def verify_lower(node=None):
    if node is None:node=json.loads((ROOT/'data/cb_1.json').read_text())
    counts=[0]*4
    lower_tree(node,(3,255,F(0),F(1),F(1,256),F(1,2)),counts)
    return {'leaves':sum(counts),'simple_binomial_sparse_empty':counts,'k_range':[3,255]}
