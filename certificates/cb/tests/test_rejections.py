"""Adversarial certificate-format and mathematical-sign regression tests."""
import json,copy
from pathlib import Path
from fractions import Fraction as F
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'code'))
from verify_bounds import verify_compact,lower_leaf
from verify_high import verify_high,pos_tree,bracket
from verify_small import verify_small,neg_tree
ROOT=Path(__file__).resolve().parents[1]

def verify_rejections():
    rejected=[]
    def reject(name,fn):
        try:fn()
        except (ValueError,ArithmeticError,AssertionError,TypeError,IndexError,KeyError):
            rejected.append(name);return
        raise RuntimeError('INVALID CERTIFICATE ACCEPTED: '+name)
    high=json.loads((ROOT/'data/cb_2.json').read_text())
    small=json.loads((ROOT/'data/cb_3.json').read_text())
    compact=json.loads((ROOT/'tests/data/compact.json').read_text())
    h=copy.deepcopy(high);h['records'].pop()
    reject('omitted_high_pair',lambda:verify_high(h))
    h2=copy.deepcopy(high);h2['records'][0]['a']+=1
    reject('wrong_or_duplicated_high_index',lambda:verify_high(h2))
    idx=next(i for i,r in enumerate(high['records']) if r['cut']>1)
    h3=copy.deepcopy(high);h3['records'][idx]['trees'].pop()
    reject('omitted_residual_deficit',lambda:verify_high(h3))
    h4=copy.deepcopy(high);h4['records'][idx].update(cut=1,bracket=None,trees=[])
    reject('unjustified_pruning',lambda:verify_high(h4))
    reject('missing_positive_child',lambda:pos_tree(5,4,1,F(1,2),F(3,5),[0]))
    reject('saved_PASS_not_a_certificate',lambda:pos_tree(5,4,1,F(1,2),F(3,5),{'PASS':True}))
    reject('bad_root_endpoints',lambda:bracket(5,4,[51,51],100,F(1)))
    first=next(r for r in small['records'] if r['kind']=='penultimate')
    k,M=first['k'],first['M'];u=F(first['root_bracket'][1],small['denominator'])
    reject('false_positive_whole_interval',lambda:pos_tree(k,min(k-1,M),1,u,u,0))
    reject('false_negative_attachment',lambda:neg_tree(k,min(k-1,M),1,F(1,2),F(1,2),0))
    s=copy.deepcopy(small);s['records'].pop()
    reject('omitted_small_dimension',lambda:verify_small(s))
    s2=copy.deepcopy(small);s2['records'][0]['kind']='undecided'
    reject('undecided_first_mechanism',lambda:verify_small(s2))
    s3=copy.deepcopy(small);s3['records'][0]['positive'].append(0)
    reject('unexpected_or_duplicate_size',lambda:verify_small(s3))
    root=(3,255,F(0),F(1),F(1,256),F(1,2))
    reject('false_empty_lower_box',lambda:lower_leaf(root,3))
    reject('false_sparse_lower_box',lambda:lower_leaf(root,2))
    c=copy.deepcopy(compact);c['bounded_means']=[0,0]
    reject('missing_compact_child',lambda:verify_compact(c))
    return {'invalid_certificates_rejected':len(rejected),'tests':rejected}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    print(verify_rejections())
