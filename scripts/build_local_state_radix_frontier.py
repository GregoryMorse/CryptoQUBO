"""Arithmetic state-radix frontier from two independently verified parents.

Uses ordinary complete digits, all one-step lifts of the lower parent's
local radix, and covering single-deletions of the higher parent's radix.
Neither state coverage nor this finite grammar proves a separator exists.
"""
from pathlib import Path
import argparse,hashlib,json,math,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.order_two_decoder_quotient import (
    complete_local_integer_radices,lifted_cyclic_state_radices,single_deletion_cyclic_radices)
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def component(parent,side):
    verify_shared_leaf(parent);m=parent['modulus'];other='right'if side=='left'else'left'
    indices=[i for i,(a,b)in enumerate(zip(parent[side+'_weights'],parent[other+'_weights']))if a and not b]
    if not 2<=len(indices)<=6:raise ValueError('bounded pure-port state component required')
    divisor=math.gcd(m,*[parent[side+'_weights'][i]for i in indices]);order=m//divisor
    if not 2<=order<=16 or order&(order-1):raise ValueError('small dyadic residual state group required')
    return dict(indices=indices,divisor=divisor,order=order,
                weights=[parent[side+'_weights'][i]//divisor%order for i in indices])


def build(old_parent,new_parent,digits,side='left'):
    if side not in('left','right')or type(digits)is not int or not 1<=digits<=6:
        raise ValueError('literal port and bounded target digit count required')
    old=component(old_parent,side);new=component(new_parent,side)
    if new_parent['modulus']!=2*old_parent['modulus']or new['order']!=2*old['order']:
        raise ValueError('one dyadic width lift required')
    candidates={}
    def add(weights,origin):
        if len(weights)!=digits:return
        candidates.setdefault(tuple(weights),[]).append(origin)
    for weights in lifted_cyclic_state_radices(old['weights'],old['order']):add(weights,'all_one_step_parent_digit_lifts')
    for weights in single_deletion_cyclic_radices(new['weights'],new['order']):add(weights,'covering_single_deletion_of_verified_new_parent')
    for weights in complete_local_integer_radices(new['order'],digits):add(weights,'complete_positive_digits_with_sum_order_minus_one')
    rank=lambda item:(0 if 'all_one_step_parent_digit_lifts'in item[1]else
                      1 if 'covering_single_deletion_of_verified_new_parent'in item[1]else 2,item[0])
    return dict(old_component=old,new_component=new,target_digits=digits,port=side,
        old_parent_fingerprint=inverse_leaf_fingerprint(old_parent),new_parent_fingerprint=inverse_leaf_fingerprint(new_parent),
        candidates=[dict(radix=list(weights),origins=origins)for weights,origins in sorted(candidates.items(),key=rank)],
        all_one_step_lifts_enumerated=True,arbitrary_radix_exhaustion_NOT_claimed=True,
        quadratic_separator_feasibility_NOT_implied=True)


def replay(report,source_loader=None):
    parents=[]
    for ref in report['sources']:
        raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('local radix frontier source changed')
        parents.append(json.loads(raw)['source_parent'])
    expected=build(*parents,report['frontier']['target_digits'],report['frontier']['port'])
    if expected!=report['frontier']:raise ValueError('local radix lineage frontier changed')
    return dict(verified_parent_formulas=2,arithmetic_radix_candidates=len(expected['candidates']),
                separator_or_uniform_recurrence_NOT_claimed=True)


def run(old_source,new_source,output,digits,side='left'):
    if output.exists():raise ValueError('fresh local radix frontier required')
    parents=[];refs=[]
    for path in(old_source,new_source):
        raw=path.read_bytes();parents.append(json.loads(raw)['source_parent'])
        refs.append(dict(path=path.as_posix(),sha256=hashlib.sha256(raw).hexdigest()))
    report=dict(format='cryptoqubo.local-state-radix-frontier.v1',status='finite_arithmetic_local_radix_frontier_complete',
        sources=refs,frontier=build(*parents,digits,side),public_catalog_mutated=False)
    report['independent_replay']=replay(report);atomic_json(output,report)
    print('LOCAL_RADIX_FRONTIER',report['independent_replay'],flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--old-source',type=Path,required=True);p.add_argument('--new-source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--digits',type=int,required=True)
    p.add_argument('--side',choices=('left','right'),default='left');a=p.parse_args()
    run(a.old_source,a.new_source,a.output,a.digits,a.side)
