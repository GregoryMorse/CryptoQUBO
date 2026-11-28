"""Rebuild the lower carry domain after appending a repeated m/16 digit.

Unlike m/8, this digit can turn old512-invalid words into child-valid words.
Classifying them as permanently invalid silently excludes this architecture.
Retain the checked P256 domain, but classify EVERY care word after its digit
shift. All fourteen physical coordinates remain in the quadratic energy.
This is a finite restricted family, not an all-width separator theorem.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_dyadic_released_top_pair_lift import released_domain
from scripts.probe_dyadic_repeated_input_lift import required
from scripts.search_dyadic_controller_coupled_sat_lp import all_physical_decoder,all_physical_accept
from scripts.polish_streaming_fixed_leaf import features,atomic_json


def smaller_digit_lower_carry(x,y,r,multiplier=1):
    """Arithmetic ONLY: m/16 shifts preserve mod(m/2), not necessarily modm."""
    if (type(r) is not int or r<8 or type(multiplier) is not int or
        multiplier not in range(1,32,2)):
        raise ValueError('r>=8 and odd multiplier1..31 required')
    m=1<<r;w=multiplier*(m//16)
    if x*y%(m//2)!=1 or x%2!=1 or y%2!=1:raise ValueError('odd inverse-mod(m/2) pair required')
    difference=(x-w)*(y+w)-x*y
    if difference%(m//2):raise AssertionError('retained lower congruence not preserved')
    effect=(difference//(m//2))%2
    if effect!=(((y>>1)^(y>>2))&1):raise AssertionError('uniform lower carry effect failed')
    return effect


def make_small_digit_case(parent,*,multiplier=1,d=1):
    if type(multiplier) is not int or multiplier not in range(1,32,2) or d not in (0,1):
        raise ValueError('odd multiplier1..31 and Boolean high lift required')
    full=released_domain(parent,2);base=full['g'];m=base['modulus'];old=base['old']
    if m!=512 or old!=12 or base['core']!=14:raise ValueError('bounded current512 parent required')
    care=full['care_words'];bits=features(care,14)[0].astype(np.int64)
    x=base['output_offset']+bits[:,:old] @ np.asarray(base['output_weights'],dtype=np.int64)
    y=base['input_offset']+bits[:,:old] @ np.asarray(base['input_weights'],dtype=np.int64)
    if np.any(x*y%(m//2)!=1):raise AssertionError('retained domain is not a lower inverse domain')
    w=multiplier*(m//16);additions=(((-w+m*d)%(2*m),w%(2*m)),(m,m))
    ax=x+bits[:,old:] @ np.asarray([a for a,_ in additions],dtype=np.int64)
    ay=y+bits[:,old:] @ np.asarray([b for _,b in additions],dtype=np.int64)
    if np.any(ax*ay%(m//2)!=1):raise AssertionError('new digit lost the retained congruence')
    semantic=(ax*ay)%m==1
    old_words=care[::4]&np.uint64((1<<old)-1)
    old_bits=bits[::4,:old];old_carry=(((x[::4]*y[::4]-1)//m)%2).astype(np.int8)
    parent_rows=np.repeat(np.arange(len(old_words)),4)[semantic]
    true_carry=(((ax[semantic]*ay[semantic]-1)//m)%2).astype(np.int8)
    g=dict(base,words=care[semantic],matrix=full['care_matrix'][semantic],
        phase_matrix=np.column_stack((np.ones(len(old_words),dtype=np.int8),old_bits.astype(np.int8))),
        carry=old_carry,parent_rows=parent_rows)
    transition=true_carry^old_carry[parent_rows]
    inputs=ay[semantic]%(2*m)
    groups={unit:np.flatnonzero(inputs==unit) for unit in range(1,2*m,2)}
    if any(not len(rows) for rows in groups.values()):raise AssertionError('actual child input unit has no care representation')
    old_invalid=(x*y)%m!=1
    rebuilt=dict(full,invalid_matrix=full['care_matrix'][~semantic])
    return dict(g=g,parent=parent,d=d,control=False,additions=additions,transition=transition,groups=groups,
        repeated_digit_multiplier=multiplier,new_digit_denominator=16,
        case=dict(full=rebuilt,reduced=dict(invalid_matrix=rebuilt['invalid_matrix']),physical_variables=14),
        care_words=care,care_semantic_mask=semantic,old_care_inputs=y,
        old_care_outputs=x,shifted_care_inputs=ay,shifted_care_outputs=ax,
        newly_available_old512_invalid_rows=int(np.sum(semantic & old_invalid)),
        discarded_old512_valid_rows=int(np.sum(~semantic & ~old_invalid)),
        search_architecture='smaller_digit_released_lower_carry',shared_XOR_prefixes=True,
        scope='fixed contextual512 decoders; m/16 digit; retainedP256 zero domain; rebuild lower512 validity AFTER digit; arbitrary quadratic energy on14physical coordinates; ANY actual1024 unit; no RUP master bound relaxation')


def small_digit_decoder(case,phase):
    leaf=all_physical_decoder(case,phase)
    leaf.update(construction='smaller_digit_released_lower_carry',new_digit_denominator=16,
        new_digit_high_lift=case['d'],
        lower512_domain_rebuilt_after_new_digit=True,
        all_decoded_valid_parent_representations_available=False,
        retained_domain_modulus=256,discarded_valid_aliases_permitted_with_complete_ANY_audit=True)
    return leaf


def small_digit_accept(case,phase,values,selected):
    leaf=all_physical_accept(case,phase,values,selected)
    if leaf:
        decoder=small_digit_decoder(case,phase)
        leaf.update({key:value for key,value in decoder.items() if key not in ('coefficients','verification','metrics')})
    return leaf


def phase_census(case,*,chunk=256):
    """Exact arithmetic census only; avoid building an oversized SAT master."""
    if type(chunk) is not int or not 1<=chunk<=256:raise ValueError('phase chunk1..256 required')
    g=case['g'];width=g['phase_matrix'].shape[1]
    if width!=13 or g['core']!=14 or len(g['matrix'])>4096:
        raise ValueError('bounded finite14-coordinate phase geometry required')
    phases=[];minimum_groups=512;maximum_groups=0
    for start in range(0,1<<width,chunk):
        words=np.arange(start,min(start+chunk,1<<width),dtype=np.uint64)
        bits=((words[:,None]>>np.arange(width,dtype=np.uint64))&1).astype(np.int64)
        residual=(g['carry'][:,None]+g['phase_matrix'].astype(np.int64) @ bits.T)%2
        valid=(residual[g['parent_rows']]^case['transition'][:,None])==0
        counts=sum(np.any(valid[rows],axis=0).astype(np.int16) for rows in case['groups'].values())
        minimum_groups=min(minimum_groups,int(counts.min()));maximum_groups=max(maximum_groups,int(counts.max()))
        phases.extend(map(int,words[counts==512]))
    return dict(arithmetic_admissible_phases=phases,total_affine_phases=1<<width,
        minimum_arithmetic_group_coverage=minimum_groups,maximum_arithmetic_group_coverage=maximum_groups,
        complete_finite_phase_census=True,coefficient_solver_invoked=False)


def survey(parent,output,multipliers=(1,3,5,9,17)):
    started=time.monotonic();results=[]
    for multiplier in multipliers:
        case=make_small_digit_case(parent,multiplier=multiplier);census=phase_census(case)
        results.append(dict(multiplier=multiplier,new_digit=case['additions'][0],
            physical_variables=14,semantic_rows=len(case['g']['matrix']),
            invalid_rows=len(case['case']['reduced']['invalid_matrix']),
            newly_available_old512_invalid_rows=case['newly_available_old512_invalid_rows'],
            discarded_old512_valid_rows=case['discarded_old512_valid_rows'],**census))
    record=dict(format='cryptoqubo.smaller-digit-domain-survey.v1',results=results,
        parent_decoder_sha256=hashlib.sha256(json.dumps(parent,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,record)
    print(dict(results=[{k:r[k] for k in ('multiplier','semantic_rows','newly_available_old512_invalid_rows')}|
        {'admissible_phases':len(r['arithmetic_admissible_phases'])} for r in results],seconds=record['seconds']),flush=True)
    return record


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path,required=True);parser.add_argument('--index',type=int,required=True)
    parser.add_argument('--multipliers',type=int,nargs='+',default=[1,3,5,9,17]);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();parent=json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate']
    survey(parent,args.output,tuple(args.multipliers))
