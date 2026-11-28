"""Independent scalar-domain and exact arithmetic-clause replay."""
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.search_dyadic_sat_lp_any import verify_rup_proof
from scripts.polish_streaming_fixed_leaf import atomic_json


def scalar_window_aliases(base,word,axes,*,maximum_axes=12):
    if not 1<=maximum_axes<=18 or len(axes)>maximum_axes or len(set(axes))!=len(axes) or any(base['right_weights'][i] for i in axes):
        raise ValueError('bounded distinct left-only window required')
    fixed=word&~sum(1<<i for i in axes);answer=[];m=base['modulus']
    for z in range(1<<len(axes)):
        w=fixed|sum((z>>j&1)<<i for j,i in enumerate(axes))
        x=(base['left_offset']+sum(c*(w>>i&1) for i,c in enumerate(base['left_weights'])))%m
        y=(base['right_offset']+sum(c*(w>>i&1) for i,c in enumerate(base['right_weights'])))%m
        if x*y%m==1:answer.append(w)
    return tuple(sorted(answer))


def run(source,face_proof,direction,crossings,output):
    data=json.loads(source.read_text());face=json.loads(face_proof.read_text());d=json.loads(direction.read_text());trace=json.loads(crossings.read_text())
    if data['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest():raise ValueError('different frozen source face')
    base=face['core_decoder'];n=base['width'];mask=(1<<n)-1;old=set(face['zero_face']['selected_zero_words'])
    reps=tuple(data['representatives'])
    if reps!=tuple(d['released_antipodal_pair_words']):raise ValueError('different collective block')
    quarter=tuple(i for i,(l,r) in enumerate(zip(base['left_weights'],base['right_weights'])) if l and not r and l%(base['modulus']//4)==0)
    changed=0
    for r in trace['records']:changed|=r['original_word']^r['new_word']
    lower=tuple(i for i in range(n) if changed>>i&1 and i not in quarter);axes=tuple(sorted((*quarter,*lower)))
    if axes!=tuple(data['window_axes']) or lower!=tuple(data['observed_lower_axes']):raise ValueError('unreported window restriction')
    fixed=old-{w for a in reps for w in (a,mask^a)};variables={};clauses=[];next_var=1
    for a,domain,group in zip(reps,data['domains'],data['selector_groups']):
        expected=tuple(w for w in scalar_window_aliases(base,a,axes) if w!=a)
        if tuple(domain)!=expected or list(group)!=list(range(next_var,next_var+len(domain))):raise ValueError('omitted alias or changed selector mapping')
        for w,v in zip(domain,group):
            if w in variables or mask^w in variables or w in fixed or mask^w in fixed:raise ValueError('overlapping domains')
            variables[w]=variables[mask^w]=v
        next_var+=len(domain);clauses.append(list(group));clauses.extend([-a,-b] for a,b in combinations(group,2))
    if len(data['domains'])!=len(reps) or len(data['selector_groups'])!=len(reps) or clauses!=data['initial_clauses']:
        raise ValueError('master grammar is incomplete or modified')
    case=dict(base,selected=tuple(sorted(fixed|set(variables))))
    for cut in data['cuts']:
        replay_farkas(case,cut['proof']);literals=set()
        for w,_weight in cut['proof']['zero_word_weights']:
            if w not in fixed:
                if w not in variables:raise ValueError('cut depends on a zero outside the grammar')
                literals.add(-variables[w])
        if not literals or sorted(literals)!=cut['clause']:raise ValueError('incorrect conditional cube clause')
        clauses.append(cut['clause'])
    result=dict(format='cryptoqubo.independent-collective-alias-cube-benders.v1',cuts_replayed=len(data['cuts']),
        domains_complete_for_this_window=True,domain_sizes=list(map(len,data['domains'])),window_axes=axes,
        no_general_leaf_infeasibility_or_QUBO_feasibility_claim=True)
    if data['status'].startswith('exact_UNSAT_ONLY'):
        result.update(status='exact_UNSAT_ONLY_declared_nonidentity_window',RUP=verify_rup_proof(clauses,data['RUP']))
    elif data['status']=='native_cube_survivor_NOT_QUBO_feasibility':
        chosen=data['chosen_words'];selected=fixed|{w for a in chosen for w in (a,mask^a)}
        if len(chosen)!=len(reps) or selected!=set(data['selected_zero_words']):raise ValueError('wrong survivor chart')
        truth=set()
        for a,domain in zip(chosen,data['domains']):
            if a not in domain:raise ValueError('survivor outside its domain')
            truth.add(variables[a])
        if any(not any((v in truth) if v>0 else (-v not in truth) for v in c) for c in clauses):raise ValueError('survivor violates a learned clause')
        result.update(status='verified_chart_and_all_learned_clauses_ONLY',selected_zero_words=sorted(selected),
            full_cube_quadratic_separability_STILL_REQUIRED=True)
    else:result['status']='verified_partial_search_only'
    atomic_json(output,result);print({k:v for k,v in result.items() if k!='selected_zero_words'},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--face-proof',type=Path,required=True);p.add_argument('--direction',type=Path,required=True)
    p.add_argument('--crossings',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.source,a.face_proof,a.direction,a.crossings,a.output)
