#!/usr/bin/env python3
"""Joint ANY-fiber replacement of three dyadic half-weight states by two.

Choose either valid parity code on EACH correct parent row simultaneously
with a quadratic separator. Coefficients are continuous and UNBOUNDED in
the feasibility MIP; integer coefficient recovery and a complete cell audit
are compulsory. Incorrect parent states are repaired with known nonnegative
majority-domain penalties. No Sidon proxy or fixed replacement truth table.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_dyadic_half_weight_state_fold import chart
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json,score
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.dyadic_terminal_fold_qubo import LEFT,RIGHT,folded_bits
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics


def geometry(parents,labels,output_rule='xor'):
    parents=np.asarray(parents,dtype=np.int64);labels=np.asarray(labels,dtype=np.int64)
    if parents.ndim!=2 or labels.shape!=(len(parents),) or np.any((parents!=0)&(parents!=1)) or np.any((labels!=0)&(labels!=1)):
        raise ValueError('Boolean parents and one parity label per row required')
    d=parents.shape[1];n=d+2
    words=parents@np.asarray([1<<i for i in range(d)],dtype=np.int64)
    allwords=np.concatenate([words|(code<<d) for code in range(4)]).astype(np.uint64)
    _,matrix=features(allwords,n)
    if output_rule not in ('xor','first_bit'):raise ValueError('known output semantic rule required')
    parity=np.repeat([0,1,1,0] if output_rule=='xor' else [0,1,0,1],len(parents))
    threshold=(parity!=np.tile(labels,4)).astype(np.int64)
    return dict(n=n,d=d,rows=len(parents),parents=parents,labels=labels,base_words=words,output_rule=output_rule,
        all_words=allwords,matrix=matrix,threshold=threshold)


def selected_rows(case,selection):
    selection=np.asarray(selection,dtype=np.int64)
    if selection.shape!=(case['rows'],) or np.any((selection!=0)&(selection!=1)):
        raise ValueError('one Boolean representative choice per parent row')
    if case.get('output_rule','xor')=='xor':
        codes=np.where(case['labels']==0,np.where(selection==0,0,3),np.where(selection==0,1,2))
    else:codes=case['labels']+2*selection
    indices=codes*case['rows']+np.arange(case['rows'])
    return case['matrix'][indices],case['all_words'][indices]


def check_rows(case,q,selection):
    zeros,_=selected_rows(case,selection);q=np.asarray(q,dtype=np.int64)
    return bool(not np.any(zeros@q) and np.all(case['matrix']@q>=case['threshold']))


def normalize_fixed_chart(case,selection,env,values=None):
    """Uncapped LP normalization only AFTER representative feasibility."""
    import gurobipy as gp
    zeros,chosen=selected_rows(case,selection);record=dict(status='unknown')
    with gp.Model('normalize_feasible_parity_chart',env=env) as model:
        model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1
        model.Params.TimeLimit=5;model.Params.FeasibilityTol=1e-9
        coef=model.addMVar(case['matrix'].shape[1],lb=-gp.GRB.INFINITY);radius=model.addVar(lb=0)
        model.addMConstr(zeros.astype(float),coef,gp.GRB.EQUAL,np.zeros(len(zeros)))
        model.addMConstr(case['matrix'].astype(float),coef,gp.GRB.GREATER_EQUAL,case['threshold'].astype(float))
        model.addConstr(coef<=radius);model.addConstr(coef>=-radius);model.setObjective(radius)
        model.optimize()
        if model.SolCount:values=coef.X;record['fixed_chart_numeric_norm']=float(radius.X)
    if values is None:return record
    for candidate in common_denominator_candidates(values,zeros,maximum=100000,denominator_limit=256):
        if check_rows(case,candidate,selection):
            record.update(status='integer_functional_sat',coefficients=candidate,selection=tuple(map(int,selection)),
                chosen_words=tuple(map(int,chosen)),integer_functional_rows_verified=True);break
    return record


def solve_rows(case,env,seconds=35,seed=0,hint=None):
    import gurobipy as gp
    started=time.monotonic();record=dict(status='unknown',continuous_coefficients_unbounded=True,
        parents=case['rows'],variables=case['n'],binary_choices=case['rows'],seed=seed)
    with gp.Model('joint_any_parity_fibers',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.TimeLimit=seconds
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.Seed=seed
        q=model.addMVar(case['matrix'].shape[1],lb=-gp.GRB.INFINITY)
        choice=model.addVars(case['rows'],vtype=gp.GRB.BINARY)
        model.addMConstr(case['matrix'].astype(float),q,gp.GRB.GREATER_EQUAL,case['threshold'].astype(float))
        variables=q.tolist()
        for row,label in enumerate(case['labels']):
            if case.get('output_rule','xor')=='xor':first,second=((0,3) if label==0 else (1,2))
            else:first,second=(int(label),int(label)+2)
            for alternative,code in enumerate((first,second)):
                feature=case['matrix'][code*case['rows']+row];nonzero=np.flatnonzero(feature)
                expression=gp.LinExpr(feature[nonzero].astype(float).tolist(),[variables[i] for i in nonzero])
                model.addGenConstrIndicator(choice[row],alternative,expression,gp.GRB.EQUAL,0)
            if hint is not None:choice[row].VarHintVal=int(hint[row])
        # Simultaneously complementing both equal-half-weight ports preserves
        # the decoder. Fix the first representative using this exact gauge.
        choice[0].LB=choice[0].UB=0
        model.setObjective(0);model.optimize()
        record.update(numeric_status=int(model.Status),seconds=time.monotonic()-started,
            solutions=int(model.SolCount),node_count=float(model.NodeCount))
        if not model.SolCount:return record
        selection=tuple(int(choice[i].X>.5) for i in range(case['rows']))
        zeros,chosen=selected_rows(case,selection);values=q.X
    # Feasibility has already succeeded. Normalize its FIXED representative
    # chart by an uncapped continuous norm LP; this is not bounded-Q search.
    record.update(normalize_fixed_chart(case,selection,env,values))
    record['seconds']=time.monotonic()-started
    return record


def finite_case(output_rule='xor'):
    old=chart((9,10,11));parents=((old['words'][:,None]>>np.arange(17,dtype=np.uint64))&1).astype(np.int64)
    case=geometry(parents,(old['words']>>17).astype(np.int64),output_rule)
    c,linear,pairs=_zero_auxiliary_terms(old['domain'],18)
    if linear[-1] or any(value for (i,j),value in pairs.items() if j==17):raise AssertionError('output entered parent domain')
    case.update(domain=tuple(_zero_auxiliary_vector(c,[*linear,0],pairs)),
        left=(*LEFT[:11],*LEFT[11:20],2048,2048 if output_rule=='xor' else 0),right=(*RIGHT,*([0]*11)),kept=old['kept'])
    return case


def sparse_energy(q,n,words):
    c,linear,pairs=_zero_auxiliary_terms(q,n)
    bits=[((words>>i)&1).astype(np.int64) for i in range(n)]
    energy=np.full(len(words),c,dtype=np.int64)
    for i,value in enumerate(linear):
        if value:energy+=value*bits[i]
    for (i,j),value in pairs.items():
        if value:energy+=value*bits[i]*bits[j]
    return energy


def repair_cell(case,bare):
    n=case['n'];domain=case['domain'];weight=0;inside_words=[]
    if sum(map(abs,bare))+sum(map(abs,domain))>=2**50:raise ValueError('unsafe integer coefficient norm')
    for start in range(0,1<<n,16384):
        words=np.arange(start,min(start+16384,1<<n),dtype=np.uint64)
        p=sparse_energy(domain,n,words);e=sparse_energy(bare,n,words)
        if np.any(p<0):raise AssertionError('negative parent-domain energy')
        inside_words.extend(map(int,words[p==0]))
        if np.any(p>0):weight=max(weight,int(np.max((p[p>0]-e[p>0])//p[p>0])))
    if sorted(inside_words)!=sorted(map(int,case['all_words'])):raise AssertionError('parent domain has extra or missing zeros')
    q=tuple(a+weight*b for a,b in zip(bare,domain));zeros=[];covered=set();gap=None
    for start in range(0,1<<n,16384):
        words=np.arange(start,min(start+16384,1<<n),dtype=np.uint64);e=sparse_energy(q,n,words)
        raw=(words&255).astype(np.int64)
        parents_correct=(words&((1<<17)-1))==case['base_words'][raw]
        outputs=((words>>17)&1)
        if case.get('output_rule','xor')=='xor':outputs^=((words>>18)&1)
        valid=parents_correct&(outputs==case['labels'][raw])
        if np.any(e<0) or np.any(e[~valid]<1):raise AssertionError('complete ANY-cell separation failed')
        for word in words[e==0]:zeros.append(int(word));covered.add(int(word)&255)
        at=int(e[~valid].min());gap=at if gap is None else min(gap,at)
    if covered!=set(range(256)):raise AssertionError('ANY cell misses a parent fiber')
    return q,dict(assignments=1<<n,zero_words=zeros,covered_parent_rows=len(covered),invalid_gap=gap,
        parent_domain_weight=weight,integer_arithmetic=True,any_valid_parity_representative=True)


def embed_shared(case,q,audit):
    n=22;nodes=(*range(8),*range(11,22));c,linear,pairs=_zero_auxiliary_terms(q,19)
    new_linear=[0]*n;new_pairs={}
    for i,v in enumerate(linear):new_linear[nodes[i]]=v
    for (i,j),v in pairs.items():new_pairs[nodes[i],nodes[j]]=v
    result=dict(modulus=4096,target=1,variables=n,auxiliary_bits=sum(not a and not b for a,b in zip(case['left'],case['right'])),left_offset=1,right_offset=1,
        left_weights=case['left'],right_weights=case['right'],coefficients=tuple(_zero_auxiliary_vector(c,new_linear,new_pairs)),
        cell_coefficients=q,cell_audit=audit,interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False)
    result['verification']=verify_shared_leaf(result);result['metrics']=metrics(result)
    return result


def search(output,seconds,seed=0,control=False):
    import gurobipy as gp
    case=finite_case();old=np.asarray([folded_bits(tuple((word>>j)&1 for j in range(8))) for word in range(256)])
    hint=old[:,8+9]^case['labels']
    if control:
        case['labels']=(old[:,8+9]^old[:,8+10]).astype(np.int64)
        case.update(geometry(case['parents'],case['labels']));hint=old[:,8+9]^case['labels']
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        result=solve_rows(case,env,seconds,seed,hint)
    report=dict(format='cryptoqubo.functional-two-state-parity.v1',control=control,
        public_catalog_mutated=False,exhaustive_radix_search=False,global_optimality_proved=False,result=result)
    atomic_json(output,report)
    if result['status']=='integer_functional_sat':
        q,audit=repair_cell(case,result['coefficients']);report['cell_audit']=audit
        if not control:report['best_certificate']=embed_shared(case,q,audit)
        report['status']='verified_control' if control else 'verified_sat'
    else:report['status']='unknown'
    atomic_json(output,report)
    print({'status':report['status'],'control':control,'numeric_status':result['numeric_status'],
        'seconds':result['seconds'],'metrics':report.get('best_certificate',{}).get('metrics')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=35);p.add_argument('--seed',type=int,default=0);p.add_argument('--control',action='store_true')
    a=p.parse_args();search(a.output,a.seconds,a.seed,a.control)
