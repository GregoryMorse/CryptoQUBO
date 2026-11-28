"""Collectively replace Ctu,Ctv,G by two precision coordinates modulo9.

Keep the two low MAJ5 states of each product. Enumerate Boolean columns
in the exact known fifteen-dimensional span, then all two-state mod9
readouts of H=-Ctu+6*Ctv-3*G. Conditional unbounded LPs run on only216
promised rows. Positive cells are extended by an exact parent penalty and
audited on their entire8192-word cube before they can be used in a leaf.
"""
from pathlib import Path
from itertools import combinations
import argparse
import math
import sys
import time
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_unit_chart import encode_unit729,_product_core7,_embed_quadratic
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.probe_exact_signed_trit_two_state_cell import recover_farkas


def precision_basis():
    rows=[];old_words=[]
    for value in range(81):
        if value%3==0:continue
        b=encode_unit729(value);old_words.append(value)
        rows.append([1,*b[:7],b[11],b[12],b[14],b[15],b[13],b[16],b[21]])
    return np.asarray(rows,dtype=np.int64),old_words


def candidates():
    B,values=precision_basis();M=sp.Matrix(B);pivots=M.T.rref()[1]
    if len(pivots)!=15:raise ValueError('collective precision basis changed rank')
    inverse=M[list(pivots),:].inv();evaluation=M*inverse
    if any(v.q!=1 for v in inverse)or any(v.q!=1 for v in evaluation):
        raise ValueError('mod9 enumeration requires the reviewed unimodular basis')
    patterns=((np.arange(32768,dtype=np.int64)[:,None]>>np.arange(15))&1).T
    outputs=np.asarray(evaluation,dtype=np.int64)@patterns
    keep=np.all((outputs==0)|(outputs==1),axis=0)
    outputs=outputs[:,keep];coefficients=np.asarray(inverse,dtype=np.int64)@patterns[:,keep]
    masks=[sum(int(v)<<k for k,v in enumerate(outputs[:,i]))for i in range(outputs.shape[1])]
    universe=(1<<54)-1;ids=[i for i,mask in enumerate(masks)if mask<=mask^universe]
    directions={tuple(map(int,coefficients[-3:,i]%9))for i in ids};target=np.asarray((8,6,6))
    weights=np.asarray([(a,b)for a in range(1,9)for b in range(1,9)],dtype=np.int64)
    solutions={}
    for u in directions:
        for v in directions:
            good=np.all((weights[:,0,None]*u+weights[:,1,None]*v)%9==target,axis=1)
            if np.any(good):solutions[u,v]=weights[good].tolist()
    records=[];pairs=0;raw_readouts=0
    for i,j in combinations(ids,2):
        u=tuple(map(int,coefficients[-3:,i]%9));v=tuple(map(int,coefficients[-3:,j]%9))
        if(u,v)not in solutions:continue
        pairs+=1
        by_alias_class={}
        for alpha,beta in solutions[u,v]:
            raw_readouts+=1
            A=(-alpha*coefficients[:12,i]-beta*coefficients[:12,j])%9
            decoder=[*map(int,A),alpha,beta]
            p=outputs[:,i];q=outputs[:,j]
            if np.any((B@np.r_[A,[0,0,0]]+alpha*p+beta*q-B[:,-3:]@np.asarray([-1,6,-3]))%9):
                raise ValueError('collective mod9 product readout failed exact replay')
            record=dict(output_truth_masks=(masks[i],masks[j]),
                output_basis_coefficients=(coefficients[:,i].tolist(),coefficients[:,j].tolist()),
                decoder_mod9=decoder,required_conditional_rows=(4*np.arange(54)+p+2*q).tolist())
            # With nonzero weights modulo9, a different two-bit word can
            # share the readout only by flipping BOTH bits. Thus LP rows
            # depend only on alpha=beta, alpha=-beta, or neither: do not
            # repeatedly solve identical coefficient geometry.
            alias_class='sum'if alpha==beta else('difference'if(alpha+beta)%9==0 else'unique')
            rank=(sum(min(v,9-v)for v in decoder),decoder)
            if alias_class not in by_alias_class or rank<by_alias_class[alias_class][0]:
                record['alias_class']=alias_class
                by_alias_class[alias_class]=(rank,record)
        records.extend(record for _rank,record in by_alias_class.values())
    records.sort(key=lambda r:(sum(abs(v)for c in r['output_basis_coefficients']for v in c),
        sum(min(v,9-v)for v in r['decoder_mod9']),r['output_truth_masks'],r['decoder_mod9']))
    return records,dict(raw_unit81_values=values,basis_rank=15,pivot_rows=pivots,
        Boolean_functions_enumerated=outputs.shape[1],Boolean_functions_up_to_NOT=len(ids),
        output_pairs_up_to_NOT_and_swap=pairs,distinct_mod9_readouts=raw_readouts,
        nonredundant_conditional_LP_cases=len(records),
        equivalent_mod9_readouts_grouped_by_exact_alias_geometry=True,
        exact_unimodular_Boolean_enumeration=True,
        scope='Boolean functions in the current fifteen-dimensional real span; all nonzero two-state mod9 readouts')


def conditional_table(record):
    B,_=precision_basis();base=B[:,1:12]
    extra=np.tile(np.asarray([(0,0),(1,0),(0,1),(1,1)],dtype=np.int64),(54,1))
    bits=np.column_stack((np.repeat(base,4,axis=0),extra))
    words=np.sum(bits*(1<<np.arange(13)),axis=1)
    _bits,F=features(words,13)
    target=np.repeat(B[:,-3:]@np.asarray([-1,6,-3]),4)
    decoder=np.asarray(record['decoder_mod9'],dtype=np.int64)
    valid=(decoder[0]+bits@decoder[1:]-target)%9==0
    if not np.all(valid[record['required_conditional_rows']]):raise ValueError('selected precision codes are invalid')
    return bits,F,valid,words


def parent_coefficients():
    core=_product_core7();prefix=tuple(_zero_auxiliary_vector(1,[-1,-1,-1],{(0,1):1,(0,2):1,(1,2):1}))
    q=tuple(a+b-c for a,b,c in zip(_embed_quadratic(core,(0,1,2,3,4,7,8),13),
        _embed_quadratic(core,(0,1,2,5,6,9,10),13),_embed_quadratic(prefix,(0,1,2),13)))
    return q


def extend_and_verify(record,conditional_q):
    bits,F,valid,words=conditional_table(record);q=np.asarray(conditional_q,dtype=np.int64)
    E=F.astype(np.int64)@q;selected=record['required_conditional_rows']
    if np.any(E<(~valid).astype(np.int64))or np.any(E[selected]):
        raise ValueError('conditional precision separator failed its216 exact rows')
    full_bits,full_F=features(range(8192),13);parent=np.asarray(parent_coefficients(),dtype=np.int64)
    PE=full_F.astype(np.int64)@parent
    if np.min(PE)<0 or np.count_nonzero(PE==0)!=216:raise ValueError('known coarse product parent changed')
    if set(map(int,np.flatnonzero(PE==0)))!=set(map(int,words)):
        raise ValueError('conditional rows and promised parent relation differ')
    QE=full_F.astype(np.int64)@q;outside=PE>0
    weight=max(0,int(np.max((1-QE[outside]+PE[outside]-1)//PE[outside])))
    total=q+weight*parent;energy=full_F.astype(np.int64)@total
    if np.min(energy)<0 or np.min(energy[outside])<1 or np.any(energy[words[selected]]):
        raise ValueError('whole8192-word cell extension failed')
    valid_words=set(map(int,words[valid]));zeros=np.flatnonzero(energy==0).tolist()
    if any(w not in valid_words for w in zeros):raise ValueError('precision cell has an invalid zero')
    return dict(record,variables=13,base_input_ports=tuple(range(11)),new_state_ports=(11,12),
        hidden_coordinates=0,coefficients=total.tolist(),conditional_coefficients=q.tolist(),
        parent_penalty_weight=weight,all_zero_words=zeros,full_cube_assignments_checked=8192,
        maxQ=int(np.max(np.abs(total))),nnz=int(np.count_nonzero(total)),L1=int(np.sum(np.abs(total))),
        decoder_modulus=9,all54_input_codes_covered=True)


def run(output,seconds=50,start=0,maximum=10000):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable collective precision probe required')
    began=time.monotonic();family,enumeration=candidates();records=[];best=None
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for index in range(start,min(len(family),start+maximum)):
            remaining=seconds-(time.monotonic()-began)
            if remaining<.05:break
            record=family[index];bits,F,valid,words=conditional_table(record);thresholds=(~valid).astype(np.int64)
            selected=record['required_conditional_rows']
            with gp.Model('conditional_collective_precision_LP',env=env)as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
                model.Params.TimeLimit=min(1,remaining)
                q=model.addMVar(92,lb=-gp.GRB.INFINITY)
                inequalities=model.addMConstr(F.astype(float),q,'>',thresholds.astype(float))
                equalities=model.addMConstr(F[selected].astype(float),q,'=',np.zeros(54))
                model.setObjective(0);model.optimize();item=dict(index=index,status=int(model.Status))
                if model.SolCount:
                    for values in common_denominator_candidates(q.X,F[selected],maximum=10**6,denominator_limit=1024):
                        try:best=extend_and_verify(record,values)
                        except ValueError:continue
                        break
                elif model.Status==gp.GRB.INFEASIBLE:
                    item['exact_farkas']=recover_farkas(inequalities.FarkasDual,equalities.FarkasDual,F,thresholds,selected)
                records.append(item)
                if best is not None:break
    result=dict(status='verified_collective_two_state_precision_cell'if best else'finite_collective_precision_lane_without_verified_cell',
        enumeration=enumeration,start=start,records=records,candidate=best,
        conditional_unbounded_LP_first=True,coefficient_cap_used=False,
        global_two_state_infeasibility_NOT_claimed=True,production_catalog_mutated=False,
        seconds=time.monotonic()-began)
    atomic_json(output,result);print(result['status'],len(records),'of',len(family),result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=50);p.add_argument('--start',type=int,default=0)
    p.add_argument('--maximum',type=int,default=10000);a=p.parse_args();run(a.output,a.seconds,a.start,a.maximum)
