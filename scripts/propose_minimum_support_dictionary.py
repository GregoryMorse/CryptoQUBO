"""Joint minimum-support modular readouts over a verified Boolean dictionary.

Select both port weights and their shared coordinate support simultaneously.
Integer bounds are EXACT residue/dyadic-order bounds, not QUBO coefficient
caps. This optimizes arithmetic labelability, not the quadratic separator.
All emitted charts preserve complete source unit coverage literally.
Numeric MIP bounds are not portable/global quadratization lower bounds.
"""
from pathlib import Path
import argparse,hashlib,math,sys,time
import numpy as np
from sympy import isprime
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.dyadic_boolean_dictionary import scaled_Boolean_dyadic_family
from compiler.affine_decoder_equivalence import decoder_geometry_key
from scripts.propose_modular_dictionary_bases import dictionary_data
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_small_NAE_merge_charts import canonical_chart
from scripts.seed_verified_disjoint_inverse_parents import literal_parent
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf,verify_shared_leaf,inverse_leaf_fingerprint,SHARED_CATALOG)


def source_dictionary(parent,maximum=4096,*,maximum_rank=16):
    audit=verify_shared_leaf(parent);m=parent['modulus'];n=parent['variables'];words=audit['all_zero_words']
    if not 1<=maximum<=4096:raise ValueError('bounded dictionary column count required')
    if isprime(m):
        bits,C,truth,T,metadata=dictionary_data(parent,words,maximum_rank=maximum_rank,
            maximum_functions=maximum);scales=np.ones(C.shape[1],dtype=np.int64)
        complete=True
    elif m&(m-1)==0:
        bits=(np.asarray(words,dtype=np.int64)[:,None]>>np.arange(n))&1
        family,metadata=scaled_Boolean_dyadic_family(bits,m)
        complete=len(family)<=maximum
        if not complete:
            retained=[]
            for scale in sorted({row[2]for row in family}):
                candidates=[i for i,row in enumerate(family)if row[2]==scale]
                retained.extend(candidates[:256 if scale==1 else 32])
            retained=list(dict.fromkeys(retained));retained_set=set(retained)
            retained.extend(i for i in range(len(family))if i not in retained_set)
            family=[family[i]for i in retained[:maximum]]
        C=np.column_stack([r[0]for r in family]);truth=np.column_stack([r[1]for r in family]);scales=np.asarray([r[2]for r in family])
        B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits));module=compile_full_rank_power_two_quotient(B.tolist(),m)
        decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+
            bits@np.asarray(list(zip(parent['left_weights'],parent['right_weights']))))%m
        T=np.column_stack([module.coefficients(decoded[:,j].tolist())for j in range(2)])
    else:raise ValueError('prime or dyadic source modulus required')
    if C.shape[1]>maximum:raise ValueError('prime dictionary exceeds explicit maximum')
    return bits,C,truth,T,scales,dict(metadata,optimized_dictionary_columns=C.shape[1],
        all_source_module_dictionary_columns_included=complete)


def proposals(parent,env,*,seconds=8,maximum=8,maximum_dictionary=4096):
    import gurobipy as gp
    if not .5<=seconds<=30 or not 1<=maximum<=16:raise ValueError('finite exact-support MIP budget required')
    started=time.monotonic();m=parent['modulus'];n=parent['variables'];audit=verify_shared_leaf(parent)
    bits,C,truth,T,scales,metadata=source_dictionary(parent,maximum_dictionary)
    d=C.shape[1];V=C[1:];target=T[1:];upper=m//scales-1
    original=np.asarray(list(zip(parent['left_weights'],parent['right_weights'])),dtype=np.int64)
    seed=np.zeros((d,2),dtype=np.int64)
    for i in range(n):
        phase=int(bits[0,i]);wanted=bits[:,i]^phase
        matches=np.flatnonzero(np.all(truth==wanted[:,None],axis=0)&(scales==1))
        if not len(matches):raise AssertionError('source literal missing from bounded dictionary')
        seed[matches[0]]=(seed[matches[0]]+(1-2*phase)*original[i])%m
    if np.any(V@seed%m!=target):raise AssertionError('known source warm start lost coefficient identity')
    points=[];seen=set()
    with gp.Model('minimum_shared_dictionary_support',env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.TimeLimit=seconds
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
        model.Params.PoolSearchMode=2;model.Params.PoolSolutions=maximum;model.Params.MIPFocus=1
        W=model.addMVar((d,2),lb=0,ub=np.repeat(upper[:,None],2,axis=1),vtype=gp.GRB.INTEGER)
        use=model.addMVar(d,vtype=gp.GRB.BINARY)
        model.addConstr(W<=upper[:,None]*use[:,None])
        q_upper=(V@upper)//m
        quotient=model.addMVar(target.shape,lb=0,ub=np.repeat(q_upper[:,None],2,axis=1),vtype=gp.GRB.INTEGER)
        model.addConstr(V.astype(float)@W==target.astype(float)+m*quotient)
        lower=(audit['unit_pairs']-1).bit_length();model.addConstr(use.sum()>=lower)
        model.setObjective(use.sum());W.Start=seed;use.Start=np.any(seed!=0,axis=1).astype(float)
        quotient.Start=(V@seed-target)//m;model.optimize()
        numeric=dict(numeric_status=int(model.Status),solutions=int(model.SolCount),
            numeric_support_lower_bound=float(model.ObjBound),numeric_support_objective=float(model.ObjVal)if model.SolCount else None,
            numeric_runtime=float(model.Runtime),global_minimality_NOT_proved=True,
            exact_source_warm_start_variables=int(np.count_nonzero(np.any(seed!=0,axis=1))))
        for index in range(min(maximum,model.SolCount)):
            model.Params.SolutionNumber=index;values=np.asarray(W.Xn);Z=np.rint(values).astype(np.int64)
            if np.any(abs(values-Z)>1e-6)or np.any(V@Z%m!=target):continue
            physical=Z*scales[:,None]%m;selected=np.flatnonzero(np.any(physical!=0,axis=1))
            if not 0<len(selected)<n:continue
            offset=(T[0]-C[0,selected]@Z[selected])%m;new_bits=truth[:,selected]
            decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+bits@original)%m
            if np.any((offset+new_bits@physical[selected])%m!=decoded):raise AssertionError('support-MIP readout changed literal arithmetic')
            mapped=sorted({sum(int(v)<<j for j,v in enumerate(row))for row in new_bits})
            proposal=dict(modulus=m,source_population='verified_joint_minimum_support_dictionary_parent',
                source_fingerprint=inverse_leaf_fingerprint(parent),source_variables=n,proposed_variables=len(selected),
                left_offset=int(offset[0]),right_offset=int(offset[1]),left_weights=physical[selected,0].tolist(),
                right_weights=physical[selected,1].tolist(),mapped_source_zero_words=mapped,
                source_coordinate_hypothesis_words=audit['all_zero_words'],semantic_pairs_preserved=audit['unit_pairs'],
                source_hypothesis_uses_only_old_energy_zeros=True,all_parent_zero_words_used_for_coordinate_hypothesis=True,
                construction_type='joint_minimum_dictionary_support_and_modular_two_port_readout',
                selected_dictionary_indices=selected.tolist(),selected_scaled_dictionary_coefficients=C[:,selected].tolist(),
                selected_dictionary_scales=scales[selected].tolist(),exact_modular_readout_coefficients=Z[selected].tolist(),
                coefficient_identity_modulus=m,separator_constructed=False,quadraticity_NOT_assumed=True,
                global_minimality_proved=False,coefficient_cap_before_feasibility=False)
            key=decoder_geometry_key(canonical_chart(proposal))
            if key not in seen:seen.add(key);points.append(proposal)
    return points,dict(metadata,**numeric,seconds=time.monotonic()-started)


def run(output,moduli,seconds=8):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable support-selection report required')
    rows=[];points=[];parents=[];cache=load_modular_cache()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for m in moduli:
            try:parent=compile_shared_inverse_leaf(m)
            except ValueError:parent=literal_parent(m,cache[m,1,False])
            found,details=proposals(parent,env,seconds=seconds)
            rows.append(dict(modulus=m,source_variables=parent['variables'],new_arithmetic_charts=len(found),**details))
            points.extend(found)
            if found:parents.append(parent)
            atomic_json(output,dict(status='in_progress',source_points_examined=rows,proposals=points))
            print(m,parent['variables'],details['numeric_support_objective'],details['numeric_support_lower_bound'],len(found),flush=True)
    atomic_json(output,dict(status='finite_joint_dictionary_support_proposals_complete',source_points_examined=rows,
        proposals=points,verified_candidate_parent_portfolio=parents,
        source_catalog_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',required=True);p.add_argument('--seconds',type=float,default=8)
    a=p.parse_args();run(a.output,a.moduli,a.seconds)
