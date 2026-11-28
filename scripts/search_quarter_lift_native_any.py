"""Native ANY search with all affine Z4 output lifts on a retained P256 chart.

All retained words are classified dynamically. No old P512-invalid subset
remains permanently invalid after a quarter-lift. Coefficients are unbounded
real feasibility variables; exact integer recovery and a full-cube semantic
audit decide whether a candidate is usable. Search integers are not qubits.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates,features
from scripts.probe_dyadic_smaller_digit_lift import make_small_digit_case
from scripts.probe_dyadic_one_state_chart_lift import restore_parent_penalty
from scripts.search_dyadic_controller_coupled_sat_lp import all_physical_decoder
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,verify_shared_leaf


def needed_quarter_phase(x,y,D):
    x=np.asarray(x,dtype=np.int64);y=np.asarray(y,dtype=np.int64)
    if x.shape!=y.shape or D<2 or D&(D-1) or np.any(y%2!=1) or np.any((x*y-1)%D):
        raise ValueError('aligned odd inverse pairs modulo the dyadic retained modulus required')
    return (-((x*y-1)//D)*(y%4))%4


def quarter_decoder(case,eta):
    n=case['g']['core']
    if n not in (14,15) or len(eta)!=n+1 or any(type(v) is not int or not 0<=v<4 for v in eta):
        raise ValueError('finite14/15-coordinate canonical Z4 phase required')
    leaf=all_physical_decoder(case,(0,)*13)
    if leaf['modulus']!=1024:
        raise ValueError('validated retained256/child1024 geometry required')
    D=256
    leaf['left_offset']=(leaf['left_offset']+D*eta[0])%1024
    leaf['left_weights']=tuple((int(w)+D*v)%1024 for w,v in zip(leaf['left_weights'],eta[1:]))
    leaf['auxiliary_bits']=sum(not a and not b for a,b in zip(leaf['left_weights'],leaf['right_weights']))
    leaf.pop('affine_high_lift_phase',None)
    leaf.update(construction='all_physical_Z4_affine_quarter_lift',retained_domain_modulus=D,
        quarter_lift_phase=eta,all_retained_words_dynamically_classified=True,
        no_permanently_old512_invalid_rows=True,uniform_linear_recurrence_proved=False,
        global_minimality_proved=False)
    return leaf


def quarter_domain(case):
    n=case['g']['core']
    semantic=case['g']['matrix'];invalid=case['case']['reduced']['invalid_matrix']
    matrix=np.vstack((semantic,invalid)).astype(np.int64)
    if n not in (14,15) or len(matrix)>8192 or matrix.shape[1]!=n*(n+1)//2+1:
        raise ValueError('bounded aligned quarter-lift care matrix required')
    bits=matrix[:,:n]
    words=bits @ (1<<np.arange(n,dtype=np.int64))
    if len(np.unique(words))!=len(words):
        raise ValueError('duplicated retained care words')
    leaf=quarter_decoder(case,(0,)*(n+1))
    x=(leaf['left_offset']+bits @ np.asarray(leaf['left_weights'],dtype=np.int64))%1024
    y=(leaf['right_offset']+bits @ np.asarray(leaf['right_weights'],dtype=np.int64))%1024
    needed=needed_quarter_phase(x,y,256)
    groups={int(value):np.flatnonzero(y==value) for value in sorted(set(map(int,y)))}
    if set(groups)!=set(range(1,1024,2)):
        raise ValueError('retained chart must arithmetically cover all child unit groups')
    return dict(matrix=matrix,bits=bits,words=words,x=x,y=y,needed=needed,
                affine=np.column_stack((np.ones(len(bits),dtype=np.int64),bits)),groups=groups)


def audit_integer_candidate(case,domain,eta,values,selected):
    """Recover an exact sound partial, or a complete independently verified leaf."""
    matrix=domain['matrix'];wrong=(domain['affine'] @ np.asarray(eta)-domain['needed'])%4!=0
    for q in common_denominator_candidates(values,matrix[selected],maximum=100000,denominator_limit=256):
        if sum(map(abs,q))>=2**48:
            continue
        e=matrix @ np.asarray(q,dtype=np.int64)
        if np.any(e<wrong.astype(np.int64)):
            continue
        restored,multiplier=restore_parent_penalty(case['case']['full']['repair_g'],q)
        leaf=quarter_decoder(case,eta);leaf['coefficients']=tuple(restored)
        n=leaf['variables'];covered=set();zero_count=0;sound=True
        for start in range(0,1<<n,1024):
            words=np.arange(start,min(start+1024,1<<n),dtype=np.uint64);bits,phi=features(words,n)
            energy=phi.astype(np.int64) @ np.asarray(restored,dtype=np.int64)
            x=(leaf['left_offset']+bits.astype(np.int64) @ np.asarray(leaf['left_weights'],dtype=np.int64))%1024
            y=(leaf['right_offset']+bits.astype(np.int64) @ np.asarray(leaf['right_weights'],dtype=np.int64))%1024
            zero=energy==0
            if np.any(energy<0) or np.any(zero & (x*y%1024!=1)):
                sound=False;break
            covered.update(map(int,y[zero]));zero_count+=int(zero.sum())
        if not sound:
            continue
        leaf['metrics']=metrics(leaf);leaf['retained_domain_integer_multiplier']=multiplier
        partial=dict(integer_verified_unit_coverage=len(covered),total_groups=512,
            complete_cube_assignments=1<<n,zero_count=zero_count,coefficients=restored,
            decoder={k:v for k,v in leaf.items() if k not in ('coefficients','metrics')},
            maxQ=leaf['metrics']['maxQ'],nnz=leaf['metrics']['nnz'],not_a_catalog_entry=len(covered)!=512,
            all_zero_words_semantically_sound=True,integer_arithmetic=True)
        if len(covered)==512:
            leaf['verification']=verify_shared_leaf(leaf)
            return leaf,partial
        return None,partial
    return None,None


def native_quarter_any(case,seed_q,seed_eta,output,*,seconds=75,joint_phase=True):
    import gurobipy as gp
    if not 1<=seconds<=100 or type(joint_phase) is not bool:
        raise ValueError('short bounded native quarter-lift probe required')
    started=time.monotonic();domain=quarter_domain(case);matrix=domain['matrix'];n=case['g']['core']
    seed_eta=tuple(map(int,seed_eta));quarter_decoder(case,seed_eta)
    seed_q=np.asarray(seed_q,dtype=np.int64)
    if len(seed_q)!=matrix.shape[1] or sum(map(abs,map(int,seed_q)))>=2**48:
        raise ValueError('safe exact aligned seed polynomial required')
    sums=domain['affine'] @ np.asarray(seed_eta)-domain['needed'];residual=sums%4
    wrong=residual!=0;energies=matrix @ seed_q
    if np.any(energies<wrong.astype(np.int64)):
        raise ValueError('seed is not a sound exact quarter-phase chart')
    selected=[]
    for rows in domain['groups'].values():
        zero=rows[(~wrong[rows]) & (energies[rows]==0)]
        if len(zero):selected.append(int(zero[0]))
    initial=len(selected)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('unbounded_coefficient_native_Z4_ANY',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.MIPFocus=1
            model.Params.PreSOS1BigM=0;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
            eta=model.addMVar(n+1,vtype=gp.GRB.INTEGER,lb=0,ub=3)
            if not joint_phase:eta.LB=seed_eta;eta.UB=seed_eta
            delta=model.addMVar(len(matrix),vtype=gp.GRB.INTEGER,lb=0,ub=3)
            quotient=model.addMVar(len(matrix),vtype=gp.GRB.INTEGER,lb=-1,
                ub=(3*domain['affine'].sum(axis=1)-domain['needed'])//4)
            bad=model.addMVar(len(matrix),vtype=gp.GRB.BINARY)
            choose=model.addMVar(len(matrix),vtype=gp.GRB.BINARY)
            model.addConstr(domain['affine'].astype(float) @ eta-domain['needed']==delta+4*quotient)
            model.addConstr(bad<=delta);model.addConstr(delta<=3*bad)
            model.addConstr(choose<=1-bad)
            model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,np.zeros(len(matrix)))
            qs=q.tolist();zs=choose.tolist();bs=bad.tolist()
            for row in range(len(matrix)):
                cols=np.flatnonzero(matrix[row]);expression=gp.LinExpr(matrix[row,cols].astype(float).tolist(),[qs[i] for i in cols])
                model.addGenConstrIndicator(bs[row],True,expression,gp.GRB.GREATER_EQUAL,1)
                model.addGenConstrIndicator(zs[row],True,expression,gp.GRB.EQUAL,0)
            for rows in domain['groups'].values():model.addConstr(choose[rows].sum()<=1)
            q.Start=seed_q;eta.Start=seed_eta;delta.Start=residual;quotient.Start=sums//4;bad.Start=wrong.astype(int)
            zstart=np.zeros(len(matrix));zstart[selected]=1;choose.Start=zstart
            eta.BranchPriority=20
            model.setObjective(choose.sum(),gp.GRB.MAXIMIZE)
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started));model.optimize()
            best=None;partial=None;point=None;coverage=initial;numeric_audit=False
            if model.SolCount:
                numbers=np.asarray(eta.X);candidate=tuple(map(int,np.rint(numbers)));values=np.asarray(q.X)
                residual=(domain['affine'] @ np.asarray(candidate)-domain['needed'])%4;badrows=residual!=0
                energy=matrix.astype(float) @ values
                numeric_audit=(np.max(np.abs(numbers-np.asarray(candidate)))<1e-7 and
                    np.all(np.isfinite(values)) and np.all(energy>=badrows.astype(int)-1e-7))
                if numeric_audit:
                    zeros=[int(rows[np.argmin(energy[rows])]) for group in domain['groups'].values()
                        if len(rows:=group[~badrows[group]]) and np.min(energy[rows])<=1e-7]
                    coverage=len(zeros)
                    point=dict(phase=candidate,numeric_coefficients=list(map(float,values)),
                        covered_groups=coverage,total_groups=512,not_a_catalog_entry=True)
                    best,partial=audit_integer_candidate(case,domain,candidate,values,zeros)
            report=dict(format='cryptoqubo.native-Z4-quarter-lift-ANY.v1',status='verified_finite_lift' if best else 'no_verified_complete_leaf',
                modulus=1024,physical_variables=n,total_groups=512,initial_numeric_covered_groups=initial,
                final_numeric_covered_groups=coverage,joint_quarter_phase_search=joint_phase,
                retained_modulus=256,care_words=len(matrix),all_retained_words_dynamically_classified=True,
                old512_invalid_rows_not_frozen=True,coefficient_envelope=None,
                numeric_candidate_full_care_audit_passed=bool(numeric_audit),numeric_status=int(model.Status),
                solutions=int(model.SolCount),nodes=float(model.NodeCount),
                numeric_objective=float(model.ObjVal) if model.SolCount else None,numeric_bound=float(model.ObjBound),
                best_numeric_candidate=point,integer_partial_seed=partial,
                search_binaries_not_physical_variables=True,auxiliary_count_recomputed_after_decoder_cancellation=True,
                public_catalog_mutated=False,global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,
                seconds=time.monotonic()-started)
            if best:report['best_certificate']=best
    atomic_json(output,report)
    print({k:report[k] for k in ('status','initial_numeric_covered_groups','final_numeric_covered_groups','seconds')},flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--closeout',type=Path,required=True)
    parser.add_argument('--source',choices=('standard_fixed','standard_joint','class07_joint'),required=True)
    parser.add_argument('--portfolio',type=Path)
    parser.add_argument('--seconds',type=float,default=75)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();closeout=json.loads(args.closeout.read_text())
    seed=next(s for s in closeout['exact_native_incomplete_seeds'] if s['source']==args.source)
    if not seed['integer_seed_recovered']:raise ValueError('exact partial seed required')
    parent=compile_shared_inverse_leaf(512) if seed['parent']=='standard' else json.loads(args.portfolio.read_text())['representatives'][7]['certificate']
    decoder=seed['decoder'];case=make_small_digit_case(parent,multiplier=decoder['repeated_digit_multiplier'],d=decoder['new_digit_high_lift'])
    eta=tuple(2*int(v) for v in decoder['affine_high_lift_phase'])+(0,)*(case['g']['core']-12)
    native_quarter_any(case,seed['coefficients'],eta,args.output,seconds=args.seconds)
