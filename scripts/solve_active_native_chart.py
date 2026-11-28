"""Unbounded fixed-code native QUBO feasibility with active cube constraints.

No coefficient cap or integer master is used before real feasibility. Every
candidate LP point is separated against the complete native cube. A positive
requires integer recovery and independent vector/Gray audits. A negative
requires an exactly replayed Farkas identity on the actual active rows.
This fixes one source code, not all ANY representatives or radix choices.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_small_NAE_merge_charts import cube,integer_candidate,chart_for_new_separator
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.probe_exact_signed_trit_two_state_cell import verify_farkas
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics


def solve(chart,env,*,seconds=20,maximum_rows=12000,exact_source_code=False):
    import gurobipy as gp
    if not .1<=seconds<=90 or not 256<=maximum_rows<=32768:
        raise ValueError('finite active-LP budget required')
    started=time.monotonic();deadline=started+seconds;chart=chart_for_new_separator(chart)
    _,F,_,valid=cube(chart);bounds=(~valid).astype(np.int64)
    care=sorted(set(chart['mapped_source_zero_words']));n=chart['variables']
    if not care or any(not valid[w]for w in care):raise ValueError('actual source zeros required')
    if exact_source_code:
        # A stricter, readout-independent sufficient condition. Its negatives
        # do NOT exclude a semantic leaf with additional valid zero words.
        bounds=np.ones(len(F),dtype=np.int64);bounds[care]=0
    active=list(care);known=set(care);iterations=[];candidate=None;proof=None
    status='active_LP_deadline_NOT_infeasibility';last_values=None
    with gp.Model('native_active_unbounded_feasibility',env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.Method=1
        model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        zero=model.addMConstr(F[care].astype(float),q,'=',np.zeros(len(care)))
        blocks=[]
        blocks.append(model.addMConstr(F[care].astype(float),q,'>',np.zeros(len(care))))
        def add(words):
            fresh=sorted(set(map(int,words))-known)
            if not fresh:return
            active.extend(fresh);known.update(fresh)
            blocks.append(model.addMConstr(F[fresh].astype(float),q,'>',bounds[fresh].astype(float)))
        near={w^(1<<i)for w in care for i in range(n)}
        add(near|{0,(1<<n)-1}|set(map(int,np.linspace(0,(1<<n)-1,min(256,1<<n),dtype=np.int64))))
        model.setObjective(0)
        while time.monotonic()<deadline:
            model.Params.TimeLimit=max(.01,min(3,deadline-time.monotonic()))
            model.optimize();row=dict(status=int(model.Status),runtime=float(model.Runtime),active_rows=len(active))
            iterations.append(row)
            if model.Status==gp.GRB.INFEASIBLE:
                M=F[active];rhs=bounds[active]
                # The first active rows are exactly care, preserving the
                # semantic-prefix contract of the shared signed-ray checker.
                conflict=recover_farkas_conflict(M,rhs,M,np.arange(len(care)),
                    np.concatenate([b.FarkasDual for b in blocks]),zero.FarkasDual,
                    kernel_support_limit=128,kernel_feature_limit=128)
                if conflict is not None:
                    proof=dict(inequality_weights=[(active[i],v)for i,v in zip(conflict['gap_rows'],conflict['gap_weights'])],
                        equality_weights=list(zip(conflict['zero_rows'],conflict['zero_weights'])),
                        positive_rhs=conflict['strict_integer_contradiction'])
                    if not verify_farkas(proof,F,bounds,care):raise AssertionError('active-row Farkas replay failed')
                    status='exact_fixed_code_infeasible';row['recovery_method']=conflict['recovery_method']
                else:status='numeric_negative_without_exact_certificate_NOT_a_proof'
                break
            if not model.SolCount:continue
            values=np.asarray(q.X);last_values=values.tolist();energy=F@values
            bad=np.flatnonzero(energy<bounds-1e-7)
            row.update(full_cube_violations=len(bad),minimum_margin=float(np.min(energy-bounds)))
            if not len(bad):
                for point in common_denominator_candidates(values,F[care],maximum=10**7,denominator_limit=4096):
                    exact=F.astype(np.int64)@np.asarray(point,dtype=np.int64)
                    if np.any(exact<bounds)or np.any(exact[care]):continue
                    try:candidate=integer_candidate(chart,point)
                    except ValueError:continue
                    if gray_audit(candidate)['all_zero_words']!=candidate['verification']['all_zero_words']:
                        raise AssertionError('independent active-LP integer audits disagree')
                    break
                status='independently_integer_verified_native_leaf'if candidate else'continuous_full_cube_feasible_without_integer_recovery'
                break
            fresh=bad[~np.isin(bad,np.asarray(active,dtype=np.int64))]
            if not len(fresh):status='numeric_tolerance_stall_NOT_infeasibility';break
            margins=energy[fresh]-bounds[fresh]
            worst=fresh[np.argsort(margins,kind='stable')[:256]]
            spread=fresh[np.linspace(0,len(fresh)-1,min(256,len(fresh)),dtype=np.int64)]
            chosen=sorted(set(map(int,np.r_[worst,spread])))
            if len(active)+len(chosen)>maximum_rows:status='active_row_budget_NOT_infeasibility';break
            add(chosen)
    if exact_source_code and candidate is not None and candidate['verification']['all_zero_words']!=care:
        raise AssertionError('strict source-code separator has additional zeros')
    return dict(status=status,chart=chart,candidate=candidate,exact_farkas=proof,
        exact_source_code_required=bool(exact_source_code),
        required_zero_words=care,iterations=iterations,active_constraint_words=active,
        complete_cube_assignments=len(F),last_numeric_coefficients_NOT_a_certificate=last_values,
        coefficient_cap_before_feasibility=False,unrestricted_ANY_infeasibility_NOT_claimed=True,
        seconds=time.monotonic()-started)


def replay(record):
    chart=record['chart'];_,F,_,valid=cube(chart);care=record['required_zero_words']
    if care!=sorted(set(chart['mapped_source_zero_words'])):raise ValueError('active-LP source care changed')
    if record.get('exact_farkas')is not None:
        bounds=(~valid).astype(np.int64)
        if record.get('exact_source_code_required'):
            bounds=np.ones(len(F),dtype=np.int64);bounds[care]=0
        if not verify_farkas(record['exact_farkas'],F,bounds,care):
            raise ValueError('active-LP exact negative failed replay')
    if record.get('candidate')is not None:
        audit=verify_shared_leaf(record['candidate'])
        if gray_audit(record['candidate'])['all_zero_words']!=audit['all_zero_words']:
            raise ValueError('active-LP exact positive failed replay')
        if record.get('exact_source_code_required')and audit['all_zero_words']!=care:
            raise ValueError('strict source-code positive has additional zero words')
    return dict(exact_fixed_code_negative=record.get('exact_farkas')is not None,
        integer_full_cube_positive=record.get('candidate')is not None)


def run(source,output,*,seconds=30,index=-1):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable active-LP report required')
    data=json.loads(source.read_bytes());rows=[r for r in data['records']if r.get('chart')]
    chart=rows[index]['chart']
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:record=solve(chart,env,seconds=seconds)
    record['independent_replay']=replay(record)
    result=dict(format='cryptoqubo.active-native-chart-report.v1',status='finite_active_native_chart_feasibility_complete',
        source=source.resolve().relative_to(ROOT).as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        records=[record],verified_candidate_parent_portfolio=[data['source_parent']]if 'source_parent'in data else[],
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,result)
    print(chart['modulus'],chart['variables'],record['status'],len(record['iterations']),
        len(record['active_constraint_words']),None if record['candidate']is None else metrics(record['candidate']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=30)
    p.add_argument('--index',type=int,default=-1);a=p.parse_args();run(a.source,a.output,seconds=a.seconds,index=a.index)
