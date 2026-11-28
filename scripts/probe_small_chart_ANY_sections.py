"""Choose ANY valid unit witnesses and unbounded real coefficients jointly.

Runs only after the cap-free mandatory-zero LP relaxation has passed.
Binary selectors belong to the solver, not the emitted QUBO. Exact integer
full-cube verification is required for every positive result. A numerical
UNSAT or timeout is NOT a portable infeasibility proof.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_small_NAE_merge_charts import cube,integer_candidate,solve_chart,chart_for_new_separator
from scripts.polish_streaming_fixed_leaf import common_denominator_candidates,atomic_json
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import shared_leaf_rank


def solve_ANY(chart,env,seconds=5,seed=None,required_zero_words=()):
    import gurobipy as gp
    chart=chart_for_new_separator(chart)
    started=time.monotonic();_bits,F,X,valid=cube(chart);rows=np.flatnonzero(valid)
    groups={int(a):np.flatnonzero(X[rows]==a)for a in sorted(set(X[rows]))}
    required=list(required_zero_words)
    if(len(set(required))!=len(required)or any(type(w)is not int or not 0<=w<len(F)or not valid[w]for w in required)):
        raise ValueError('distinct arithmetic-valid additional zero anchors required')
    required=sorted(required)
    best=None;cap=None
    if seed is not None:
        best=integer_candidate(chart,tuple(seed['coefficients']))
        best['independent_scalar_audit']=gray_audit(best)
        if best['independent_scalar_audit']['all_zero_words']!=best['verification']['all_zero_words']:
            raise AssertionError('seed integer oracles disagree')
        cap=best['metrics']['maxQ']
        if not set(required)<=set(best['verification']['all_zero_words']):
            raise ValueError('verified seed does not preserve the additional anchor face')
    record=dict(modulus=chart['modulus'],variables=chart['variables'],chart=chart,
        candidate=best,coefficient_cap_used=seed is not None,coefficient_cap_before_feasibility=False,
        verified_seed_maxQ=cap,solver_selectors_are_NOT_QUBO_auxiliaries=True,
        unrestricted_ANY_infeasibility_NOT_claimed=True)
    if required:
        record.update(additional_required_zero_words=required,
            restricted_anchor_face_failure_is_NOT_ANY_infeasibility=True)
    with gp.Model('small_chart_unbounded_ANY_feasibility',env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.75;model.Params.TimeLimit=seconds
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.PreSOS1BigM=0
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY if cap is None else -cap,
            ub=gp.GRB.INFINITY if cap is None else cap,
            vtype=gp.GRB.CONTINUOUS if cap is None else gp.GRB.INTEGER)
        selected=model.addMVar(len(rows),vtype=gp.GRB.BINARY)
        model.addMConstr(F.astype(float),q,'>',(~valid).astype(float))
        if required:
            model.addMConstr(F[required].astype(float),q,'=',np.zeros(len(required)))
            positions={int(w):i for i,w in enumerate(rows)}
            selected[[positions[w]for w in required]].LB=1
        # This scales the positive energy gap on the finite cube, and loses
        # no zero sets. A zero word must have selector1; all other valid words
        # may be rescaled to energy>=1. No arbitrary finite big-M is used.
        model.addConstr(F[rows].astype(float)@q+selected>=1)
        scalar_q=q.tolist()
        for i,word in enumerate(rows):
            expression=gp.LinExpr(F[word].astype(float).tolist(),scalar_q)
            model.addGenConstrIndicator(selected[i].item(),True,expression,gp.GRB.EQUAL,0)
        for positions in groups.values():model.addConstr(selected[positions].sum()>=1)
        if seed is None:model.setObjective(0)
        else:
            T=model.addVar(lb=0,ub=cap,vtype=gp.GRB.INTEGER)
            model.addConstr(q<=T);model.addConstr(q>=-T);model.setObjective(T)
            q.Start=np.asarray(seed['coefficients']);T.Start=cap
            zeros=set(best['verification']['all_zero_words'])
            selected.Start=np.asarray([int(w)in zeros for w in rows],dtype=float)
            record['warm_start_supplied_after_independent_full_cube_verification']=True
        model.optimize()
        record.update(numeric_status=int(model.Status),runtime=float(model.Runtime),
            valid_word_selectors=len(rows),unit_groups=len(groups),solutions=int(model.SolCount),
            status='no_verified_ANY_separator_yet')
        if seed is not None and model.SolCount:
            record.update(numeric_maxQ_objective=float(T.X),numeric_maxQ_lower_bound=float(model.ObjBound))
        if model.SolCount:
            care=rows[np.flatnonzero(selected.X>.5)].tolist()
            for point in common_denominator_candidates(q.X,F[care],maximum=10**7,denominator_limit=1024):
                try:candidate=integer_candidate(chart,point)
                except ValueError:continue
                scalar=gray_audit(candidate)
                if scalar['all_zero_words']!=candidate['verification']['all_zero_words']:
                    raise AssertionError('independent integer ANY oracles disagree')
                if not set(care)<=set(scalar['all_zero_words']):continue
                inherited={key:candidate.pop(key)for key in
                    ('selected_complement_gauge_word','cell_chart_is_before_complement')if key in candidate}
                if inherited:candidate['ancestral_complement_metadata_NOT_current']=inherited
                candidate.update(mapped_source_zero_words=sorted(care),
                    separator_required_zero_words_before_final_complement=sorted(care),
                    ancestral_source_zero_words_NOT_required=list(chart.get('mapped_source_zero_words',[])),
                    source_polynomial_restriction_claimed=False)
                candidate['independent_scalar_audit']=scalar
                if best is None or shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate
                polished=solve_chart(candidate,env,time.monotonic()+3,seed=candidate,
                    care_sections=[('jointly_selected_ANY_unit_section',care)])
                if polished['candidate']is not None and shared_leaf_rank(polished['candidate'])<shared_leaf_rank(best):
                    best=polished['candidate']
                record['candidate']=best
                record['polish_after_integer_feasibility']=polished['records']
                record['selected_zero_words_before_polish']=sorted(care)
                record['candidate'].update(ANY_unit_section_chosen_jointly=True,
                    all_mapped_source_words_required_as_energy_zeros=False,
                    coefficient_cap_before_feasibility=False)
                record['status']='integer_verified_ANY_separator'
                break
        if seed is not None:
            record['candidate']=best
            record['strict_improvement_over_verified_seed']=shared_leaf_rank(best)<shared_leaf_rank(seed)
            record['status']=('integer_verified_ANY_seed_improvement'if record['strict_improvement_over_verified_seed']
                else'verified_seed_retained_without_strict_improvement')
    record['seconds']=time.monotonic()-started
    return record


def control(output):
    import gurobipy as gp
    from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf
    if output.exists():raise ValueError('fresh immutable ANY control required')
    chart=free_signed_unit9_leaf();chart['mapped_source_zero_words']=list(range(8))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=solve_ANY(chart,env,3)
    candidate=result['candidate']
    if candidate is None or any(candidate['coefficients'])or candidate['verification']['unit_pairs']!=6:
        raise AssertionError('known free9 ANY selector/integer reconstruction control failed')
    atomic_json(output,dict(status='free9_unbounded_ANY_control_passed',result=result))


def run(source,output):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable ANY section experiment required')
    data=json.loads(source.read_bytes());records=[];started=time.monotonic()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for old in data['records']:
            if old['proof']is not None:continue
            if old['status']!='mandatory_zeros_relaxation_feasible_NOT_an_encoding':continue
            result=solve_ANY(copy.deepcopy(old['chart']),env);records.append(result)
            atomic_json(output,dict(status='in_progress',records=records))
            print(result['modulus'],result['variables'],result['status'],
                result['candidate']['metrics']if result['candidate']else None,flush=True)
    atomic_json(output,dict(status='finite_small_NAE_ANY_resynthesis_complete',records=records,
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        coefficient_cap_before_feasibility=False,public_catalog_mutated=False,
        exact_infeasibility_NOT_claimed=True,seconds=time.monotonic()-started))


def seeded_polish(source,output,modulus=23):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable seeded ANY polish required')
    candidates=[r['candidate']for r in json.loads(source.read_bytes())['records']
        if r['candidate']is not None and r['candidate']['modulus']==modulus]
    seed=min(candidates,key=shared_leaf_rank)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=solve_ANY(copy.deepcopy(seed),env,12,seed=seed)
    atomic_json(output,dict(status='finite_seeded_ANY_coefficient_polish_complete',result=result,records=[result],
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),public_catalog_mutated=False))
    print(result['status'],result['candidate']['metrics'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--control',action='store_true')
    p.add_argument('--audit-source',type=Path,help='First run the mandatory-zero LP on this chart report')
    p.add_argument('--seed-source',type=Path,help='Verified positive chart report for coefficient polish')
    p.add_argument('--seed-modulus',type=int,default=23)
    a=p.parse_args()
    if a.control:control(a.output)
    elif a.seed_source:seeded_polish(a.seed_source,a.output,a.seed_modulus)
    elif a.audit_source:
        from scripts.audit_small_chart_ANY_obstructions import run as audit
        audit_output=a.output.with_name(a.output.stem+'_mandatory.json')
        audit(a.audit_source,audit_output);run(audit_output,a.output)
    elif a.source:run(a.source,a.output)
    else:p.error('--source or --control required')
