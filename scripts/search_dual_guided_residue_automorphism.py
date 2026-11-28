"""Try a few residue-fiber rechartings selected by an exact dual obstruction.

All trials retain36 real radix digits. Paired flips/swaps keep the radices
unchanged; the single order-two shear changes one radix weight. The old
quadratic is NOT assumed valid for the changed teacher. Unbounded LP first,
then norm screening and integer feasibility; every positive is fully audited.
"""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.residue_fiber_automorphism import rechart_decoders,transform_word
from scripts.search_offset_routed_inverse_leaf import offset_geometry,wrap_offset
from scripts.search_routed_copy_inverse_leaf import rows
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.resume_offset_routed_integer import bounded_integer_point
from scripts.polish_streaming_fixed_leaf import atomic_json,score,common_denominator_candidates
from scripts.search_frontier_supported_inverse_leaf import complete_integer_audit


def guided_configs(case,proof):
    c=proof['integer_certificate'];n=case['width'];full=tuple(c['full_weighted_coefficients'])
    nonzero=[i for i,v in enumerate(full) if v]
    if (len(nonzero)!=1 or nonzero[0]<n or nonzero[0]>=len(full)-1 or
        c['rhs']<4*abs(full[nonzero[0]]) or not c['full_quadratic_support_same_lower_bound']):
        raise ValueError('one exact full-support forced coupling is required')
    pair=list(combinations(range(n),2))[nonzero[0]-n];m=case['modulus']
    targets=[i for i in pair if case['left_weights'][i]==m//2 and not case['right_weights'][i]]
    if len(targets)!=1:raise ValueError('one evidenced half-modulus endpoint required')
    target=targets[0];control=next(i for i in pair if i!=target)
    others=[i for i in range(n-2) if i not in pair and case['left_weights'][i]==m//2 and not case['right_weights'][i]]
    if len(others)<2:raise ValueError('two other equal half-modulus state digits required')
    return (dict(mode='paired-flip',control=control,targets=(others[0],target)),
            dict(mode='paired-flip',control=control,targets=(others[1],target)),
            dict(mode='swap',control=control,targets=(others[0],target)),
            dict(mode='shear',control=control,targets=(target,)))


def run(output,index,seconds=150):
    import gurobipy as gp
    if not 0<=index<4 or not 1<=seconds<=210:raise ValueError('one finite dual-guided rechart required')
    start=time.monotonic();deadline=start+seconds;base=offset_geometry(4096,frontier=True)
    proof=json.loads((ROOT/'research_results/compact_campaign_20261001/round419/two_hop4096.json').read_text())
    if tuple(proof['seed_core_coefficients'])!=tuple(base['seed']):raise ValueError('dual source geometry changed')
    config=guided_configs(base,proof)[index];case=rechart_decoders(base,config);oracle=GrayHalfCubeOracle(case)
    old=json.loads((ROOT/'research_results/compact_campaign_20261001/round417/two_hop4096.json').read_text())
    pool=tuple(map(int,old['master_words']));rng=np.random.default_rng(420)
    sample=tuple(pool[i] for i in rng.choice(len(pool),min(4096,len(pool)),replace=False))
    master={transform_word(w,config,case['width']) for w in sample}|set(case['selected'])
    master.update(w^(1<<i) for w in case['selected'] for i in range(case['width']))
    _,Z,_=rows(case,case['selected']);best=None;bestq=None;stages=[];reason='deadline';iterations=0;numeric=None

    def report():
        value=dict(format='cryptoqubo.residue-automorphism-inverse-leaf.v1',modulus=4096,
            status='verified_integer_leaf' if best is not None else 'no_verified_leaf',stop_reason=reason,
            frontier=True,extra_coordinates='none',automorphism=config,
            seed_source=base['source'],seed_core_coefficients=base['seed'],
            reference_seed_not_assumed_valid_for_new_teacher=True,
            selected_core_zero_words=case['selected'],best_core_coefficients=bestq,best_certificate=best,
            core_variables=case['width'],actual_disjoint_variables=36,
            best_score=score(best['coefficients']) if best else None,stages=stages,LP_iterations=iterations,
            master_words=sorted(master),master_rows=len(master),last_numeric_coefficients=numeric,
            local_arithmetic_involution_identity_verified=True,all_offsets_counted=True,
            no_new_variables=True,public_catalog_mutated=False,exact_UNSAT_proved=False,
            uniform_linear_recurrence_proved=False,seconds=time.monotonic()-start,
            scope='Fixed transformed teacher only; local Boolean residue automorphism is uniform,not the existence of a quadratic separator.')
        atomic_json(output,value);return value

    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('dual_guided_arithmetic_fiber_rechart',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            q=model.addMVar(len(base['seed']),lb=-gp.GRB.INFINITY)
            def add_words(words):
                _,F,b=rows(case,words);model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,b.astype(float))
            add_words(sorted(master));model.addMConstr(Z.astype(float),q,gp.GRB.EQUAL,np.zeros(len(Z)))
            model.setObjective(0);model.Params.TimeLimit=8;model.optimize()
            stages.append(dict(stage='unbounded_teacher_feasibility_first',numeric_status=int(model.Status),solutions=int(model.SolCount)))
            if model.Status==gp.GRB.INFEASIBLE:
                reason='changed_teacher_unbounded_master_numeric_infeasible_not_global';return report()
            radius=model.addVar(lb=0);model.addConstr(q<=radius);model.addConstr(q>=-radius);model.setObjective(radius,gp.GRB.MINIMIZE)
            def audit_integer(point):
                nonlocal best,bestq,reason
                if any(int(v)!=v for v in point):raise ValueError('no truncation of fractional candidates')
                point=tuple(map(int,point))
                if np.any(Z.astype(np.int64)@np.asarray(point)):return 'not_zero'
                _,F,b=rows(case,sorted(master))
                if np.any(F.astype(np.int64)@np.asarray(point)<b):return 'master_failed'
                bad,audit=oracle.scan(point,exact=True,early_violations=True,deadline=deadline)
                if bad is None:return 'deadline'
                if bad:return bad
                if not complete_integer_audit(audit,case['width']):raise AssertionError('incomplete positive audit')
                best=wrap_offset(case,point,audit);bestq=point;reason='verified_recharted_integer_leaf';report();return 'accepted'
            def learn(words):
                novel=sorted(set(words)-master)
                if not novel:raise AssertionError('rechart oracle/master discrepancy')
                if len(master)+len(novel)>20000:return False
                master.update(novel);add_words(novel);return True
            while time.monotonic()<deadline:
                iterations+=1;model.Params.TimeLimit=min(10.,max(.01,deadline-time.monotonic()));model.optimize()
                stage=dict(stage='recharted_real_norm',iteration=iterations,status=int(model.Status),solutions=int(model.SolCount),master_rows=len(master))
                stages.append(stage)
                if not model.SolCount:
                    reason='recharted_solver_unresolved_or_numeric_negative'
                    if model.Status==gp.GRB.TIME_LIMIT:continue
                    break
                numeric=tuple(map(float,q.X));bound=float(radius.X);stage['numeric_radius']=bound
                print(dict(index=index,mode=config['mode'],iteration=iterations,rows=len(master),radius=bound),flush=True)
                if model.Status==gp.GRB.OPTIMAL and bound>4+1e-7:reason='recharted_real_bound_above4_not_exact';break
                # Cheap lattice proposals before an integer search. Zero
                # equations filter them; only a complete exact audit accepts.
                outcome=None;new_cuts=False
                for point in common_denominator_candidates(numeric,Z,maximum=4,denominator_limit=4):
                    outcome=audit_integer(point)
                    if isinstance(outcome,str) and outcome in ('accepted','deadline'):break
                    if isinstance(outcome,list):
                        if not learn(outcome):reason='finite_master_guard';break
                        new_cuts=True;break
                if best is not None:break
                if reason=='finite_master_guard':break
                if isinstance(outcome,str) and outcome=='deadline':reason='integer_oracle_deadline';break
                if new_cuts:report();continue
                if iterations%4==0:
                    _,F,b=rows(case,sorted(master))
                    point,metadata=bounded_integer_point(F,b,Z,numeric,'gurobi-feasible',min(10.,max(.01,deadline-time.monotonic())),coefficient_cap=4,maximum_coefficients=466)
                    stages.append(dict(stage='recharted_integer_feasibility',**metadata))
                    if point is not None:
                        outcome=audit_integer(point)
                        if best is not None:break
                        if isinstance(outcome,list):
                            if not learn(outcome):reason='finite_master_guard';break
                            report();continue
                        if isinstance(outcome,str) and outcome=='deadline':reason='integer_oracle_deadline';break
                bad,audit=oracle.scan(numeric,early_violations=True,deadline=deadline)
                if bad is None:reason='real_oracle_deadline';break
                if bad:
                    if not learn(bad):reason='finite_master_guard';break
                else:stage['complete_real_cube']=audit
                report()
    value=report();print(dict(index=index,status=value['status'],reason=reason,best=value['best_score'],seconds=value['seconds']),flush=True)
    return value


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--index',type=int,choices=range(4),required=True);p.add_argument('--seconds',type=float,default=150)
    a=p.parse_args();run(a.output,a.index,a.seconds)
