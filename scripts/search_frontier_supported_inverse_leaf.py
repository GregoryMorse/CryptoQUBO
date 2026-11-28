"""Alternate real masters and integer recovery on finite frontier graphs.

The unbounded seed is checked on the complete cube first. A partial bounded
LP master is only a filter, not a certificate. Integer recovery is attempted
periodically rather than waiting for complete bounded-real convergence.
EVERY accepted point still needs the complete exact cube and counted COPY
composition. Fixed teacher witnesses and graphs are not a uniform compiler.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_offset_routed_inverse_leaf import offset_geometry,wrap_offset
from scripts.search_routed_copy_inverse_leaf import rows
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.search_supported_offset_inverse_leaf import support_columns,expand_point
from scripts.resume_offset_routed_integer import bounded_integer_point
from scripts.polish_streaming_fixed_leaf import atomic_json,score,common_denominator_candidates


def complete_integer_audit(audit,width):
    return (audit.get('status')=='verified' and audit.get('integer_arithmetic') is True and
        audit.get('assignments')==1<<width and audit.get('complete_cube_scanned',True) is True)


def checkpoint_words(case,saved):
    if (saved.get('modulus')!=case['modulus'] or
        tuple(saved.get('seed_core_coefficients',()))!=tuple(case['seed'])):
        raise ValueError('exact same counted arithmetic geometry required')
    if 'master_words' not in saved:
        raise ValueError('a clause count is not a resumable cut checkpoint')
    words=saved['master_words']
    if len(words)>20000 or any(type(w) is not int or not 0<=w<1<<case['width'] for w in words):
        raise ValueError('finite exact cut words required')
    return set(words)


def run(output,kind='source-two-hop',seconds=330,integer_every=5,checkpoint=None,*,state_axis=None,integer_cap=4,integer_backend=None,face_certificate=None,digit_weights=None,trade_library=None):
    import gurobipy as gp
    if (kind not in ('source','source-two-hop','full') or not 1<=seconds<=420 or not 1<=integer_every<=10 or integer_cap not in (2,4) or
        integer_backend not in (None,'gurobi-nearest','gurobi-feasible') or (state_axis is not None and face_certificate is not None) or
        (trade_library is not None and (state_axis is None or integer_cap!=2))):
        raise ValueError('finite supported frontier experiment required')
    started=time.monotonic();deadline=started+seconds
    if state_axis is None:case=offset_geometry(4096,frontier=True)
    else:
        from scripts.split_counted_state_digit import split_state_case
        case=split_state_case(state_axis,digit_weights=digit_weights)
    oracle=GrayHalfCubeOracle(case,maximum_width=case['width'] if state_axis is not None else 30)
    effective_backend=integer_backend or ('gurobi-feasible' if state_axis is not None else 'gurobi-nearest')
    columns=support_columns(case,kind,frontier=True)
    selected=case['selected'];_,zeroF,_=rows(case,selected);master=set(selected)
    master.update(w^(1<<i) for w in selected for i in range(case['width']))
    master.update(map(int,np.random.default_rng(417).choice(1<<case['width'],512,replace=False)))
    reference=None
    if checkpoint is not None:
        reference=json.loads(checkpoint.read_text());master.update(checkpoint_words(case,reference))
    exact_face=None
    if state_axis is not None and integer_cap==2:
        if trade_library is not None:
            from scripts.split_counted_state_digit import merged_Q2_faces
            exact_face=merged_Q2_faces(case,json.loads(trade_library.read_text()))
        else:
            from scripts.split_counted_state_digit import lifted_Q2_face
            proof=json.loads((ROOT/'research_results/compact_campaign_20261001/round419/two_hop4096.json').read_text())
            exact_face=lifted_Q2_face(case,proof)
        master.update(exact_face['inequality_words'])
    if face_certificate is not None:
        from scripts.replay_frontier_dual_face import replay_data
        from scripts.analyze_frontier_dual_faces import face_implications
        proof=json.loads(face_certificate.read_text());replayed=replay_data(proof)
        if tuple(proof['seed_core_coefficients'])!=tuple(case['seed']):raise ValueError('same teacher face required')
        weighted=tuple(proof['integer_certificate']['full_weighted_coefficients'])
        implications=face_implications(replayed['rhs'],tuple(weighted[i] for i in columns),columns,integer_cap)
        if not implications['exact_saturated_face']:raise ValueError('no exact saturated face at the requested coefficient cap')
        words=tuple(w for w,v in proof['integer_certificate']['inequality_word_weights'] if v>0)
        exact_face=dict(**implications,rhs=replayed['rhs'],inequality_words=words,tight_words=words,
            coefficient_cap=integer_cap,exact_scalar_replay_passed=True,source=str(face_certificate))
        master.update(words)
    if state_axis is None:
        if (reference is not None and reference.get('format')=='cryptoqubo.offset-routed-inverse-leaf.v1' and
            tuple(reference.get('best_core_coefficients',()))==tuple(case['seed'])):
            summary=json.loads((checkpoint.parent/'campaign_summary.json').read_text())
            manifest=json.loads((checkpoint.parent.parent/(checkpoint.parent.name+'_manifest.json')).read_text())
            output_name=checkpoint.resolve().relative_to(ROOT).as_posix();producer=None
            for job in manifest['jobs']:
                args=job['args']
                if '--output' in args and args[args.index('--output')+1].replace('\\','/')==output_name:producer=job['name']
            if (summary.get('status')!='complete' or 'final_memory_events' not in summary or
                not any(j['name']==producer and j['returncode']==0 for j in summary['jobs'])):
                raise ValueError('terminal successful cached seed audit producer required')
            seed_audit=dict(reference['best_certificate']['verification']['core_audit'],
                reused_prior_complete_integer_audit=str(checkpoint))
            if not complete_integer_audit(seed_audit,case['width']):raise ValueError('complete cached source audit required')
        else:
            bad,seed_audit=oracle.scan(case['seed'],exact=True)
            if bad or not complete_integer_audit(seed_audit,case['width']):raise AssertionError('source feasibility audit failed')
    else:
        # The immutable completed round417 seed was audited over2^30 points.
        # Newseed=oldseed+nonnegative COPY cells (pair or triangle),
        # coefficientwise checked by the builder and dedicated controls.
        baseline_path=ROOT/'research_results/compact_campaign_20261001/round417/source4096.json'
        prior=json.loads(baseline_path.read_text());old=case['original_offset_case']
        completed=json.loads((baseline_path.parent/'campaign_summary.json').read_text())
        if (completed.get('status')!='complete' or 'final_memory_events' not in completed or
            not any(j['name']=='4096_source_graph_periodic_integer' and j['returncode']==0 for j in completed['jobs'])):
            raise ValueError('terminal successful source-certificate producer required')
        if (tuple(prior['seed_core_coefficients'])!=tuple(old['seed']) or
            tuple(prior['best_core_coefficients'])!=tuple(old['seed'])):
            raise ValueError('audited old polynomial identity changed')
        prior_audit=prior['best_certificate']['verification']['core_audit']
        if not complete_integer_audit(prior_audit,old['width']):raise ValueError('complete old integer audit required')
        seed_audit=dict(prior_audit,assignments=1<<case['width'],
            proof_method='exact polynomial pullback plus nonnegative COPY-cell gaps and decoder agreement on equality',
            composed_not_enumerated_new_seed=True,old_complete_cube_assignments=1<<old['width'],
            assignments_scanned_for_new_seed=0,assignments_proved_for_new_seed=1<<case['width'])
        mapping=case['state_split']['mapping'];axes=case['state_split']['axes'];clones=case['state_split']['clones']
        seed_audit['all_zero_words']=sorted(sum(((w>>i)&1)<<j for i,j in enumerate(mapping))+
            sum(((w>>a)&1)<<clone for a,clone in zip(axes,clones)) for w in prior_audit['all_zero_words'])
    bestq=tuple(case['seed']);best=wrap_offset(case,bestq,seed_audit);baseline=score(best['coefficients'])
    stages=[];reason='deadline';iterations=0;last_point=None;last_radius=None;rejected_integer_points=[];seen_integer_points=set()

    def report():
        quality=score(best['coefficients'])
        status='verified_Q2' if quality[0]<=2 else 'verified_integer_gain' if quality<baseline else 'no_new_integer_gain'
        value=dict(format='cryptoqubo.state-split-offset-inverse-leaf.v1' if state_axis is not None else 'cryptoqubo.offset-routed-inverse-leaf.v1',modulus=4096,status=status,
            stop_reason=reason,frontier=True,extra_coordinates=case['extra_coordinates'],seed_source=case['source'],
            state_axis=state_axis,integer_cap=integer_cap,
            digit_weights=case['state_split']['digit_weights'] if state_axis is not None else None,
            integer_backend=effective_backend,face_certificate_source=str(face_certificate) if face_certificate is not None else None,
            trade_library_source=str(trade_library) if trade_library is not None else None,
            exact_Q2_face=exact_face,
            seed_core_coefficients=case['seed'],best_core_coefficients=bestq,best_certificate=best,
            core_variables=case['width'],actual_disjoint_variables=best['existing_variables'],
            graph_family=kind,graph_columns=columns,free_coefficients=len(columns),
            baseline_score=baseline,best_score=quality,stages=stages,LP_iterations=iterations,
            master_rows=len(master),master_words=sorted(master),
            rejected_integer_points=rejected_integer_points,
            last_numeric_coefficients=tuple(map(float,last_point)) if last_point is not None else None,
            last_numeric_radius=last_radius,last_numeric_point_is_integer_certificate=False,
            integer_every=integer_every,checkpoint_source=str(checkpoint) if checkpoint is not None else None,
            seconds=time.monotonic()-started,public_catalog_mutated=False,
            exact_UNSAT_proved=False,uniform_linear_recurrence_proved=False,
            scope='Fixed teacher and support; unbounded feasibility first, partial bounded LP filter, periodic integer recovery; all positives fully verified.')
        atomic_json(output,value);return value

    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('supported_frontier_alternating_real_integer',env=env) as model:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=.8
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            w=model.addMVar(len(columns),lb=-gp.GRB.INFINITY)

            def add_words(words):
                _,F,b=rows(case,words)
                model.addMConstr(F[:,columns].astype(float),w,gp.GRB.GREATER_EQUAL,b.astype(float))

            add_words(sorted(master));model.addMConstr(zeroF[:,columns].astype(float),w,gp.GRB.EQUAL,np.zeros(len(zeroF)))
            model.setObjective(0);model.Params.TimeLimit=10;model.optimize()
            if model.Status==gp.GRB.INFEASIBLE:raise AssertionError('unbounded graph rejected its exact source seed')
            stages.append(dict(stage='unbounded_feasibility_first',numeric_status=int(model.Status),complete_integer_seed_audit=seed_audit))
            radius=model.addVar(lb=0);model.addConstr(w<=radius);model.addConstr(w>=-radius)
            model.setObjective(radius,gp.GRB.MINIMIZE);model.update()
            w.PStart=np.asarray(case['seed'])[list(columns)].astype(float);radius.PStart=float(max(map(abs,case['seed'])))

            def learn(bad_words):
                novel=sorted(set(bad_words)-master)
                if not novel:raise AssertionError('exact or numeric oracle repeated satisfied master rows')
                if len(master)+len(novel)>20000:return False
                master.update(novel);add_words(novel);return True

            def audit_candidate(q,stage):
                nonlocal best,bestq,reason
                point=tuple(map(int,q))
                if point in seen_integer_points:return 'repeat'
                bad,audit=oracle.scan(point,exact=True,early_violations=True,deadline=deadline)
                if bad is None:return 'deadline'
                seen_integer_points.add(point)
                if bad:
                    stage.update(counterexamples=len(bad),oracle_assignments=audit['assignments'])
                    rejected_integer_points.append(dict(coefficients=point,counterexample_words=tuple(bad),
                        exact_counterexamples=True,oracle_assignments=audit['assignments']))
                    # Save rejected points/cuts even when the finite master
                    # guard prevents their immediate addition.
                    report()
                    return 'cuts' if learn(bad) else 'master_guard'
                if not complete_integer_audit(audit,case['width']):raise AssertionError('incomplete positive audit')
                candidate=wrap_offset(case,point,audit)
                if score(candidate['coefficients'])<score(best['coefficients']):bestq,best=point,candidate
                stage.update(accepted=True,complete_integer_cube=audit,wrapped_score=score(candidate['coefficients']))
                reason='verified_supported_integer_frontier';report();return 'accepted'

            def integer_attempt(hint):
                nonlocal best,bestq,reason
                if time.monotonic()>=deadline:return 'deadline'
                _,F,b=rows(case,sorted(master))
                face_arguments={}
                if exact_face is not None:
                    positions={i:j for j,i in enumerate(columns)};word_positions={w:j for j,w in enumerate(sorted(master))}
                    if any(i not in positions for i,v in exact_face['fixed_coefficients']):raise ValueError('graph excludes a forced coefficient')
                    face_arguments=dict(fixed_coefficients=tuple((positions[i],v) for i,v in exact_face['fixed_coefficients']),
                        tight_row_indices=tuple(word_positions[w] for w in exact_face['tight_words']))
                point,metadata=bounded_integer_point(F[:,columns],b,zeroF[:,columns],hint,
                    effective_backend,min(18.,max(.01,deadline-time.monotonic())),
                    coefficient_cap=integer_cap,maximum_coefficients=len(case['seed']) if state_axis is not None else 466,**face_arguments)
                stage=dict(stage='integer_on_partial_real_master',iteration=iterations,master_rows=len(master),**metadata)
                stages.append(stage)
                if point is None:return 'no_point'
                q=expand_point(point,columns,len(case['seed'])).astype(np.int64)
                if np.any(F.astype(np.int64)@q<b) or np.any(zeroF.astype(np.int64)@q):
                    raise AssertionError('integer recovery failed exact master replay')
                return audit_candidate(q,stage)

            while time.monotonic()<deadline:
                iterations+=1;model.Params.TimeLimit=min(15.,max(.01,deadline-time.monotonic()));model.optimize()
                stage=dict(stage='supported_real_master',iteration=iterations,master_rows=len(master),
                    numeric_status=int(model.Status),solutions=int(model.SolCount),seconds=float(model.Runtime))
                stages.append(stage)
                if not model.SolCount:
                    reason='supported_solver_unresolved'
                    if model.Status==gp.GRB.TIME_LIMIT:continue
                    break
                hint=w.X.copy();last_point=expand_point(hint,columns,len(case['seed']));last_radius=float(radius.X)
                stage['numeric_radius']=last_radius
                print(dict(iteration=iterations,graph=kind,rows=len(master),radius=last_radius),flush=True)
                if model.Status==gp.GRB.OPTIMAL and last_radius>integer_cap+1e-7:
                    reason='restricted_real_master_above_target_cap_not_exact_UNSAT';break
                # Do not spend a complete floating2^32 scan on an LP point
                # that already rounds to an exact bounded integer candidate.
                rounded_outcome=None
                for trial in common_denominator_candidates(last_point,zeroF,maximum=integer_cap,denominator_limit=4):
                    if trial in seen_integer_points:continue
                    _,F,b=rows(case,sorted(master))
                    if np.any(F.astype(np.int64)@np.asarray(trial)<b):continue
                    rounded_stage=dict(stage='rounded_LP_integer_face',iteration=iterations,master_rows=len(master))
                    stages.append(rounded_stage);rounded_outcome=audit_candidate(trial,rounded_stage)
                    if rounded_outcome!='repeat':break
                if rounded_outcome in ('accepted','deadline','master_guard'):
                    if rounded_outcome!='accepted':reason='rounded_'+rounded_outcome
                    break
                if rounded_outcome=='cuts':report();continue
                if iterations%integer_every==0:
                    outcome=integer_attempt(hint)
                    if outcome in ('accepted','deadline','master_guard'):
                        if outcome!='accepted':reason='integer_'+outcome
                        break
                    if outcome=='cuts':report();continue
                bad,audit=oracle.scan(last_point,early_violations=True,deadline=deadline)
                if bad is None:reason='real_oracle_deadline';break
                if bad:
                    if not learn(bad):reason='finite_master_guard';break
                    report();continue
                stage['complete_numeric_cube']=audit
                outcome=integer_attempt(hint)
                if outcome in ('accepted','deadline','master_guard'):
                    if outcome!='accepted':reason='integer_'+outcome
                    break
                if outcome=='no_point':reason='integer_recovery_unresolved';break
                report()
    value=report();print(dict(status=value['status'],reason=reason,graph=kind,
        free_coefficients=len(columns),best=value['best_score'],seconds=value['seconds']),flush=True)
    return value


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--graph',choices=('source','source-two-hop','full'),default='source-two-hop')
    p.add_argument('--seconds',type=float,default=330);p.add_argument('--integer-every',type=int,default=5)
    p.add_argument('--checkpoint',type=Path)
    group=p.add_mutually_exclusive_group();group.add_argument('--state-axis',type=int);group.add_argument('--state-axes',type=int,nargs='+')
    p.add_argument('--integer-cap',type=int,choices=(2,4),default=4)
    p.add_argument('--integer-backend',choices=('gurobi-nearest','gurobi-feasible'))
    p.add_argument('--face-certificate',type=Path)
    p.add_argument('--digit-weights',type=int,nargs='+')
    p.add_argument('--trade-library',type=Path)
    a=p.parse_args();run(a.output,a.graph,a.seconds,a.integer_every,a.checkpoint,
        state_axis=a.state_axis if a.state_axis is not None else tuple(a.state_axes) if a.state_axes else None,
        integer_cap=a.integer_cap,integer_backend=a.integer_backend,face_certificate=a.face_certificate,digit_weights=a.digit_weights,trade_library=a.trade_library)
