"""LP-first coefficient trim of a fully verified42-port8192 projection.

The fixed zero chart proves an initial upper bound. All invalid core words
must have energy>=1, checked by the bounded half-cube semantic oracle.
Optimize the ACTUAL disjoint COPY norm, not just the shared polynomial.
Every improvement gets a complete exact33-million-word integer audit and
COPY/offset/full-unit composition. No flat28-bit shared runtime bypass.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record,counted_export
from scripts.polish_promoted_carry_core import copy_objective_shift,assembled_score,high_orbit_leaf
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json,score
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from sat_qubo.shared_inverse_leaf import restrict_coefficients,metrics


def projected_case(data):
    if data['format']!='cryptoqubo.ratio-repaired-six-star-projection.v1':raise ValueError('explicit repaired42port source required')
    built=compile_record(data['cell'],exact_local_minimum=True)
    if json.loads(json.dumps(built['disjoint_leaf']))!=data['compiled']['disjoint_leaf']:
        raise ValueError('fresh parent/cell/ratio proof differs from stored source')
    leaf=built['shared_leaf'];n=leaf['variables']-3
    if leaf['modulus']!=8192 or n!=25 or built['disjoint_leaf']['existing_variables']!=42:
        raise ValueError('finite25-core/42-counted8192 geometry required')
    if any(not v for v in leaf['left_weights']):raise ValueError('direct home mapping requires all L ports')
    selected=tuple(sorted({(w>>1)&((1<<n)-1) for w in built['disjoint_leaf']['verification']['all_zero_words']}))
    if len(selected)!=512:raise ValueError('complete512-row source chart required')
    case=dict(modulus=8192,width=n,left_offset=leaf['left_offset'],right_offset=leaf['right_offset'],
        left_weights=leaf['left_weights'][:n],right_weights=leaf['right_weights'][:n],selected=selected,
        seed=restrict_coefficients(leaf['coefficients'],tuple((i,0,1) if i<n else (None,0,0) for i in range(n+3)),n))
    return case,built


def export_audited_core(case,q,audit):
    if audit['status']!='verified' or not audit['integer_arithmetic'] or audit['assignments']!=1<<case['width']:
        raise ValueError('complete exact semantic core audit required')
    m=case['modulus'];h=m//8
    if m<64 or h*h%m or any(v%2 for v in (*case['left_weights'],*case['right_weights'])):
        raise ValueError('odd core/opposite high-orbit lemma hypotheses violated')
    if not case['left_offset']%2 or not case['right_offset']%2:raise ValueError('odd affine offsets required')
    leaf=high_orbit_leaf(case,q)
    words=[w+(high<<case['width']) for w in audit['all_zero_words'] for high in range(8)]
    physical=counted_export(leaf,words)
    physical['verification'].update(independent_semantic_core_audit=audit,
        full_core_cube_audited=True,whole_odd_core_high_orbit_truth_invariant=True)
    return leaf,physical


def checkpoint_integer_audit(checker,candidate,report,stage,iteration,save,deadline):
    """Never discard an incumbent just because its subsequent audit expires."""
    checkpoint=dict(stage=stage,iteration=iteration,coefficients=tuple(candidate),status='pending_exact_cube_audit')
    report['pending_integer_points'].append(checkpoint);save()
    bad,check=checker.scan(candidate,exact=True,deadline=deadline)
    checkpoint.update(status=check['status'],audit=check);save()
    return bad,check


def run(source,output,*,seconds=90,integer_caps=(),resume=None):
    import gurobipy as gp
    if not 1<=seconds<=120 or any(c not in (8,16,32,64) for c in integer_caps):raise ValueError('finite coefficient-polish budget required')
    started=time.monotonic();data=json.loads(source.read_text());case,built=projected_case(data)
    checker=HalfCubeOracle(case);best=tuple(case['seed']);shift=copy_objective_shift(case)
    bad,audit=checker.scan(best,exact=True)
    if bad:raise ValueError('source semantic full cube failed')
    deadline=time.monotonic()+seconds;_,Z=features(case['selected'],25);Z=Z.astype(np.int64)
    known={w^(1<<i) for w in case['selected'] for i in range(25)}-set(case['selected'])
    initial=assembled_score(best,shift);trace=[]
    report=dict(format='cryptoqubo.projected8192-core-polish.v1',source=source.as_posix(),
        source_cell=data['cell'],status='verified_source_only',initial_moving_score=initial,trace=trace,
        numeric_complete_cube_points=[],integer_feasibility_caps=tuple(integer_caps),pending_integer_points=[],
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if resume is not None:
        previous=json.loads(resume.read_text())
        if previous.get('format')!=report['format'] or previous['source_cell']!=data['cell']:
            raise ValueError('only the identical proved source chart may resume')
        if any(type(w) is not int or not 0<=w<1<<25 for w in previous['valid_constraint_words']):
            raise ValueError('literal finite semantic constraint words required')
        known.update(previous['valid_constraint_words'])
        report['numeric_complete_cube_points']=previous['numeric_complete_cube_points']
        report['resumed_from']=resume.as_posix()
    def save():
        report.update(best_core_coefficients=best,best_moving_score=assembled_score(best,shift),valid_constraint_words=sorted(known),
            seconds=time.monotonic()-started,exact_core_audit=audit)
        atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        stages=([(f'feasible_maxQ{c}',.85/len(integer_caps)) for c in integer_caps]+[('integer_nnz',.08),('integer_L1',.07)] if resume is not None and integer_caps else
                [('LP_maxQ',.25)]+[(f'feasible_maxQ{c}',.6/len(integer_caps)) for c in integer_caps]+
                [('integer_nnz',.08),('integer_L1',.07)] if integer_caps else
                [('LP_maxQ',.45),('integer_maxQ',.35),('integer_nnz',.12),('integer_L1',.08)])
        for stage,fraction in stages:
            stop=min(deadline,time.monotonic()+seconds*fraction)
            if stop-time.monotonic()<.1:break
            cap=assembled_score(best,shift)[0];integer=stage!='LP_maxQ';feasibility=stage.startswith('feasible_maxQ')
            if feasibility:
                requested=int(stage.removeprefix('feasible_maxQ'))
                if cap<=requested:continue
                cap=requested
            with gp.Model('fixed_projected8192_'+stage,env=env) as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                q=model.addMVar(len(best),lb=-cap-shift,ub=cap-shift,vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                if feasibility:
                    model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
                    if report['numeric_complete_cube_points']:
                        point=np.asarray(report['numeric_complete_cube_points'][-1]['coefficients'],dtype=float)
                        scale=max(1.,min(4.,(cap-1)/max(1.,float(np.max(np.abs(point+shift))))))
                        q.Start=np.rint(scale*point);q.VarHintVal=np.rint(scale*point)
                else:q.Start=np.asarray(best,dtype=float)
                moving=q+shift;model.addConstr(Z.astype(float)@q==0);active=set()
                def add(words):
                    fresh=sorted(set(map(int,words))-active)
                    if not fresh:return 0
                    active.update(fresh);known.update(fresh);bits,F=features(fresh,25);bits=bits.astype(np.int64)
                    x=(case['left_offset']+bits@np.asarray(case['left_weights']))%8192
                    y=(case['right_offset']+bits@np.asarray(case['right_weights']))%8192
                    model.addConstr(F.astype(float)@q>=(x*y%8192!=1).astype(float));return len(fresh)
                add(known)
                if feasibility:model.setObjective(0)
                elif stage.endswith('maxQ'):
                    radius=model.addVar(lb=2,ub=cap,vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                    radius.Start=cap;model.addConstr(moving<=radius);model.addConstr(moving>=-radius);model.setObjective(radius)
                else:
                    nz=model.addMVar(len(best),vtype=gp.GRB.BINARY)
                    model.addConstr(moving<=cap*nz);model.addConstr(moving>=-cap*nz)
                    nz.Start=(np.asarray(best)+shift!=0).astype(float)
                    if stage=='integer_nnz':model.setObjective(nz.sum())
                    else:
                        model.addConstr(nz.sum()<=assembled_score(best,shift)[1]);absolute=model.addMVar(len(best),lb=0,ub=cap)
                        model.addConstr(absolute>=moving);model.addConstr(absolute>=-moving);model.setObjective(absolute.sum())
                for iteration in range(40):
                    remaining=stop-time.monotonic()
                    if remaining<.1:break
                    model.Params.TimeLimit=min(20 if integer else 5,remaining);model.optimize()
                    step=dict(stage=stage,iteration=iteration,numeric_status=int(model.Status),solutions=int(model.SolCount),active_rows=len(active));trace.append(step)
                    if not model.SolCount:save();break
                    values=q.X.copy();step['numeric_objective']=float(model.ObjVal)
                    if integer:
                        candidate=tuple(map(int,np.rint(values)))
                        if np.any(Z@np.asarray(candidate)) or assembled_score(candidate,shift)[0]>cap:
                            step['integer_residual_or_cap_failed']=True;save();break
                        # Solver-stage deadlines must not discard a freshly
                        # found integer point. Persist first; use the global
                        # budget for its ONE exact audit, not a redundant
                        # floating scan that can consume the stage reserve.
                        bad,check=checkpoint_integer_audit(checker,candidate,report,stage,iteration,save,deadline)
                        step['separation_status']=check['status']
                        if bad is None:save();break
                        if bad:
                            step['new_cuts']=add(bad);save()
                            if not step['new_cuts']:break
                            continue
                        if assembled_score(candidate,shift)<assembled_score(best,shift):
                            best=candidate;audit=check;step['verified_score']=assembled_score(best,shift)
                        save()
                        if model.Status==gp.GRB.TIME_LIMIT and not feasibility and time.monotonic()+.1<stop:
                            continue
                        break
                    bad,check=checker.scan(values,deadline=stop);step['separation_status']=check['status']
                    if bad is None:save();break
                    if bad:
                        step['new_cuts']=add(bad);save()
                        if not step['new_cuts']:break
                        continue
                    if not integer:
                        report['numeric_complete_cube_points'].append(dict(coefficients=tuple(map(float,values)),
                            actual_COPY_maxQ=float(model.ObjVal),complete_numeric_semantic_audit=check,
                            exact_integer_certificate=False))
                    previous_score=assembled_score(best,shift)
                    candidates=([tuple(map(int,np.rint(values)))] if integer else
                        common_denominator_candidates(values,Z,maximum=10000,denominator_limit=128))
                    for candidate in candidates:
                        if assembled_score(candidate,shift)>=assembled_score(best,shift) or np.any(Z@np.asarray(candidate)):continue
                        bad,exact=checker.scan(candidate,exact=True,deadline=stop)
                        if bad is None:break
                        if bad:continue
                        best=tuple(candidate);audit=exact;step['verified_score']=assembled_score(best,shift);save();break
                    save()
                    # A timed-out MIP returning its old warm start has not
                    # used the rest of this stage's budget or found a gain.
                    if integer and not feasibility and model.Status==gp.GRB.TIME_LIMIT and assembled_score(best,shift)==previous_score and time.monotonic()+.1<stop:
                        continue
                    break
    leaf,physical=export_audited_core(case,best,audit)
    l,r=physical['left_basis'],physical['right_basis']
    physical_metrics=metrics(dict(variables=42,coefficients=physical['coefficients'],
        left_weights=(*l,*([0]*len(r))),right_weights=(*([0]*len(l)),*r)))
    report.update(status='verified_counted_improvement' if assembled_score(best,shift)<initial else 'verified_source_only',
        shared_leaf=leaf,disjoint_leaf=physical,disjoint_metrics=physical_metrics,exact_integer_verified=True)
    save();print(dict(status=report['status'],variables=42,**physical_metrics),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--integer-caps',default='');p.add_argument('--resume',type=Path)
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds,integer_caps=tuple(int(c) for c in a.integer_caps.split(',') if c),resume=a.resume)
