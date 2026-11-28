"""LP-first polish of the proved promoted core with ACTUAL COPY norm.

Keep every original zero, allow additional semantically valid zeros, and
separate the small core cube with the bounded half-cube oracle. The objective
includes each shared-coordinate COPY's added home linear term and the offset
wrapper constant. Every accepted integer is independently re-exported and
audited before it is called an improvement. No main catalog mutation.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json,features,common_denominator_candidates,score
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.audit_promoted_orbit_carry_chain import audit_step
from scripts.search_counted_half_state_merges import contracted_case
from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def copy_objective_shift(case):
    """E(home)+COPYs+1-offsetL*offsetR, not the contracted source norm."""
    n=case['width'];shift=[0]*(n*(n+1)//2+1)
    if len(case['left_weights'])!=n or len(case['right_weights'])!=n:
        raise ValueError('complete aligned decoder ports required')
    for i,(l,r) in enumerate(zip(case['left_weights'],case['right_weights'])):
        if not l and not r:raise ValueError('an uncounted zero-decoder state has no home port')
        # Home is L when present, otherwise R. Only a state appearing on
        # BOTH operands is duplicated and receives a COPY linear term.
        shift[i]=int(bool(l) and bool(r))
    shift[-1]=1
    return np.asarray(shift,dtype=np.int64)


def assembled_score(q,shift):
    moving=tuple(int(a)+int(b) for a,b in zip(q,shift))
    # The other COPY linear/coupler terms are fixed; these have maxQ2.
    return max(2,max(map(abs,moving))),sum(v!=0 for v in moving),sum(map(abs,moving))


def high_orbit_leaf(case,q):
    """Restore three actual high digits; independent full audit still required."""
    n=case['width'];m=case['modulus']
    if m<128 or m&(m-1):raise ValueError('dyadic odd high-orbit chart required')
    high=(m//8,m//4,m//2)
    if any(v%2 for v in (*case['left_weights'],*case['right_weights'])) or not case['left_offset']%2 or not case['right_offset']%2:
        raise ValueError('high-orbit invariance requires odd decoded operands')
    return dict(modulus=m,target=1,variables=n+3,auxiliary_bits=0,
        left_offset=case['left_offset'],right_offset=case['right_offset'],
        left_weights=(*case['left_weights'],*((-w)%m for w in high)),
        right_weights=(*case['right_weights'],*high),
        coefficients=restrict_coefficients(q,tuple((i,0,1) for i in range(n)),n+3),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False)


def load_source(saved):
    if saved.get('format')=='cryptoqubo.independent-port-only-leaf.v1':
        # Explicit late-frontier geometry. This metadata only supplies a seed;
        # positive consumers must still perform their own full integer audit.
        case=dict(saved['case']);q=tuple(saved['core_coefficients']);n=case['width']
        if (saved.get('status')!='complete_integer_leaf_independently_verified' or
                case['modulus']!=8192 or n!=25 or len(q)!=n*(n+1)//2+1 or
                any(type(v) is not int for v in q)):
            raise ValueError('explicit independently replayed25-state8192 source required')
        case['seed']=q
        return case,dict(shared_leaf=saved['shared_leaf'],disjoint_variables=saved['disjoint_leaf']['existing_variables'],
            source_metadata_NOT_a_substitute_for_fresh_integer_audit=True)
    if saved.get('format')=='cryptoqubo.promoted-orbit-parent-band.v1':
        parent=audited_active_core(saved['source'])
        return dict(saved['compiled_core']),audit_step(parent,saved['tiles'],saved['compiled_core'])
    if saved.get('format')=='cryptoqubo.fixed-chart-promoted-carry-support.v1':
        # A support report is not a positive proof. Reconstruct its actual
        # explicit source and independently audit the entire restored cube.
        case=contracted_case(source=saved['source']);leaf=high_orbit_leaf(case,case['seed'])
        copy=compile_copy_compositional_leaf(leaf)
        leaf['verification']=copy['verification']['source_shared_cube']
        return case,dict(shared_leaf=leaf,disjoint_variables=copy['existing_variables'],
            independent_full_source_cube_verified=True,source_report_negative_claims_NOT_used=True,
            canonical_COPY_export_maxQ=copy['max_abs_coefficient'],
            source_physical_COPY_distribution_NOT_retained=True,
            existing_catalog_incumbent_maxQ=6)
    raise ValueError('explicit proved parent-band or current-source support report required')


def run(source_report,output,*,seconds=180):
    import gurobipy as gp
    if not 1<=seconds<=240:raise ValueError('bounded finite polish required')
    started=time.monotonic();saved=json.loads(source_report.read_text())
    case,established=load_source(saved);case['width']=int(case['width'])
    if case['width']>21:raise ValueError('current proved core limited to21 bits')
    oracle=HalfCubeOracle(case,batch=16);best=tuple(case['seed']);shift=copy_objective_shift(case)
    bad,audit=oracle.scan(best,exact=True)
    if bad:raise ValueError('source integer semantic cube audit failed')
    deadline=time.monotonic()+seconds
    _,Z=features(case['selected'],case['width']);Z=Z.astype(np.int64)
    known={int(w)^(1<<i) for w in case['selected'] for i in range(case['width'])}-set(case['selected'])
    initial=assembled_score(best,shift)
    report=dict(format='cryptoqubo.promoted-core-counted-polish.v1',source_report=source_report.as_posix(),
        modulus=case['modulus'],core_variables=case['width'],status='verified_source_only',trace=[],
        initial_moving_score=initial,actual_disjoint_variables=established['disjoint_variables'],
        numeric_complete_cube_points=[],public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        objective_includes_COPY_linear_shifts_and_offset_constant=True,
        additional_semantically_valid_zeros_allowed=True,source_compositional_audit=established)
    def save():
        report.update(best_core_coefficients=best,best_moving_score=assembled_score(best,shift),
                      seconds=time.monotonic()-started)
        atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for stage,fraction in [('LP_maxQ',.25),('integer_maxQ',.4),('integer_nnz',.2),('integer_L1',.15)]:
            stop=min(deadline,time.monotonic()+seconds*fraction)
            if stop-time.monotonic()<.2:break
            integer=stage!='LP_maxQ';cap=assembled_score(best,shift)[0]
            with gp.Model('proved_promoted_core_'+stage,env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=1.0;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                if integer:model.Params.MIPFocus=1
                q=model.addMVar(len(best),lb=-cap-shift,ub=cap-shift,
                    vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                q.Start=np.asarray(best,dtype=float);moving=q+shift
                model.addConstr(Z.astype(float)@q==0)
                active=set()
                def add(words):
                    fresh=sorted(set(map(int,words))-active)
                    if not fresh:return 0
                    active.update(fresh);known.update(fresh)
                    _,F=features(fresh,case['width'])
                    bits=((np.asarray(fresh,dtype=np.uint64)[:,None]>>np.arange(case['width'],dtype=np.uint64))&1).astype(np.int64)
                    m=case['modulus'];x=(case['left_offset']+bits@np.asarray(case['left_weights']))%m
                    y=(case['right_offset']+bits@np.asarray(case['right_weights']))%m
                    model.addConstr(F.astype(float)@q>=(x*y%m!=1).astype(float))
                    return len(fresh)
                add(known)
                if stage.endswith('maxQ'):
                    radius=model.addVar(lb=2,ub=cap,vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                    radius.Start=cap;model.addConstr(moving<=radius);model.addConstr(moving>=-radius)
                    model.setObjective(radius)
                else:
                    nz=model.addMVar(len(best),vtype=gp.GRB.BINARY)
                    model.addConstr(moving<=cap*nz);model.addConstr(moving>=-cap*nz)
                    nz.Start=(np.asarray(best)+shift!=0).astype(float)
                    if stage=='integer_nnz':model.setObjective(nz.sum())
                    else:
                        model.addConstr(nz.sum()<=assembled_score(best,shift)[1])
                        absolute=model.addMVar(len(best),lb=0,ub=cap)
                        model.addConstr(absolute>=moving);model.addConstr(absolute>=-moving)
                        absolute.Start=np.abs(np.asarray(best)+shift);model.setObjective(absolute.sum())
                for iteration in range(100):
                    remaining=stop-time.monotonic()
                    if remaining<.1:break
                    model.Params.TimeLimit=min(15 if integer else 5,remaining);model.optimize()
                    step=dict(stage=stage,iteration=iteration,status=int(model.Status),solutions=int(model.SolCount),active_rows=len(active))
                    report['trace'].append(step)
                    if not model.SolCount:save();break
                    values=q.X.copy();step['numeric_objective']=float(model.ObjVal)
                    bad,check=oracle.scan(values,deadline=stop)
                    step.update(complete_separation=check['status']!='verification_timeout',oracle_status=check['status'])
                    if bad is None:save();break
                    if bad:
                        step['fresh_cuts']=add(bad);save()
                        if not step['fresh_cuts']:break
                        continue
                    report['numeric_complete_cube_points'].append(dict(stage=stage,coefficients=tuple(map(float,values)),
                        objective=float(model.ObjVal),audit=check))
                    candidates=([tuple(map(int,np.rint(values)))] if integer else
                        common_denominator_candidates(values,Z,maximum=10000,denominator_limit=128))
                    for candidate in candidates:
                        if time.monotonic()>=stop:break
                        if assembled_score(candidate,shift)>=assembled_score(best,shift) or np.any(Z@np.asarray(candidate)):continue
                        wrong,exact=oracle.scan(candidate,exact=True,deadline=stop)
                        if wrong is None:break
                        if wrong:continue
                        best=tuple(candidate);audit=exact;step['verified_integer_moving_score']=assembled_score(best,shift)
                        save();break
                    save();break
    # Rebuild with actual full source-cube and COPY/offset audits. Do not
    # retain the old cell-decomposition proof for a changed polynomial.
    leaf=dict(established['shared_leaf']);leaf['coefficients']=restrict_coefficients(best,
        tuple((i,0,1) for i in range(case['width'])),leaf['variables'])
    leaf.pop('verification',None);leaf.pop('metrics',None)
    actual=compile_copy_compositional_leaf(leaf)
    expected=assembled_score(best,shift)[0]
    if actual['max_abs_coefficient']!=expected:raise AssertionError('objective did not match actual assembled norm')
    old_zeros=set(established['shared_leaf']['verification']['all_zero_words'])
    if not old_zeros<=set(actual['verification']['source_shared_cube']['all_zero_words']):
        raise AssertionError('polish discarded a source unit witness')
    report.update(status='verified_counted_improvement' if assembled_score(best,shift)<initial else 'verified_source_only',
        disjoint_leaf=actual,shared_leaf=leaf,full_core_integer_audit=audit,
        actual_score=score(actual['coefficients']),exact_integer_verified=True)
    save()
    print({k:report[k] for k in ('status','initial_moving_score','best_moving_score','actual_score','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=180)
    a=p.parse_args();run(a.source_report,a.output,seconds=a.seconds)
