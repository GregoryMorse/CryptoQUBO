"""Necessary threshold geometry before a one-state quadratic separator LP.

Q(z,s)=A(z)+s*B(z), where B is AFFINE in z. Requiring zero at the
correct state and gap>=1 at its complement forces (1-2*f(z))*B(z)>=1.
This is necessary, not sufficient. A positive threshold passes to the FULL
unbounded quadratic LP, integer reconstruction, domain repair, and cube audit.

When the threshold LP fails, rationalize its small Farkas ray and check every
integer equation exactly. The forbidden label pattern covers an affine block
of high-lift phases, all rejected by the SAME exact certificate. No Sidon or
other stronger proxy is used. Scope remains the fixed complete parent ZERO
CHART, not global one-state or global radix infeasibility.
"""
from __future__ import annotations
import argparse
from fractions import Fraction
from functools import reduce
import hashlib
import json
from math import gcd,lcm
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_dyadic_one_state_chart_lift import chart_case,phase_masks,restore_parent_penalty
from scripts.probe_dyadic_joint_orbit_lift import certificate
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf


def phase_labels(affine,carry):
    old=affine.shape[1]-1
    if old>12:raise ValueError('finite12-bit parent bound required')
    masks=np.asarray(list(phase_masks(old)),dtype=np.uint16)
    bits=((masks[:,None] >> np.arange(old,dtype=np.uint16)) & 1).astype(np.int16)
    labels=((bits @ affine[:,1:].astype(np.int16).T)+carry[None,:])%2
    return masks,labels.astype(np.int8)


def verify_threshold_certificate(affine,proof):
    rows=proof['rows'];weights=proof['weights'];labels=proof['labels']
    if not rows or len(rows)!=len(weights) or len(rows)!=len(labels) or len(set(rows))!=len(rows):
        raise ValueError('nonempty unique certificate rows required')
    if any(type(i) is not int or not 0<=i<len(affine) for i in rows):raise ValueError('row index out of range')
    if any(type(w) is not int or w<=0 for w in weights):raise ValueError('positive integer Farkas weights required')
    if any(type(v) is not int or v not in (0,1) for v in labels):raise ValueError('Boolean label pattern required')
    for j in range(affine.shape[1]):
        if sum(w*(1-2*v)*int(affine[i,j]) for i,w,v in zip(rows,weights,labels)):
            raise ValueError('Farkas coefficient sum is not exactly zero')
    # Every selected signed inequality has RHS1, so0>=sum(weights)>0.
    return sum(weights)


def integer_threshold_ray(affine,labels,ray):
    values=np.abs(np.asarray(ray,dtype=float))
    scale=float(values.max(initial=0))
    if not np.isfinite(scale) or scale<=0:return None
    indices=np.flatnonzero(values>scale*1e-9)
    if not len(indices):return None
    for bound in (64,256,4096,65536):
        fractions=[Fraction(float(values[i]/scale)).limit_denominator(bound) for i in indices]
        denominator=lcm(*(f.denominator for f in fractions))
        if denominator>2**40:continue
        weights=[int(f*denominator) for f in fractions]
        divisor=reduce(gcd,weights);weights=[w//divisor for w in weights]
        proof=dict(rows=list(map(int,indices)),weights=weights,labels=[int(labels[i]) for i in indices])
        try:proof['strict_integer_contradiction']=verify_threshold_certificate(affine,proof)
        except ValueError:continue
        return proof
    return None


def covered_phases(labels,proof):
    return np.all(labels[:,proof['rows']]==np.asarray(proof['labels']),axis=1)


def run(parent,output,seconds=85):
    import gurobipy as gp
    if not 1<=seconds<=120:raise ValueError('finite search deadline required')
    started=time.monotonic();deadline=started+seconds
    g,matrix,affine,carry=chart_case(parent);masks,labels=phase_labels(affine,carry)
    remaining=np.ones(len(masks),dtype=bool);exact_rejected=np.zeros(len(masks),dtype=bool)
    certificates=[];stages=[];threshold_counts={};quadratic_counts={};best=None
    threshold_solved=quadratic_solved=0
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('necessary_one_state_threshold_geometry',env=env) as threshold:
            threshold.Params.Threads=1;threshold.Params.SoftMemLimit=1;threshold.Params.Method=1
            threshold.Params.InfUnbdInfo=1;threshold.Params.DualReductions=0;threshold.Params.FeasibilityTol=1e-9
            b=threshold.addMVar(affine.shape[1],lb=-gp.GRB.INFINITY)
            constraints=threshold.addMConstr(affine.astype(float),b,gp.GRB.GREATER_EQUAL,np.ones(len(affine)))
            threshold.setObjective(0)
            while np.any(remaining) and deadline-time.monotonic()>.1 and best is None:
                index=int(np.flatnonzero(remaining)[0]);remaining[index]=False;values=labels[index]
                constraints.Sense=np.where(values==0,'>','<');constraints.RHS=(1-2*values).astype(float)
                threshold.Params.TimeLimit=min(.5,deadline-time.monotonic());threshold.optimize();threshold_solved+=1
                key=str(int(threshold.Status));threshold_counts[key]=threshold_counts.get(key,0)+1
                if threshold.Status==gp.GRB.INFEASIBLE:
                    proof=integer_threshold_ray(affine,values,constraints.FarkasDual)
                    if proof is not None:
                        cover=covered_phases(labels,proof);exact_rejected |= cover;remaining[cover]=False
                        proof.update(seed_phase_mask=int(masks[index]),covered_phase_masks=list(map(int,masks[cover])))
                        certificates.append(proof)
                    continue
                if not threshold.SolCount:continue
                if deadline-time.monotonic()<=.05:
                    remaining[index]=True;break
                phase=(0,*tuple((int(masks[index])>>i)&1 for i in range(g['old'])))
                required=(np.tile((0,1),len(carry))!=np.repeat(values,2)).astype(float)
                selected=2*np.arange(len(carry))+values
                with gp.Model('one_state_full_quadratic_face_LP',env=env) as model:
                    model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
                    model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=min(1,deadline-time.monotonic())
                    q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                    model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,required)
                    model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                    model.setObjective(0);model.optimize();quadratic_solved+=1
                    status=str(int(model.Status));quadratic_counts[status]=quadratic_counts.get(status,0)+1
                    if not model.SolCount:continue
                    stage=dict(phase_mask=int(masks[index]),numeric_status=int(model.Status),integer_verified=False)
                    for bare in common_denominator_candidates(q.X,matrix[selected],maximum=100000,denominator_limit=128):
                        if np.any(matrix.astype(np.int64) @ np.asarray(bare)<required):continue
                        restored,multiplier=restore_parent_penalty(g,bare)
                        try:best=certificate(g,phase,restored)
                        except ValueError:continue
                        best.update(construction='threshold_filtered_complete_chart_one_state_lift',
                            parent_penalty_multiplier=multiplier,old_parent_complete_zero_chart_retained=True,
                            uniform_linear_recurrence_proved=False,global_minimality_proved=False)
                        stage.update(integer_verified=True,parent_penalty_multiplier=multiplier);break
                    stages.append(stage)
    complete=not np.any(remaining)
    all_exact=bool(np.all(exact_rejected))
    report=dict(format='cryptoqubo.threshold-phase-cut-scan.v1',
        status='verified_finite_lift' if best else 'exact_fixed_chart_threshold_infeasible' if all_exact else 'no_verified_incumbent',
        parent_modulus=parent['modulus'],modulus=2*parent['modulus'],physical_variables=g['core']+1,auxiliary_bits=0,
        complete_affine_phase_masks=complete,phase_masks_total=len(masks),phase_masks_processed=int((~remaining).sum()),
        exact_threshold_rejected_phase_masks=int(exact_rejected.sum()),threshold_LPs_solved=threshold_solved,
        full_quadratic_LPs_solved=quadratic_solved,threshold_numeric_status_counts=threshold_counts,
        quadratic_numeric_status_counts=quadratic_counts,exact_threshold_certificates=certificates,
        every_affine_phase_exactly_threshold_infeasible=all_exact,integer_positive_stages=stages,
        necessary_condition_only=True,old_complete_zero_chart_required=True,
        scope='one new state on fixed complete inherited zero chart; all affine high-lift phases; no global radix or ANY-fiber infeasibility claim',
        global_infeasibility_proved=False,global_minimality_proved=False,uniform_linear_recurrence_proved=False,
        public_catalog_mutated=False,seconds=time.monotonic()-started)
    if best:report['best_certificate']=best
    atomic_json(output,report)
    print({k:report[k] for k in ('status','physical_variables','threshold_LPs_solved','full_quadratic_LPs_solved',
        'exact_threshold_rejected_phase_masks','seconds')},flush=True)
    return report


def verify_scan(parent,record):
    """Independent exact replay, no solver: check rays and phase-set coverage."""
    g,matrix,affine,carry=chart_case(parent);masks,labels=phase_labels(affine,carry)
    covered=np.zeros(len(masks),dtype=bool)
    for proof in record['exact_threshold_certificates']:
        verify_threshold_certificate(affine,proof);matches=covered_phases(labels,proof)
        if set(map(int,masks[matches]))!=set(proof['covered_phase_masks']):raise ValueError('reported phase coverage is incorrect')
        covered |= matches
    if int(covered.sum())!=record['exact_threshold_rejected_phase_masks']:raise ValueError('reported exact phase count is incorrect')
    if bool(np.all(covered))!=record['every_affine_phase_exactly_threshold_infeasible']:raise ValueError('incorrect complete exact-negative claim')
    if record.get('best_certificate'):verify_shared_leaf(record['best_certificate'])
    return dict(independent_integer_replay=True,phase_masks_total=len(masks),exact_phase_masks_covered=int(covered.sum()))


def make_manifest(portfolio,output):
    data=json.loads(portfolio.read_text())
    if not data['all_child_affine_phase_equivalences_verified']:raise ValueError('exactly verified portfolio required')
    base='research_results/compact_campaign_20261001/round264'
    jobs=[dict(name='portfolio_threshold_regression_tests',threads=1,args=['-m','pytest','-q',
        'tests/test_dyadic_threshold_phase_cuts.py','tests/test_dyadic_parent_portfolio.py',
        'tests/test_contextual_dyadic_gate_lift.py','tests/test_dyadic_projected_top_pair_lift.py']),
        dict(name='threshold_positive_control',threads=1,args=['scripts/scan_dyadic_threshold_phase_cuts.py',
            '--control','--seconds','20','--output',base+'/positive_control.json'])]
    rel=str(portfolio.relative_to(ROOT)).replace('\\','/')
    for index,row in enumerate(data['representatives']):
        jobs.append(dict(name=f"class_{index:02d}_{row['class_id']}",threads=1,
            args=['scripts/scan_dyadic_threshold_phase_cuts.py','--portfolio',rel,'--index',str(index),
                  '--seconds','85','--output',base+f'/class_{index:02d}.json']))
    manifest=dict(output_directory=base,jobs=jobs,
        scope='All32 finite equal-size512 parent charts after exact lift-safe old-gauge/output-exchange pruning. Necessary affine threshold filter only; every negative phase block has an independently replayed integer Farkas certificate. Threshold positives pass full unbounded one-state quadratic feasibility, integer recovery, exact domain repair, and complete child audit. .78only16GiBhard12GiBhigh swap0 sixcoreaffinity four1threadworkers3GiBchildAS; all aggregate owned caps must remain below half hostRAM;750sec runner wall,900sec unit ceiling. Numeric failure/timeout never implies global radix infeasibility.')
    atomic_json(output,manifest);print(dict(jobs=len(jobs),distinct_parent_classes=len(data['representatives'])),flush=True)
    return manifest


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path);parser.add_argument('--index',type=int)
    parser.add_argument('--parent',type=int,default=512);parser.add_argument('--control',action='store_true')
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--seconds',type=float,default=85)
    parser.add_argument('--make-manifest',action='store_true')
    args=parser.parse_args()
    if args.make_manifest:
        if not args.portfolio:parser.error('manifest requires --portfolio')
        make_manifest(args.portfolio.resolve(),args.output);sys.exit(0)
    if args.control:
        from scripts.probe_dyadic_joint_orbit_lift import small_control
        parent=small_control();source=None
    elif args.portfolio:
        source=json.loads(args.portfolio.read_text());parent=source['representatives'][args.index]['certificate']
    else:parent=compile_shared_inverse_leaf(args.parent);source=None
    result=run(parent,args.output,args.seconds)
    result['independent_replay']=verify_scan(parent,result)
    if source:
        row=source['representatives'][args.index]
        result.update(parent_portfolio_class_id=row['class_id'],parent_portfolio_representative_id=row['representative_id'],
            raw_parent_realizations_covered_by_exact_gauge_equivalence=row['raw_realizations'],
            parent_portfolio_sha256=hashlib.sha256(args.portfolio.read_bytes()).hexdigest())
    atomic_json(args.output,result)
