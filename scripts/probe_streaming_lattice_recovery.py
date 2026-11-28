#!/usr/bin/env python3
"""Integer-zero-lattice recovery of a verified streaming LP leaf.

Smith/LLL/Babai is an arithmetic rounding heuristic, not a leaf generator or
an optimality proof. Every candidate annihilates its semantic zero equations
exactly, then faces a cheap valid-row subset and a complete streaming audit.
Run expensive kernel reduction only inside the bounded campaign runner: its
external deadline also covers non-interruptible computer-algebra operations.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json,features,separate,thresholds,score
from scripts.probe_streaming_integer_recovery import (
    recovery_source, normalize_recovery_source, rebase_recovery_source)
from scripts.promote_streaming_leaf import verified_streaming_entry


def validate_kernel_candidate(equalities, candidate):
    """Reject float/unsafe vectors before exact lattice and energy operations."""
    if (len(candidate) != equalities.shape[1] or
        any(int(value) != value or abs(value) > 10**9 for value in candidate)):
        return False
    return not np.any(equalities @ np.asarray(candidate,dtype=np.int64))


def source_blended_target(lp,incumbent,invalid_gap,scale,blend):
    if invalid_gap < 1 or scale < 1 or not 0 <= blend <= 1:
        raise ValueError('positive integer gap, scale >=1 and blend in [0,1] required')
    return scale*((1-blend)*np.asarray(lp,dtype=float)+
                  blend*np.asarray(incumbent,dtype=float)/invalid_gap)


def validate_reference_only_mode(kernel_method,blends,incumbent_radius,compare_rational_sublattice=False):
    """A globally valid off-chart benchmark must never become a kernel row.

    The alternative chart's complete saturated integer kernel is constructed
    independently. No old-incumbent mixture, coordinate move or generated
    sublattice is permitted in this mode.
    """
    if (kernel_method not in ('smith','lll-embedding') or any(v!=0 for v in blends)
            or incumbent_radius or compare_rational_sublattice):
        raise ValueError('reference-only recovery requires the full kernel, zero blends and no incumbent moves/sublattice comparison')


def rational_kernel_with_incumbent(equalities,incumbent):
    """An exact, usually low-height sublattice, explicitly not the full kernel.

    Add the incumbent before Hermite reduction so this generated lattice
    contains the already verified feasible vector, not just cleared rational
    nullspace generators. Hermite reduction removes the redundant extra row.
    """
    import sympy as sp
    from sympy.matrices.normalforms import hermite_normal_form
    from scripts.recondition_leaf_integer_lattice import primitive_rational_kernel_basis
    if not validate_kernel_candidate(equalities,incumbent):
        raise ValueError('incumbent must be an exact integer zero-lattice vector')
    basis = primitive_rational_kernel_basis(equalities)
    return hermite_normal_form(basis.col_join(sp.Matrix([list(incumbent)])).T).T


def integer_lattice_repair(source,left,right,basis,candidate,active,*,cap,radius,timeout,threads=4,checkpoint=None,minimize_maximum=False,cuts=None,prefer_small_moves=False):
    """Integral basis moves; radius=None removes the coordinate box entirely.

    Coefficient bounds remain. Completeness needs a caller-verified saturated
    basis; a generated sublattice does not become complete by removing a box.
    """
    import gurobipy as gp
    basis = np.asarray(basis,dtype=np.int64)
    if basis.ndim != 2 or np.max(np.abs(basis),initial=0) > 10**6:
        raise ValueError('a small safe integral basis is required')
    if radius is not None and(type(radius)is not int or radius<1):raise ValueError('positive coordinate radius or explicit None required')
    if cuts not in(None,0,1,2,3)or(minimize_maximum and prefer_small_moves):raise ValueError('explicit cut policy and one objective required')
    candidate = np.asarray(candidate,dtype=np.int64)
    width = len(source['left_basis'])+len(source['right_basis'])
    p,target,mode = source['modulus'],source.get('target',1),source.get('mode','product')
    deadline = time.monotonic()+timeout
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': threads}) as env, \
         gp.Model('small_integer_lattice_coordinate_repair', env=env) as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = threads
        model.Params.SoftMemLimit = 3.0
        model.Params.FeasibilityTol = 1e-9
        model.Params.IntFeasTol = 1e-9
        model.Params.MIPFocus = 1
        if cuts is not None:model.Params.Cuts=cuts
        if not minimize_maximum:
            model.Params.SolutionLimit = 1
        coordinate_bound=gp.GRB.INFINITY if radius is None else radius
        delta = model.addMVar(len(basis),lb=-coordinate_bound,ub=coordinate_bound,vtype=gp.GRB.INTEGER)
        model.addMConstr(basis.T.astype(float),delta,gp.GRB.LESS_EQUAL,(cap-candidate).astype(float))
        model.addMConstr(basis.T.astype(float),delta,gp.GRB.GREATER_EQUAL,(-cap-candidate).astype(float))
        delta.Start = np.zeros(len(basis))
        maximum = None
        if minimize_maximum:
            maximum = model.addVar(lb=0,ub=cap,vtype=gp.GRB.INTEGER)
            physical = candidate[:-1]+basis[:,:-1].T.astype(float)@delta
            model.addConstr(physical<=maximum);model.addConstr(physical>=-maximum)
            maximum.Start = max(map(abs,map(int,candidate[:-1])))
            model.setObjective(maximum,gp.GRB.MINIMIZE)
        elif prefer_small_moves:
            distance=model.addMVar(len(basis),lb=0)
            model.addConstr(distance>=delta);model.addConstr(distance>=-delta)
            model.setObjective(distance.sum())
            delta.VarHintVal=np.zeros(len(basis));delta.VarHintPri=np.ones(len(basis),dtype=int)
        else:
            model.setObjective(0.0)
        loaded = set()
        def add_rows(words):
            new = sorted(set(map(int,words))-loaded)
            if not new:
                return
            _,matrix = features(new,width)
            required = thresholds(new,left,right,len(source['left_basis']),p,target,mode)
            coefficients = matrix @ basis.T
            rhs = required-matrix @ candidate
            model.addMConstr(coefficients.astype(float),delta,gp.GRB.GREATER_EQUAL,rhs.astype(float))
            loaded.update(new)
            active.update(new)
        add_rows(active)
        while time.monotonic() < deadline:
            remaining = deadline-time.monotonic()
            audit_reserve = 4 if width >= 20 else 1
            if remaining <= audit_reserve:
                break
            model.Params.TimeLimit = max(0.001,remaining-audit_reserve)
            if minimize_maximum:
                delta.Start = np.zeros(len(basis))
                maximum.Start = max(map(abs,map(int,candidate[:-1])))
            model.optimize()
            if not model.SolCount:
                return None,int(model.Status)
            repaired = tuple(map(int,candidate+np.rint(delta.X).astype(np.int64) @ basis))
            if max(map(abs,repaired)) > cap:
                return None,9
            if checkpoint:checkpoint(repaired,None)
            bad,audit = separate(repaired,left,right,p,target,exact=True,mode=mode,deadline=deadline)
            if checkpoint:checkpoint(repaired,audit)
            if bad is None:
                return None,9
            if not bad and audit['status'] == 'verified':
                return repaired,int(model.Status)
            if not bad or not set(bad)-loaded:
                return None,9
            add_rows(bad)
    return None,9


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--incumbent', type=Path,
                        help='independently rechecked better integer point on the identical decoder')
    parser.add_argument('--max-seconds',type=float,default=120)
    parser.add_argument('--maximum-total-variables',type=int,choices=(18,20),default=18)
    parser.add_argument('--scales',type=float,nargs='+',default=[1,2,3,4,6,8])
    parser.add_argument('--blends',type=float,nargs='+',default=[0,0.125,0.25,0.5])
    parser.add_argument('--samples',type=int,default=3)
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--kernel-method',choices=('smith','rational-with-incumbent','lll-embedding'),
                        default='rational-with-incumbent')
    parser.add_argument('--integer-seconds',type=float,default=0,
                        help='opt-in finite basis-coordinate integer repair after plain rounding')
    parser.add_argument('--coordinate-radius',type=int,default=2)
    parser.add_argument('--incumbent-radius',type=int,default=0,
                        help='first try small zero-lattice moves from the known exact incumbent (0 disables)')
    parser.add_argument('--reference-only',action='store_true',
                        help='old integer point is only a globally audited benchmark; construct the new chart full kernel independently')
    parser.add_argument('--cap',type=int)
    parser.add_argument('--compare-rational-sublattice',action='store_true')
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if (args.max_seconds <= 0 or not np.isfinite(args.max_seconds) or args.samples < 1 or
        any(scale < 1 or not np.isfinite(scale) for scale in args.scales) or
        any(not 0 <= blend <= 1 for blend in args.blends) or
        args.integer_seconds < 0 or not np.isfinite(args.integer_seconds) or
        min(args.coordinate_radius,args.threads) < 1 or not 0<=args.incumbent_radius<=4
        or (args.cap is not None and args.cap < 1)):
        parser.error('finite positive budget/samples and valid scales/blends required')
    if args.reference_only:
        if args.incumbent:parser.error('reference-only mode cannot rebase through a selected-zero incumbent')
        try:validate_reference_only_mode(args.kernel_method,args.blends,args.incumbent_radius,args.compare_rational_sublattice)
        except ValueError as error:parser.error(str(error))
    source = normalize_recovery_source(json.loads(args.input.read_text()))
    if args.incumbent:
        source = rebase_recovery_source(source, json.loads(args.incumbent.read_text()))
    started = time.monotonic()
    deadline = started+args.max_seconds
    width,left,right,selected,equalities,values,audit = recovery_source(
        source,args.maximum_total_variables,deadline,require_incumbent_zeros=not args.reference_only)
    report = dict(format='cryptoqubo.chart-exchange-probe.v1',status='running',
                  modulus=source['modulus'],mode=source.get('mode','product'),
                  target=source.get('target',1),exhaustive=False,
                  scope='finite integer-zero-lattice recovery at one verified fixed semantic chart',
                  kernel_method=args.kernel_method,full_integer_kernel=args.kernel_method == 'smith',
                  phase='constructing_integer_kernel',
                  input_path=args.input.as_posix(),incumbent_path=args.incumbent.as_posix() if args.incumbent else None,
                  baseline_score=score(source['coefficients']),
                  integer_baseline_is_reference_only=args.reference_only,
                  records=[],certificates=[])
    atomic_json(args.output,report)
    from scripts.recondition_leaf_integer_lattice import (
        integer_kernel_basis,embedding_integer_kernel_basis,integral_sublattice_index,
        reduce_integer_rows,babai_qr_rows,babai_nearest_rows,primitive)
    kernel_started = time.monotonic()
    if args.kernel_method == 'lll-embedding':
        basis,proof = embedding_integer_kernel_basis(equalities)
        report.update(full_integer_kernel=True,kernel_saturation_proof=proof)
        if args.compare_rational_sublattice:
            sub=rational_kernel_with_incumbent(equalities,source['coefficients'])
            index=integral_sublattice_index(basis,sub)
            report.update(prior_rational_sublattice_index=index,
                          prior_sublattice_was_complete=index == 1)
    else:
        basis = (integer_kernel_basis(equalities) if args.kernel_method == 'smith' else
                 rational_kernel_with_incumbent(equalities,source['coefficients']))
    report.update(phase='reducing_integer_kernel',kernel_construction_seconds=time.monotonic()-kernel_started,
                  kernel_dimension=basis.rows,ambient_dimension=basis.cols,
                  maximum_kernel_entry_bits=max(abs(int(value)).bit_length() for value in basis))
    atomic_json(args.output,report)
    reduced,method = reduce_integer_rows(basis)
    if reduced.rows != basis.rows or reduced.cols != equalities.shape[1]:
        raise AssertionError('kernel reduction changed lattice dimensions')
    import sympy as sp
    if sp.Matrix(equalities.astype(int).tolist())*reduced.T != sp.zeros(len(equalities),reduced.rows):
        raise AssertionError('reduced integer basis violates semantic zero equations')
    if reduced.rows>211 or max((abs(int(v)) for v in reduced),default=0)>10**6:
        report.update(status='unknown',phase='finite_reduced_basis_height_guard',seconds=time.monotonic()-started)
        atomic_json(args.output,report)
        return
    decomposition = babai_qr_rows(reduced)
    integer_basis = np.asarray(reduced.tolist(),dtype=np.int64)
    report.update(kernel_dimension=reduced.rows,ambient_dimension=reduced.cols,
                  reducer=method,kernel_seconds=time.monotonic()-kernel_started,
                  integer_kernel_verified=True,integer_basis=integer_basis.tolist(),
                  phase='testing_nearest_lattice_vectors')
    atomic_json(args.output,report)
    active = set(selected) | set(audit['all_zero_words'])
    active.update(map(int,source.get('valid_constraint_words',())))
    active.update(map(int,np.linspace(0,(1 << width)-1,min(4096,1 << width))))
    rng = np.random.default_rng(args.seed)
    baseline = score(source['coefficients'])
    seen = set()
    done = False
    report['pending_integer_points']=[]
    def checkpoint(candidate,audit=None):
        points=report['pending_integer_points']
        if audit is None:
            points.append(dict(coefficients=tuple(candidate),status='pending_exact_cube_audit'))
        else:
            if not points or tuple(points[-1]['coefficients'])!=tuple(candidate):raise AssertionError('integer audit checkpoint does not match its proposal')
            points[-1].update(status=audit['status'],audit=audit)
        report['active_words']=sorted(active)
        atomic_json(args.output,report)
    if args.incumbent_radius and args.integer_seconds>0 and time.monotonic()<deadline:
        incumbent=tuple(map(int,source['coefficients']))
        repaired,status=integer_lattice_repair(source,left,right,integer_basis,incumbent,active,
            cap=args.cap or baseline[0]-1,radius=args.incumbent_radius,
            timeout=min(args.integer_seconds,deadline-time.monotonic()),threads=args.threads,checkpoint=checkpoint)
        row=dict(kind='small_moves_from_exact_incumbent',radius=args.incumbent_radius,lattice_integer_status=status)
        if repaired is not None:
            if not validate_kernel_candidate(equalities,repaired):raise AssertionError('incumbent repair left zero lattice')
            row['score']=score(repaired)
            if score(repaired)<baseline:
                certificate={key:source[key] for key in ('modulus','left_basis','right_basis')}
                certificate.update(status='sat',mode=source.get('mode','product'),target=source.get('target',1),
                    auxiliary_bits=0,coefficients=repaired,max_abs_coefficient=score(repaired)[0],
                    nonzero_coefficients=score(repaired)[1],coefficient_l1=score(repaired)[2],
                    method='small exact-zero-lattice moves from the independently verified incumbent')
                certificate['verification']=verified_streaming_entry(certificate)[2]
                report['certificates'].append(certificate);row['status']='integer_repaired_sat';done=True
        report['records'].append(row);atomic_json(args.output,report)
    for scale in args.scales:
        for blend in args.blends:
            target = (scale*values if args.reference_only else
                source_blended_target(values,source['coefficients'],audit['minimum_invalid_energy'],scale,blend))
            if np.max(np.abs(target)) > baseline[0]:
                continue
            for sample in range(args.samples):
                if time.monotonic() >= deadline or done:
                    done = True
                    break
                perturbed = target if sample == 0 else target+rng.uniform(-1,1,len(target))
                candidate,_coordinates = babai_nearest_rows(reduced,perturbed,decomposition)
                candidate = primitive(candidate)
                if candidate in seen:
                    continue
                seen.add(candidate)
                record = dict(scale=scale,blend=blend,sample=sample,score=score(candidate))
                if not validate_kernel_candidate(equalities,candidate):
                    raise AssertionError('nearest-plane candidate is not an exact safe kernel vector')
                if score(candidate) >= baseline:
                    record['status'] = 'not_an_improvement'
                elif args.cap is not None and score(candidate)[0] > args.cap:
                    record['status'] = 'above_target_cap'
                else:
                    words = sorted(active)
                    _,matrix = features(words,width)
                    required = thresholds(words,left,right,len(source['left_basis']),
                        source['modulus'],source.get('target',1),source.get('mode','product'))
                    subset_energy = matrix @ np.asarray(candidate,dtype=np.int64)
                    record['minimum_subset_slack'] = int(np.min(subset_energy-required))
                    if np.any(subset_energy < required):
                        record['status'] = 'subset_rejected'
                    else:
                        checkpoint(candidate)
                        bad,exact_audit = separate(candidate,left,right,source['modulus'],
                            source.get('target',1),exact=True,mode=source.get('mode','product'),
                            deadline=deadline)
                        checkpoint(candidate,exact_audit)
                        record['status'] = exact_audit['status']
                        if bad is not None:
                            active.update(bad)
                        if not bad and exact_audit['status'] == 'verified':
                            certificate = {key:source[key] for key in ('modulus','left_basis','right_basis')}
                            certificate.update(status='sat',mode=source.get('mode','product'),
                                target=source.get('target',1),auxiliary_bits=0,coefficients=candidate,
                                max_abs_coefficient=score(candidate)[0],nonzero_coefficients=score(candidate)[1],
                                coefficient_l1=score(candidate)[2],
                                method='verified LP point, exact integer zero lattice, LLL/Babai rounding')
                            certificate['verification'] = verified_streaming_entry(certificate)[2]
                            report['certificates'].append(certificate)
                            done = True
                if (not done and args.integer_seconds > 0 and sample == 0 and
                    time.monotonic() < deadline and record.get('status') != 'not_an_improvement'):
                    repaired,status = integer_lattice_repair(source,left,right,integer_basis,candidate,active,
                        cap=args.cap or baseline[0]-1,radius=args.coordinate_radius,
                        timeout=min(args.integer_seconds,deadline-time.monotonic()),threads=args.threads,
                        checkpoint=checkpoint)
                    record.update(lattice_integer_status=status,active_rows=len(active))
                    if repaired is not None:
                        if not validate_kernel_candidate(equalities,repaired):
                            raise AssertionError('repaired vector left the exact zero lattice')
                        certificate = {key:source[key] for key in ('modulus','left_basis','right_basis')}
                        certificate.update(status='sat',mode=source.get('mode','product'),
                            target=source.get('target',1),auxiliary_bits=0,coefficients=repaired,
                            max_abs_coefficient=score(repaired)[0],nonzero_coefficients=score(repaired)[1],
                            coefficient_l1=score(repaired)[2],method='LLL/Babai plus bounded integer lattice-coordinate repair')
                        certificate['verification'] = verified_streaming_entry(certificate)[2]
                        report['certificates'].append(certificate)
                        record['status'] = 'integer_repaired_sat'
                        record['repaired_score'] = score(repaired)
                        done = True
                report['records'].append(record)
                report['active_words']=sorted(active)
                atomic_json(args.output,report)
            if done:
                break
        if done:
            break
    report.update(status='sat' if report['certificates'] else 'unknown',phase='finished',
                  seconds=time.monotonic()-started,unique_candidates=len(seen))
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
