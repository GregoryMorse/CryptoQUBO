#!/usr/bin/env python3
"""Small integer neighborhoods of a fully checked streaming LP optimum.

This is a coefficient recovery experiment at an existing radix and fixed
semantic chart, not a global integer lower bound or a new variable family.
Every integer candidate must pass complete, exact Boolean-cube verification.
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

from scripts.polish_streaming_fixed_leaf import atomic_json, features, separate, side_residues, thresholds
from scripts.probe_square_chart_exchanges import coefficient_neighborhood_bounds
from scripts.promote_streaming_leaf import verified_streaming_entry


def normalize_recovery_source(source):
    """Expose an audited chart-polish envelope without changing its decoder.

    This conversion never trusts an envelope as a certificate: recovery_source
    still independently revalidates both its integer and continuous points.
    In particular nonzero affine offsets remain present and are rejected by
    this legacy zero-offset lane, not silently thrown away.
    """
    if source.get('format') in ('cryptoqubo.regularized-fixed-modular-polish.v1',
                                'cryptoqubo.modular-transversal-pivots.v1',
                                'cryptoqubo.transversal-expanded-integer-box.v1'):
        if source['format']=='cryptoqubo.transversal-expanded-integer-box.v1':
            selected=source['selected'];values=source['box_center_numeric_coefficients']
        else:
            from scripts.recover_transversal_integer_boxes import normalized_point_source
            data=normalized_point_source(source)
            selected=data['best_numeric_chart'];values=data['best_numeric_coefficients']
        result={key:source[key] for key in ('modulus','left_basis','right_basis','coefficients')}
        result.update(status='sat',mode=source.get('mode','product'),target=source.get('target',1),
            auxiliary_bits=source.get('auxiliary_bits',0),left_offset=source.get('left_offset',0),
            right_offset=source.get('right_offset',0),selected_words=selected,
            attempts=[dict(integer=False,continuous_coefficients=values)],
            valid_constraint_words=source.get('valid_constraint_words',()),
            recovery_source_format=source['format'])
        return result
    if source.get('format') != 'cryptoqubo.chart-exchange-probe.v1':
        return source
    rows = source.get('certificates', [])
    if len(rows) != 1 or rows[0].get('status') != 'sat':
        raise ValueError('LP recovery requires exactly one audited chart certificate')
    if not source.get('selected_words') or not source.get('attempts'):
        raise ValueError('LP recovery envelope must retain its transversal and LP attempt')
    result = dict(rows[0])
    result.update(selected_words=source['selected_words'], attempts=source['attempts'])
    return result


def rebase_recovery_source(source, certificate):
    """Reuse a checked LP with a better integer point on the IDENTICAL decoder.

    Changing the chart, offset or selected transversal is forbidden here.
    The replacement undergoes a fresh full-cube audit and exact selected-zero
    check, even if it carries an earlier verification report.
    """
    source = normalize_recovery_source(source)
    rows = certificate.get('certificates')
    if rows is not None:
        if len(rows) != 1:
            raise ValueError('exactly one replacement certificate required')
        certificate = rows[0]
    fields = dict(mode='product', target=1, left_offset=0, right_offset=0,
                  auxiliary_bits=0)
    for field in ('modulus', 'left_basis', 'right_basis', *fields):
        old = source.get(field, fields.get(field))
        new = certificate.get(field, fields.get(field))
        if isinstance(old, (tuple, list)):
            old, new = tuple(old), tuple(new)
        if old != new:
            raise ValueError('replacement must use the identical affine semantic decoder')
    _key, _entry, audit = verified_streaming_entry(certificate)
    _, equations = features(source['selected_words'],
                            len(source['left_basis']) + len(source['right_basis']))
    coefficients = tuple(map(int, certificate['coefficients']))
    if np.any(equations.astype(np.int64) @ np.asarray(coefficients, dtype=np.int64)):
        raise ValueError('replacement lost a selected semantic zero')
    from scripts.polish_streaming_fixed_leaf import score
    if score(coefficients) > score(source['coefficients']):
        raise ValueError('replacement integer coefficient score is worse')
    result = dict(source)
    result.update(coefficients=coefficients, verification=audit,
                  recovery_incumbent_rebased=True)
    return result


def recovery_source(source, maximum_total_variables=18, deadline=None,*,require_incumbent_zeros=True):
    source = normalize_recovery_source(source)
    width = len(source['left_basis'])+len(source['right_basis'])
    if width > maximum_total_variables or maximum_total_variables not in (18,20):
        raise ValueError('source exceeds the explicit streaming variable limit')
    if source.get('auxiliary_bits',0):
        raise ValueError('this LP-neighborhood lane requires aux=0')
    _key,_entry,audit = verified_streaming_entry(source)
    p,target = source['modulus'],source.get('target',1)
    mode = source.get('mode','product')
    left,right = side_residues(source['left_basis'],p),side_residues(source['right_basis'],p)
    raw = source['selected_words']
    if any(int(word) != word or not 0 <= word < 1 << width for word in raw):
        raise ValueError('selected words must be exact in-range Boolean words')
    selected = tuple(map(int,raw))
    expected = {tuple(semantic) for semantic,_word in audit['witnesses']}
    semantics = [(int(left[word & ((1 << len(source['left_basis']))-1)]),
                  int(right[word >> len(source['left_basis'])])) for word in selected]
    if len(selected) != len(expected) or set(semantics) != expected:
        raise ValueError('fixed chart must contain exactly one witness per semantic group')
    lp = next((record for record in source['attempts'] if not record['integer'] and
               record.get('continuous_coefficients')),None)
    if lp is None:
        raise ValueError('a retained full-cube feasible LP point is required')
    values = np.asarray(lp['continuous_coefficients'],dtype=float)
    if values.shape != (width*(width+1)//2+1,) or not np.all(np.isfinite(values)):
        raise ValueError('invalid continuous coefficient vector')
    _,selected_features = features(selected,width)
    if require_incumbent_zeros and np.any(selected_features.astype(np.int64)@np.asarray(source['coefficients'],dtype=np.int64)):
        raise ValueError('integer incumbent lost a selected semantic zero')
    bad,continuous_audit = separate(values,left,right,p,target,mode=mode,deadline=deadline)
    if (bad is None or bad or np.max(np.abs(selected_features @ values)) > 1e-6):
        raise ValueError('LP point failed or timed out in full-cube and selected-zero revalidation')
    return width,left,right,selected,selected_features,values,audit


def integer_neighborhood(source,left,right,selected,selected_features,center,cap,radius,
                         active,*,timeout=12,threads=4):
    import gurobipy as gp
    lower,upper = coefficient_neighborhood_bounds(center,cap,radius)
    width = len(source['left_basis'])+len(source['right_basis'])
    p,target,mode = source['modulus'],source.get('target',1),source.get('mode','product')
    deadline = time.monotonic()+timeout
    with gp.Env(params={'OutputFlag': 0, 'ThreadLimit': threads}) as env, \
         gp.Model('streaming_integer_coefficient_neighborhood', env=env) as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = threads
        model.Params.SoftMemLimit = 3.0
        model.Params.MIPFocus = 1
        model.Params.SolutionLimit = 1
        q = model.addMVar(len(center),lb=lower,ub=upper,vtype=gp.GRB.INTEGER)
        model.addMConstr(selected_features,q,gp.GRB.EQUAL,np.zeros(len(selected)))
        q.Start = np.rint(center)
        model.setObjective(0.0)
        loaded = set()
        def add_rows(words):
            new = sorted(set(map(int,words))-loaded)
            if not new:
                return
            _,matrix = features(new,width)
            rhs = thresholds(new,left,right,len(source['left_basis']),p,target,mode)
            model.addMConstr(matrix,q,gp.GRB.GREATER_EQUAL,rhs.astype(float))
            loaded.update(new)
            active.update(new)
        add_rows(active)
        while time.monotonic() < deadline:
            remaining = deadline-time.monotonic()
            audit_reserve = 4 if width >= 20 else 1
            if remaining <= audit_reserve:
                break
            model.Params.TimeLimit = max(0.001,remaining-audit_reserve)
            model.optimize()
            if not model.SolCount:
                return None,int(model.Status),active
            candidate = tuple(map(int,np.rint(q.X)))
            bad,audit = separate(candidate,left,right,p,target,exact=True,mode=mode,deadline=deadline)
            if bad is None:
                return None,9,active
            if not bad and audit['status'] == 'verified':
                return candidate,int(model.Status),active
            if not bad or not set(bad)-loaded:
                return None,9,active
            add_rows(bad)
    return None,9,active


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--cap',type=int,required=True)
    parser.add_argument('--scales',type=float,nargs='+',default=[1,1.25,1.5,2,3])
    parser.add_argument('--radii',type=int,nargs='+',default=[1,2,4])
    parser.add_argument('--integer-seconds',type=float,default=12)
    parser.add_argument('--max-seconds',type=float,default=120)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--maximum-total-variables',type=int,choices=(18,20),default=18)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if (min(args.cap,args.integer_seconds,args.max_seconds,args.threads) <= 0
        or any(scale < 1 or not np.isfinite(scale) for scale in args.scales)
        or any(radius < 0 for radius in args.radii)):
        parser.error('positive finite budgets, scales >=1 and nonnegative radii required')
    source = normalize_recovery_source(json.loads(args.input.read_text()))
    started = time.monotonic()
    width,left,right,selected,selected_features,values,audit = recovery_source(
        source,args.maximum_total_variables,started+args.max_seconds)
    active = set(selected)
    active.update(audit['all_zero_words'])
    active.update(map(int,np.linspace(0,(1 << width)-1,min(2048,1 << width))))
    report = {'format':'cryptoqubo.chart-exchange-probe.v1','status':'running',
              'modulus':source['modulus'],'mode':source.get('mode','product'),
              'target':source.get('target',1),'exhaustive':False,
              'scope':'bounded integer coefficient neighborhoods of a fully checked fixed-chart LP point',
              'maximum_total_variables':args.maximum_total_variables,
              'streaming_full_cube_oracle':True,'records':[],'certificates':[]}
    atomic_json(args.output,report)
    for scale in args.scales:
        for radius in args.radii:
            remaining = args.max_seconds-(time.monotonic()-started)
            if remaining <= 0 or report['certificates']:
                break
            center = scale * values
            record = {'scale':scale,'radius':radius,'cap':args.cap}
            try:
                coefficient_neighborhood_bounds(center,args.cap,radius)
            except ValueError:
                record['status'] = 'empty_neighborhood'
            else:
                coefficients,status,active = integer_neighborhood(source,left,right,selected,
                    selected_features,center,args.cap,radius,active,
                    timeout=min(remaining,args.integer_seconds),threads=args.threads)
                record.update(integer_status=status,active_rows=len(active))
                if coefficients is not None:
                    candidate = {k:source[k] for k in ('modulus','left_basis','right_basis')}
                    candidate.update(status='sat',mode=source.get('mode','product'),
                        target=source.get('target',1),auxiliary_bits=0,coefficients=coefficients,
                        max_abs_coefficient=max(map(abs,coefficients)),
                        nonzero_coefficients=sum(value != 0 for value in coefficients),
                        coefficient_l1=sum(map(abs,coefficients)),
                        method='globally-audited LP-centered integer coefficient neighborhood')
                    _key,_entry,candidate['verification'] = verified_streaming_entry(candidate)
                    report['certificates'].append(candidate)
                    record['status'] = 'sat'
            report['records'].append(record)
            atomic_json(args.output,report)
        if report['certificates']:
            break
    report.update(status='sat' if report['certificates'] else 'unknown',
                  seconds=time.monotonic()-started)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
