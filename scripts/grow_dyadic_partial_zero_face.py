"""Grow a known partial face using small one-row LP extensions, not a MIP.

Retain one existing zero per covered unit, then try a zero in an uncovered
unit. This restricts a fixed phase/representative chart; failures are NOT
radix infeasibility. Every positive leaf needs exact recovery and a full cube
audit. Numeric partial points remain research records only.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_dyadic_controller_coupled_sat_lp import make_all_physical_case,all_physical_accept
from scripts.refine_dyadic_partial_zero_faces import feasible_coverage_start
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict,verify_farkas_conflict
from scripts.polish_streaming_fixed_leaf import atomic_json


def grow(parent,source,output,*,seconds=45,maximum_lps=256):
    import gurobipy as gp
    if not 1<=seconds<=90 or not 1<=maximum_lps<=512:raise ValueError('bounded finite LP extension required')
    if (parent['modulus']!=512 or parent['variables']!=12 or source.get('physical_variables')!=14 or
        source.get('search_architecture')!='all_physical_coordinate_energy'):
        raise ValueError('bounded all-physical fourteen-coordinate source required')
    started=time.monotonic();case=make_all_physical_case(parent,1,False,
        digit_multiplier=source.get('repeated_digit_multiplier',1));g=case['g']
    point=source['best_numeric_candidate'];phase=tuple(point['phase'])
    values=np.asarray(point['numeric_coefficients'],dtype=float)
    if np.max(np.abs(values),initial=0)>1e6:raise ValueError('numeric source coefficient guard exceeded')
    values,rhs,groups,picks,covered,bump=feasible_coverage_start(case,values,phase)
    if bump or int(covered.sum())!=point['covered_groups']:
        raise ValueError('source numeric cone/coverage claim was not reproduced')
    initial=int(covered.sum());selected=list(map(int,picks[covered]));original_selected=tuple(selected)
    invalid=case['case']['reduced']['invalid_matrix'];matrix=np.vstack((g['matrix'],invalid)).astype(np.int64)
    bounds=np.concatenate((rhs,np.ones(len(invalid),dtype=np.int8)))
    attempts=[];conflicts=[];best=None;stop='deadline';deadline=started+seconds
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('one_row_known_partial_face_extension',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
            q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
            gap=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
            equalities=model.addMConstr(g['matrix'][selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
            scalars=q.tolist();model.setObjective(0);retained=[];retained_groups=covered.copy()
            for group_index in np.flatnonzero(~covered):
                if covered[group_index]:continue
                energy=g['matrix'].astype(float) @ values
                ordered=sorted(map(int,groups[group_index]),key=lambda row:(energy[row],row))
                for row in ordered:
                    if time.monotonic()>=deadline or len(attempts)>=maximum_lps:break
                    trial=model.addConstr(gp.LinExpr(g['matrix'][row].astype(float).tolist(),scalars)==0)
                    model.Params.TimeLimit=min(1,max(.001,deadline-time.monotonic()));model.optimize()
                    item=dict(group=int(group_index),row=row,numeric_status=int(model.Status))
                    if model.Status==gp.GRB.OPTIMAL and model.SolCount:
                        candidate=np.asarray(q.X);energies=g['matrix'].astype(float) @ candidate
                        if (not np.all(np.isfinite(candidate)) or np.any(energies<rhs-1e-7) or
                            np.any(invalid.astype(float) @ candidate<1-1e-7) or
                            np.max(np.abs(energies[selected+[row]]),initial=0)>1e-7):
                            raise ValueError('numeric extension failed cone/zero audit')
                        selected.append(row);retained.append(trial);retained_groups[group_index]=True;values=candidate
                        picks=np.asarray([rows[np.argmin(energies[rows])] for rows in groups],dtype=np.int64)
                        covered=energies[picks]<=1e-7;item['numeric_coverage']=int(covered.sum())
                        # Keep every new covered group, not just the explicitly
                        # tried row: later LPs must not silently lose progress.
                        for gain in np.flatnonzero(covered & ~retained_groups):
                            extra=int(picks[gain]);selected.append(extra)
                            retained.append(model.addConstr(gp.LinExpr(g['matrix'][extra].astype(float).tolist(),scalars)==0))
                            retained_groups[gain]=True
                        item['extension_retained']=True;attempts.append(item)
                        if covered.all():best=all_physical_accept(case,phase,values,picks)
                        break
                    if model.Status==gp.GRB.INFEASIBLE:
                        zero_dual=np.r_[equalities.FarkasDual,[c.FarkasDual for c in retained+[trial]]]
                        proof=recover_farkas_conflict(matrix,bounds,g['matrix'],np.asarray(selected+[row],dtype=np.int64),
                            gap.FarkasDual,zero_dual,kernel_support_limit=110,kernel_feature_limit=110)
                        if proof:
                            verify_farkas_conflict(matrix,bounds,g['matrix'],proof);item['exact_scoped_conflict']=len(conflicts);conflicts.append(proof)
                        else:item['numeric_infeasibility_not_certified']=True
                    attempts.append(item);model.remove(trial);model.update()
                if best:stop='verified_integer_complete_leaf';break
                if time.monotonic()>=deadline or len(attempts)>=maximum_lps:
                    stop='LP_limit' if len(attempts)>=maximum_lps else 'deadline';break
            else:stop='all_initial_missing_group_extensions_tested'
    energies=g['matrix'].astype(float) @ values
    picks=np.asarray([rows[np.argmin(energies[rows])] for rows in groups],dtype=np.int64)
    coverage=int((energies[picks]<=1e-7).sum())
    report=dict(format='cryptoqubo.partial-zero-face-one-row-growth.v1',
        status='verified_finite_lift' if best else 'no_verified_complete_leaf',stop_reason=stop,
        modulus=1024,physical_variables=14,auxiliary_bits=0,search_architecture='all_physical_coordinate_energy',
        repeated_digit_multiplier=case['repeated_digit_multiplier'],fixed_phase=phase,
        parent_decoder_sha256=hashlib.sha256(json.dumps(parent,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        initial_numeric_covered_groups=initial,final_numeric_covered_groups=coverage,total_groups=len(groups),
        original_retained_zero_rows=original_selected,final_retained_zero_rows=selected,
        attempts=attempts,exact_fixed_phase_conflicts=conflicts,
        best_numeric_candidate=dict(phase=phase,numeric_coefficients=list(map(float,values)),covered_groups=coverage,
            minimum_rows=list(map(int,picks)),numeric_only_not_a_catalog_certificate=True),
        global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,public_catalog_mutated=False,
        seconds=time.monotonic()-started)
    if best:report['best_certificate']=best
    atomic_json(output,report);print({k:report[k] for k in ('status','initial_numeric_covered_groups','final_numeric_covered_groups','stop_reason','seconds')},flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path,required=True);parser.add_argument('--index',type=int,required=True)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--seconds',type=float,default=45)
    parser.add_argument('--maximum-lps',type=int,default=256);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();parent=json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate']
    grow(parent,json.loads(args.source.read_text()),args.output,seconds=args.seconds,maximum_lps=args.maximum_lps)
