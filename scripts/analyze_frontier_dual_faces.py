"""Recover exact supported norm faces and price missing quadratic columns.

An exact weighted-row identity B <= c*q, with |q|<=cap and
B==cap*||c||_1, forces each nonzero c_j to saturate q_j and each positively
weighted inequality to be tight. Floating duals only propose the integer
weights; the identity is rechecked with exact arithmetic before use.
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
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.search_routed_copy_inverse_leaf import rows
from scripts.search_supported_offset_inverse_leaf import support_columns
from scripts.search_frontier_supported_inverse_leaf import checkpoint_words
from scripts.certify_supported_offset_obstruction import integer_obstruction
from scripts.polish_streaming_fixed_leaf import atomic_json


def face_implications(rhs,coefficients,columns,cap):
    if len(coefficients)!=len(columns) or len(set(columns))!=len(columns):raise ValueError('distinct exact face columns required')
    if any(type(v) is not int for v in (*coefficients,rhs,cap)) or cap<1:
        raise ValueError('integer face identity required')
    norm=sum(map(abs,coefficients))
    return dict(strict_integer_obstruction=rhs>cap*norm,
        exact_saturated_face=norm>0 and rhs==cap*norm,
        fixed_coefficients=tuple((j,cap if c>0 else -cap) for j,c in zip(columns,coefficients) if c)
            if norm>0 and rhs==cap*norm else ())


def run(checkpoint,output,seconds=50):
    import gurobipy as gp
    if not 1<=seconds<=70:raise ValueError('finite face-analysis deadline required')
    start=time.monotonic();saved=json.loads(checkpoint.read_text())
    state_split=saved.get('format')=='cryptoqubo.state-split-offset-inverse-leaf.v1'
    if state_split:
        from scripts.split_counted_state_digit import split_state_case
        case=split_state_case(saved['state_axis'],saved['seed_source'],digit_weights=saved.get('digit_weights'))
    else:case=offset_geometry(4096,frontier=True)
    cap=2 if state_split else 4
    kind=saved['graph_family'];columns=support_columns(case,kind,frontier=True)
    if tuple(saved['graph_columns'])!=columns:raise ValueError('supported graph changed')
    words=tuple(sorted(checkpoint_words(case,saved)));_,F,b=rows(case,words);_,Z,_=rows(case,case['selected'])
    certificate=None;numeric=None;point=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('frontier_exact_dual_face_and_missing_columns',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.TimeLimit=seconds
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9;model.Params.Method=1
            q=model.addMVar(len(columns),lb=-gp.GRB.INFINITY);radius=model.addVar(lb=0)
            inequalities=model.addMConstr(F[:,columns].astype(float),q,gp.GRB.GREATER_EQUAL,b.astype(float))
            equalities=model.addMConstr(Z[:,columns].astype(float),q,gp.GRB.EQUAL,np.zeros(len(Z)))
            model.addConstr(q<=radius);model.addConstr(q>=-radius);model.setObjective(radius,gp.GRB.MINIMIZE)
            model.optimize();numeric=dict(status=int(model.Status),solutions=int(model.SolCount),
                radius=float(radius.X) if model.SolCount else None,solver_seconds=float(model.Runtime))
            if model.Status==gp.GRB.OPTIMAL:
                point=tuple(map(float,q.X));dual=np.asarray(inequalities.Pi);dualZ=np.asarray(equalities.Pi)
                for scale in range(1,1025):
                    lam=np.rint(scale*dual).astype(np.int64);mu=np.rint(scale*dualZ).astype(np.int64)
                    if np.any(lam<0):continue
                    li=np.flatnonzero(lam);zi=np.flatnonzero(mu)
                    full=integer_obstruction(F[li],b[li],Z[zi],lam[li],mu[zi],cap=cap)
                    if not full['rhs']:continue
                    coeff=full['weighted_coefficients'];restricted=tuple(coeff[i] for i in columns)
                    implications=face_implications(full['rhs'],restricted,columns,cap)
                    if not implications['exact_saturated_face'] and not implications['strict_integer_obstruction']:continue
                    outside=[i for i,v in enumerate(coeff) if v and i not in columns]
                    pairs=list(combinations(range(case['width']),2))
                    priced=tuple(dict(column=i,ports=pairs[i-case['width']],integer_dual_weight=coeff[i])
                        for i in sorted(outside,key=lambda j:(-abs(coeff[j]),j)))
                    certificate=dict(inequality_word_weights=tuple((words[i],int(lam[i])) for i in li),
                        zero_word_weights=tuple((int(case['selected'][i]),int(mu[i])) for i in zi),
                        rhs=full['rhs'],full_weighted_coefficients=coeff,
                        restricted_weighted_coefficient_l1=sum(map(abs,restricted)),
                        full_weighted_coefficient_l1=full['weighted_coefficient_l1'],
                        cap=cap,**implications,priced_missing_edges=priced,
                        full_quadratic_support_same_lower_bound=not outside,
                        dual_rounding_scale_used_only_to_propose_integers=scale)
                    break
    digit_pruning=None
    if state_split and certificate is not None and certificate['strict_integer_obstruction'] and len(case['state_split']['axes'])==1:
        from scripts.prune_split_digit_labels import prune_digits
        digit_pruning=prune_digits(case,certificate,cap)
    report=dict(format='cryptoqubo.frontier-supported-integer-dual-face.v1',modulus=4096,
        state_axis=saved.get('state_axis'),digit_weights=saved.get('digit_weights'),digit_label_pruning=digit_pruning,
        graph_family=kind,graph_columns=columns,seed_source=case['source'],seed_core_coefficients=case['seed'],
        teacher_zero_words=case['selected'],master_words=words,checkpoint=str(checkpoint),
        numeric_diagnostic=numeric,numeric_supported_coefficients=point,
        status='exact_integer_dual_face_verified' if certificate else 'no_exact_face_recovered',
        integer_certificate=certificate,seconds=time.monotonic()-start,
        scope='Fixed teacher AND supported graph only; full-support lower-bound scope explicitly tracked',
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report)
    print(dict(status=report['status'],graph=kind,numeric=numeric,
        fixed_coefficients=len(certificate['fixed_coefficients']) if certificate else 0,
        tight_inequalities=len(certificate['inequality_word_weights']) if certificate else 0,
        priced_missing_edges=len(certificate['priced_missing_edges']) if certificate else 0,
        candidate_digits=digit_pruning['candidate_digits'] if digit_pruning else None,
        seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--checkpoint',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=50)
    a=p.parse_args();run(a.checkpoint,a.output,a.seconds)
