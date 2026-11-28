"""Exact weighted-row obstructions for a FIXED teacher and graph support.

For nonnegative integers lambda and arbitrary integer mu, write
 c=lambda*F+mu*Z, B=lambda*b. If Z*q=0, F*q>=b and |q_i|<=cap,
 then B<=c*q<=cap*sum(abs(c)). A strict reverse inequality is an exact
certificate using only integer arithmetic. This does NOT exclude alternate
source representatives, graphs, radices, or encodings at the same width.
"""
from pathlib import Path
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
from scripts.polish_streaming_fixed_leaf import atomic_json


def integer_obstruction(F,b,Z,weights,zero_weights,cap=2):
    F=np.asarray(F);b=np.asarray(b);Z=np.asarray(Z)
    weights=np.asarray(weights);zero_weights=np.asarray(zero_weights)
    if (F.ndim!=2 or Z.ndim!=2 or Z.shape[1]!=F.shape[1] or b.shape!=(len(F),) or
        weights.shape!=(len(F),) or zero_weights.shape!=(len(Z),) or
        type(cap) is not int or not 1<=cap<=4096 or
        np.any((F!=0)&(F!=1)) or np.any((Z!=0)&(Z!=1)) or np.any((b!=0)&(b!=1)) or
        np.any(weights<0) or not np.all(np.isfinite(weights)) or not np.all(np.isfinite(zero_weights)) or
        np.any(weights!=np.rint(weights)) or np.any(zero_weights!=np.rint(zero_weights)) or
        sum(abs(int(v)) for v in (*weights,*zero_weights))>=2**40):
        raise ValueError('finite exact binary rows, nonnegative integer inequalities and integer equalities required')
    c=weights.astype(np.int64)@F.astype(np.int64)+zero_weights.astype(np.int64)@Z.astype(np.int64)
    rhs=sum(int(v)*int(x) for v,x in zip(weights,b))
    norm=sum(abs(int(v)) for v in c)
    return dict(rhs=rhs,weighted_coefficient_l1=norm,coefficient_cap=cap,
        strict_integer_gap=rhs-cap*norm,weighted_coefficients=tuple(map(int,c)))


def run(checkpoint,output,seconds=25):
    import gurobipy as gp
    if not 1<=seconds<=40:raise ValueError('finite certificate-recovery deadline required')
    start=time.monotonic();saved=json.loads(checkpoint.read_text());kind=saved['graph_family']
    case=offset_geometry(2048,extra_coordinates='first');columns=support_columns(case,kind)
    if tuple(saved['seed_core_coefficients'])!=tuple(case['seed']) or tuple(saved['graph_columns'])!=columns:
        raise ValueError('same exact teacher chart and graph columns required')
    words=tuple(map(int,saved['master_words']))
    if len(words)>20000 or any(w<0 or w>=1<<case['width'] for w in words):raise ValueError('finite cut-word guard')
    _,F,b=rows(case,words);_,Z,_=rows(case,case['selected']);F=F[:,columns];Z=Z[:,columns]
    certificate=None;numeric=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('fixed_support_exact_dual_recovery',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.TimeLimit=seconds
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9;model.Params.Method=1
            q=model.addMVar(len(columns),lb=-gp.GRB.INFINITY);radius=model.addVar(lb=0)
            inequalities=model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,b.astype(float))
            equalities=model.addMConstr(Z.astype(float),q,gp.GRB.EQUAL,np.zeros(len(Z)))
            model.addConstr(q<=radius);model.addConstr(q>=-radius);model.setObjective(radius,gp.GRB.MINIMIZE)
            model.optimize();numeric=dict(status=int(model.Status),solutions=int(model.SolCount),
                radius=float(radius.X) if model.SolCount else None,runtime=float(model.Runtime))
            if model.Status==gp.GRB.OPTIMAL:
                dual=np.asarray(inequalities.Pi);dualZ=np.asarray(equalities.Pi)
                for denominator in range(1,257):
                    lambdas=np.rint(denominator*dual).astype(np.int64)
                    mus=np.rint(denominator*dualZ).astype(np.int64)
                    if np.any(lambdas<0):continue
                    proof=integer_obstruction(F,b,Z,lambdas,mus)
                    if proof['strict_integer_gap']>0:
                        certificate=dict(**proof,
                            inequality_word_weights=tuple((w,int(v)) for w,v in zip(words,lambdas) if v),
                            zero_word_weights=tuple((int(w),int(v)) for w,v in zip(case['selected'],mus) if v),
                            dual_rounding_scale_used_only_to_propose_integers=denominator)
                        # Replay only the sparse integer rows, recomputing labels.
                        iw,il=zip(*certificate['inequality_word_weights'])
                        zw,zm=zip(*certificate['zero_word_weights']) if certificate['zero_word_weights'] else ((),())
                        _,exactF,exactb=rows(case,iw);_,exactZ,_=rows(case,zw)
                        replay=integer_obstruction(exactF[:,columns],exactb,exactZ[:,columns],il,zm)
                        if replay!={k:certificate[k] for k in replay}:raise AssertionError('sparse exact dual replay differs')
                        break
    report=dict(format='cryptoqubo.fixed-teacher-supported-coefficient-obstruction.v1',modulus=2048,
        coefficient_cap=2,graph_family=kind,graph_columns=columns,teacher_zero_words=case['selected'],
        seed_core_coefficients=case['seed'],checkpoint=str(checkpoint),numeric_diagnostic=numeric,
        status='exact_restricted_obstruction_verified' if certificate else 'no_exact_obstruction_recovered',
        integer_certificate=certificate,seconds=time.monotonic()-start,
        exact_arithmetic_replay_passed=certificate is not None,
        all_radix_UNSAT_claimed=False,all_transversal_UNSAT_claimed=False,
        uniform_linear_recurrence_proved=False,public_catalog_mutated=False)
    atomic_json(output,report);print(dict(status=report['status'],graph=kind,numeric=numeric,
        integer_gap=certificate['strict_integer_gap'] if certificate else None,seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--checkpoint',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=25)
    a=p.parse_args();run(a.checkpoint,a.output,a.seconds)
