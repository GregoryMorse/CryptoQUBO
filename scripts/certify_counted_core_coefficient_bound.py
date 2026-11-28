"""Exact integer weighted-row lower bound for a fixed chart/COPY split.

For q+s bounded by B and Zq=0,Fq>=b, any integer lambda>=0 and
integer mu give c=lambda F+mu Z and lambda b+c*s<=B*||c||_1.
A strict reversed inequality is an integer certificate, not a numerical
LP bound. The scope fixes the old zero chart and canonical COPY split;
it does not exclude another transversal, radix, graph or construction.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_promoted_carry_core import load_source,copy_objective_shift
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows
from scripts.certify_supported_offset_obstruction import integer_obstruction


def shifted_obstruction(F,b,Z,weights,zero_weights,shift,cap):
    proof=integer_obstruction(F,b,Z,weights,zero_weights,cap=cap)
    if len(shift)!=F.shape[1] or any(type(v) is not int or abs(v)>16 for v in shift):
        raise ValueError('finite explicit integer coefficient shift required')
    correction=sum(v*s for v,s in zip(proof['weighted_coefficients'],shift))
    return dict(proof,coefficient_shift=tuple(shift),shift_dot_weighted_coefficients=correction,
        shifted_rhs=proof['rhs']+correction,
        strict_integer_gap=proof['rhs']+correction-cap*proof['weighted_coefficient_l1'])


def recover_shifted_dual(F,b,Z,lam,mu,shift,cap):
    """Rounding only proposes integers; the exact strict inequality decides.

    Degenerate dual vertices can have many cancelling small coefficients.
    Scales<=256 need not recover a witness even with a large real gap.
    A finite dyadic tail controls aggregate rounding error without huge
    per-coordinate rational least-common-multiples.
    """
    for scale in (*range(1,257),*(1<<j for j in range(9,25))):
        l=np.rint(scale*np.asarray(lam)).astype(np.int64)
        z=np.rint(scale*np.asarray(mu)).astype(np.int64)
        if np.any(l<0) or sum(abs(int(v)) for v in (*l,*z))>=2**40:continue
        proof=shifted_obstruction(F,b,Z,l,z,shift,cap)
        if proof['strict_integer_gap']>0:return proof,l,z,scale
    return None


def replay(report):
    case,source=load_source(json.loads(Path(report['source_report']).read_text()))
    cert=report['integer_certificate'];iw,lam=zip(*cert['inequality_word_weights'])
    zw,mu=zip(*cert['zero_word_weights']) if cert['zero_word_weights'] else ((),())
    if not set(zw)<=set(case['selected']):raise ValueError('unproved required zero in lower certificate')
    if any(type(w) is not int or not 0<=w<1<<case['width'] for w in (*iw,*zw)):
        raise ValueError('certificate row outside finite cube')
    _,F,b=rows(case,iw);_,Z,_=rows(case,zw)
    exact=shifted_obstruction(F,b,Z,lam,mu,tuple(map(int,copy_objective_shift(case))),report['excluded_cap'])
    recorded={k:cert[k] for k in exact}
    if json.loads(json.dumps(exact))!=json.loads(json.dumps(recorded)) or exact['strict_integer_gap']<=0:
        raise ValueError('exact integer coefficient lower-bound replay failed')
    return dict(status='exact_fixed_chart_shifted_coefficient_bound_verified',
        excluded_cap=report['excluded_cap'],strict_integer_gap=exact['strict_integer_gap'],
        integer_maxQ_lower_bound=report['excluded_cap']+1,
        global_or_other_radix_lower_bound_claimed=False)


def run(source_report,output,*,cap=3,seconds=45):
    import gurobipy as gp
    if not 1<=cap<=64 or not 1<=seconds<=60:raise ValueError('bounded coefficient certificate recovery required')
    started=time.monotonic();case,_=load_source(json.loads(source_report.read_text()))
    oracle=HalfCubeOracle(case,batch=16);shift=tuple(map(int,copy_objective_shift(case)));deadline=time.monotonic()+seconds
    _,Z=features(case['selected'],case['width']);known=set(case['selected'])
    initial={w^(1<<i) for w in case['selected'] for i in range(case['width'])}-known
    report=dict(format='cryptoqubo.counted-core-shifted-coefficient-bound.v1',source_report=source_report.as_posix(),
        excluded_cap=cap,integer_certificate=None,trace=[],public_catalog_mutated=False,
        scope='Required old zero chart and canonical COPY/offset coefficient distribution only. Not all radices or all representations.',
        status='no_exact_bound_yet')
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('shifted_core_radius_exact_dual_proposal',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9
            q=model.addMVar(len(shift),lb=-gp.GRB.INFINITY);radius=model.addVar(lb=0)
            equal=model.addConstr(Z.astype(float)@q==0)
            model.addConstr(q+np.asarray(shift)<=radius);model.addConstr(q+np.asarray(shift)>=-radius)
            model.setObjective(radius);inequalities=[];all_words=[]
            def add(words):
                fresh=sorted(set(map(int,words))-set(all_words))
                if not fresh:return False
                _,F,b=rows(case,fresh);constraint=model.addConstr(F.astype(float)@q>=b.astype(float))
                inequalities.append((constraint,len(fresh)));all_words.extend(fresh);return True
            add(initial)
            for iteration in range(50):
                remaining=deadline-time.monotonic()
                if remaining<=.1:break
                model.Params.TimeLimit=min(5,remaining);model.optimize()
                if model.Status!=gp.GRB.OPTIMAL:break
                trace=dict(iteration=iteration,numeric_radius=float(radius.X),rows=len(all_words));report['trace'].append(trace)
                if radius.X>cap+1e-7:
                    lam=np.concatenate([np.asarray(c.Pi).reshape(-1) for c,_ in inequalities]);mu=np.asarray(equal.Pi).reshape(-1)
                    _,F,b=rows(case,all_words)
                    recovered=recover_shifted_dual(F,b,Z,lam,mu,shift,cap)
                    if recovered:
                        proof,l,z,scale=recovered
                        report['integer_certificate']=dict(proof,
                            inequality_word_weights=tuple((w,int(v)) for w,v in zip(all_words,l) if v),
                            zero_word_weights=tuple((int(w),int(v)) for w,v in zip(case['selected'],z) if v),
                            numeric_dual_scale_used_only_to_propose_integers=scale)
                        report['independent_integer_replay']=replay(report)
                        report['status']='exact_fixed_chart_coefficient_bound_verified'
                    if report['integer_certificate']:break
                bad,audit=oracle.scan(q.X,deadline=deadline)
                trace['oracle_status']=audit['status']
                if bad is None or not bad or not add(bad):break
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print(dict(status=report['status'],bound=report.get('independent_integer_replay'),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path)
    p.add_argument('--output',type=Path);p.add_argument('--cap',type=int,default=3);p.add_argument('--seconds',type=float,default=45)
    p.add_argument('--replay',type=Path)
    a=p.parse_args()
    if a.replay:print(replay(json.loads(a.replay.read_text())))
    elif a.source_report and a.output:run(a.source_report,a.output,cap=a.cap,seconds=a.seconds)
    else:p.error('source/output or replay required')
