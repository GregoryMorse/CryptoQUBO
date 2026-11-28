"""Exact bounded-coefficient lower certificate for a reviewed prime teacher.

Actual disjoint operand ports have ZERO coefficient shift. A real LP only
proposes dual weights;the saved lower bound is replayed with integer rows.
The result fixes this zero teacher,not all transversals or radix pairs.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.recover_catalog_zero_lattice import profile_case
from scripts.search_routed_copy_inverse_leaf import rows
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.certify_counted_core_coefficient_bound import recover_shifted_dual,shifted_obstruction


def replay(report,profile,actual_profile_sha256):
    case,_,_=profile_case(profile);certificate=report['integer_certificate'];n=case['width']
    if actual_profile_sha256!=report['profile_sha256']:raise ValueError('different prime zero-chart profile')
    iw,lam=zip(*certificate['inequality_word_weights'])
    zw,mu=zip(*certificate['zero_word_weights'])if certificate['zero_word_weights']else((),())
    if (not set(zw)<=set(case['selected'])or any(type(w)is not int or not 0<=w<1<<n for w in(*iw,*zw))):
        raise ValueError('unproved zero or inequality outside the actual prime cube')
    _,F,b=rows(case,iw);_,Z,_=rows(case,zw)
    exact=shifted_obstruction(F,b,Z,lam,mu,(0,)*(n*(n+1)//2+1),report['excluded_cap'])
    recorded={k:certificate[k]for k in exact}
    if exact['strict_integer_gap']<=0 or json.loads(json.dumps(exact))!=json.loads(json.dumps(recorded)):
        raise ValueError('exact prime coefficient bound failed integer replay')
    return dict(status='exact_fixed_prime_zero_chart_coefficient_floor_verified',
        integer_maxQ_lower_bound=report['excluded_cap']+1,strict_integer_gap=exact['strict_integer_gap'],
        actual_disjoint_ports_no_COPY_or_offset_shift=True,
        other_zero_representatives_radices_or_global_optima_NOT_excluded=True)


def run(profile_path,relaxation,output,*,cap=45,seconds=30):
    import gurobipy as gp
    if not 1<=cap<=4096 or not 1<=seconds<=60:raise ValueError('finite prime dual-recovery budget required')
    started=time.monotonic();profile=json.loads(profile_path.read_text());prior=json.loads(relaxation.read_text())
    case,L,R=profile_case(profile);n=case['width']
    if (prior['modulus']!=case['modulus'] or tuple(prior['selected_words'])!=case['selected']
            or tuple(prior['left_basis'])!=L or tuple(prior['right_basis'])!=R):
        raise ValueError('source-bound reviewed finite prime zero chart required')
    words=sorted(set(prior.get('known_constraint_words',()))|set(case['selected']))
    if not words or len(words)>50000 or any(type(w)is not int or not 0<=w<1<<n for w in words):raise ValueError('bounded actual semantic row pool required')
    _,F,b=rows(case,words);_,Z,zb=rows(case,case['selected'])
    if np.any(zb):raise ValueError('arithmetically invalid required teacher zero')
    report=dict(format='cryptoqubo.fixed-prime-zero-chart-coefficient-floor.v1',status='no_exact_bound_yet',
        profile_sha256=hashlib.sha256(profile_path.read_bytes()).hexdigest(),modulus=case['modulus'],excluded_cap=cap,
        scope='Required selected zero chart on these actual disjoint radices only',
        integer_certificate=None,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('actual_prime_ports_zero_shift_dual',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.Method=1
            model.Params.SoftMemLimit=.6;model.Params.TimeLimit=seconds
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9
            q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY);radius=model.addVar(lb=0)
            inequalities=model.addConstr(F.astype(float)@q>=b.astype(float));equal=model.addConstr(Z.astype(float)@q==0)
            model.addConstr(q<=radius);model.addConstr(q>=-radius);model.setObjective(radius);model.optimize()
            report['solver_status']=int(model.Status)
            if model.Status==gp.GRB.OPTIMAL:
                report['numeric_radius']=float(radius.X)
                lam=np.asarray(inequalities.Pi);mu=np.asarray(equal.Pi)
                # A dual vertex uses a small support. Zero-weight rows need
                # not be rebuilt hundreds of times during integer recovery.
                # Thresholding only proposes a certificate;exact replay is
                # still mandatory and cannot infer anything from failure.
                li=np.flatnonzero(np.abs(lam)>1e-10);zi=np.flatnonzero(np.abs(mu)>1e-10)
                recovered=recover_shifted_dual(F[li],b[li],Z[zi],lam[li],mu[zi],(0,)*F.shape[1],cap)
                if recovered:
                    proof,l,z,scale=recovered;report['integer_certificate']=dict(proof,
                        inequality_word_weights=[(words[int(i)],int(v))for i,v in zip(li,l)if v],
                        zero_word_weights=[(case['selected'][int(i)],int(v))for i,v in zip(zi,z)if v],
                        numeric_dual_scale_only_proposes_integers=scale)
                    report['independent_replay']=replay(report,profile,report['profile_sha256'])
                    report['status']='exact_fixed_prime_zero_chart_coefficient_floor_verified'
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print({k:report.get(k)for k in('status','numeric_radius','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('profile','relaxation','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--cap',type=int,default=45);p.add_argument('--seconds',type=float,default=30)
    a=p.parse_args();run(a.profile,a.relaxation,a.output,cap=a.cap,seconds=a.seconds)
