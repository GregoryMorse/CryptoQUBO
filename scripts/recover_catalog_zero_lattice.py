"""Conditioned integer coefficient recovery for audited DISJOINT prime leaves.

Unlike the high-orbit dyadic adapter,these are already the actual physical
L/R ports:the coefficient shift is ZERO. LP feasibility precedes the finite
integer cap. Full smooth-congruence saturation and LLL guide the MIP;every
positive is checked on the entire native cube and all semantic unit pairs.
No candidate is published by this script.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.recover_dyadic_zero_lattice import full_smooth_kernel,reduce_basis
from scripts.recondition_leaf_integer_lattice import babai_nearest_rows,babai_qr_rows
from scripts.polish_streaming_fixed_leaf import features,score,atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle,rows


def profile_case(profile):
    if (profile['format']!='cryptoqubo.catalog-zero-lattice-profile.v1'
            or profile['status']!='cached_integer_leaf_and_full_rational_zero_kernel_verified'
            or profile['auxiliary_bits']or profile['modulus']not in (43,47,53,59,61,67,71,73,79)):
        raise ValueError('explicit audited finite prime profile required')
    L,R=tuple(profile['left_basis']),tuple(profile['right_basis']);n=len(L)+len(R)
    if n!=profile['variables']or n>20:raise ValueError('profile dimensions changed')
    case=dict(modulus=profile['modulus'],width=n,left_offset=0,right_offset=0,
        left_weights=(*L,*([0]*len(R))),right_weights=(*([0]*len(L)),*R),selected=tuple(profile['selected_words']))
    return case,L,R


def verify_actual_units(case,q,audit):
    if (audit['status']!='verified'or not audit['integer_arithmetic']or audit['assignments']!=1<<case['width']
            or any(type(v)is not int for v in q)):
        raise ValueError('complete exact native cube required')
    m=case['modulus'];pairs=set()
    for word in audit['all_zero_words']:
        a,b=tuple((case[s+'_offset']+sum(v*(word>>i&1)for i,v in enumerate(case[s+'_weights'])))%m for s in ('left','right'))
        if a*b%m!=1:raise ValueError('invalid arithmetic zero')
        pairs.add((a,b))
    if pairs!={(a,pow(a,-1,m))for a in range(1,m)}:raise ValueError('new polynomial omits a unit pair')
    return pairs


def run(profile_path,relaxation,output,*,cap,seconds=100,improve_incumbent=False,polish_to_end=False):
    import sympy as sp
    import gurobipy as gp
    if not 10<=seconds<=150 or not 2<=cap<=4096:raise ValueError('finite prime coefficient recovery budget required')
    if polish_to_end and not improve_incumbent:raise ValueError('continued polishing requires a feasible incumbent start')
    started=time.monotonic();deadline=started+seconds;profile=json.loads(profile_path.read_text());prior=json.loads(relaxation.read_text())
    case,L,R=profile_case(profile);m=case['modulus'];old=tuple(profile['source_coefficients'])
    if (prior['modulus']!=m or tuple(prior['left_basis'])!=L or tuple(prior['right_basis'])!=R
            or tuple(prior['selected_words'])!=case['selected']or cap>=max(map(abs,old))):
        raise ValueError('matching feasible LP center and strict coefficient-improvement cap required')
    attempt=next((a for a in prior['attempts']if a.get('status')=='lp_feasible'and a.get('continuous_coefficients')),None)
    if attempt is None:raise ValueError('complete LP-feasible center must precede integer recovery')
    point=np.asarray(attempt['continuous_coefficients'],dtype=float);n=case['width'];checker=HalfCubeOracle(case)
    bad,source_audit=checker.scan(old,exact=True,deadline=deadline)
    if bad is None or bad:raise ValueError('fresh source audit failed or timed out')
    verify_actual_units(case,old,source_audit)
    _,Z=features(case['selected'],n);Z=Z.astype(np.int64);B,kernel=full_smooth_kernel(Z);B,lll=reduce_basis(B)
    report=dict(format='cryptoqubo.conditioned-prime-coefficient-recovery.v1',status='integer_kernel_prepared',
        modulus=m,k=1,case=case,left_basis=L,right_basis=R,variables=n,auxiliary_bits=0,
        profile_sha256=hashlib.sha256(profile_path.read_bytes()).hexdigest(),relaxation_sha256=hashlib.sha256(relaxation.read_bytes()).hexdigest(),
        profile_path=profile_path.as_posix(),source_catalog_sha256=profile['catalog_sha256'],cap=cap,
        coefficient_shift=[0]*len(old),already_actual_disjoint_ports=True,
        source_integer_audit=source_audit,full_integer_kernel_proof=kernel,LLL=lll,
        full_reduced_integer_basis=B.tolist(),babai_trials=[],trace=[],baseline_score=score(old),
        improve_known_incumbent=improve_incumbent,continue_after_first_verified_gain=polish_to_end,
        public_catalog_mutated=False,global_coefficient_optimality_NOT_claimed=True,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    def retain(candidate,audit):
        pairs=verify_actual_units(case,candidate,audit)
        minterms=tuple((w&((1<<len(L))-1),w>>len(L),0)for w in audit['all_zero_words'])
        entry=(len(L),len(R),L,R,(),minterms,list(candidate),[])
        report.update(status='verified_conditioned_prime_gain_REQUIRES_independent_replay',
            coefficients=candidate,integer_audit=audit,all_unit_pairs=len(pairs),actual_score=score(candidate),legacy_entry=entry)
    save();known=set(prior.get('known_constraint_words',()))|set(case['selected'])
    known.update(w^(1<<i)for w in case['selected']for i in range(n))
    if len(known)>60000:raise ValueError('bounded prime semantic cut pool exceeded')
    _,F,h=rows(case,sorted(known));F=F.astype(np.int64);h=h.astype(np.int64)
    basis=sp.Matrix(B.tolist());qr=babai_qr_rows(basis);best_hint=None;best_quality=None;winner=None
    scale_max=max(1.,min(1.4,(cap-.25)/max(map(abs,point))))
    for scale in np.linspace(1,scale_max,33):
        candidate,coordinates=babai_nearest_rows(basis,float(scale)*point,qr);q=np.asarray(candidate,dtype=np.int64)
        bound=max(map(abs,candidate));violations=int(np.count_nonzero(F@q<h));quality=(max(0,bound-cap),violations,bound)
        if best_quality is None or quality<best_quality:best_quality=quality;best_hint=coordinates
        report['babai_trials'].append(dict(scale=float(scale),maxQ=bound,sampled_violations=violations))
        if bound>cap or violations:continue
        bad,audit=checker.scan(candidate,exact=True,deadline=deadline)
        if bad is None:break
        if bad:known.update(bad);continue
        winner=(candidate,audit);break
    save()
    if winner is not None and polish_to_end:retain(*winner);save()
    if (winner is None or polish_to_end)and deadline-time.monotonic()>4:
        with gp.Env(empty=True)as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('full_integer_prime_zero_lattice',env=env)as model:
                model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.SoftMemLimit=1.2
                model.Params.MIPFocus=1;model.Params.Heuristics=.5
                if not improve_incumbent:model.Params.SolutionLimit=1
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                z=model.addMVar(len(B),vtype=gp.GRB.INTEGER,lb=-gp.GRB.INFINITY);q=B.T.astype(float)@z
                if improve_incumbent:
                    coordinates=sp.Matrix(B.T.tolist()).gauss_jordan_solve(sp.Matrix(old))[0]
                    if any(v.q!=1 for v in coordinates):raise ValueError('source is missing from full integer zero lattice')
                    source_coordinates=tuple(map(int,coordinates))
                    if tuple(map(int,np.asarray(source_coordinates,dtype=np.int64)@B))!=old:
                        raise ValueError('source lattice coordinates failed exact coefficient replay')
                    old_bound=max(map(abs,old));bound=model.addVar(vtype=gp.GRB.INTEGER,lb=1,ub=old_bound)
                    model.addConstr(q<=bound);model.addConstr(q>=-bound);bound.Start=old_bound
                    z.Start=np.asarray(source_coordinates,dtype=float);z.VarHintVal=np.asarray(best_hint,dtype=float)
                    model.setObjective(bound);model.Params.ImproveStartTime=5
                    if not polish_to_end:model.Params.BestObjStop=old_bound-.5
                    report.update(exact_source_integer_coordinates=source_coordinates,
                        source_is_a_feasible_MIP_start=True,model_coefficient_cap=old_bound)
                else:
                    model.addConstr(q<=cap);model.addConstr(q>=-cap)
                    z.Start=np.asarray(best_hint,dtype=float);z.VarHintVal=np.asarray(best_hint,dtype=float)
                    center=min(1.25,(cap-.5)/max(map(abs,point)))*point
                    distance=model.addMVar(len(old),lb=0);model.addConstr(distance>=q-center);model.addConstr(distance>=center-q)
                    model.setObjective(distance.sum())
                active=set()
                def add(words):
                    fresh=sorted(set(map(int,words))-active)
                    if not fresh:return 0
                    active.update(fresh);known.update(fresh);_,A,b=rows(case,fresh)
                    model.addConstr((A.astype(np.int64)@B.T).astype(float)@z>=b.astype(float));return len(fresh)
                add(known)
                for iteration in range(40):
                    if deadline-time.monotonic()<3:break
                    model.Params.TimeLimit=min(10,deadline-time.monotonic()-2);model.optimize()
                    row=dict(iteration=iteration,status=int(model.Status),solutions=int(model.SolCount),active_rows=len(active));report['trace'].append(row);save()
                    if not model.SolCount:
                        if model.Status==gp.GRB.INFEASIBLE:report['status']='solver_fixed_cap_negative_NO_external_certificate';break
                        continue
                    coordinates=np.rint(z.X).astype(np.int64)
                    if np.max(np.abs(coordinates),initial=0)>10**7:raise ValueError('finite lattice coordinate guard exceeded')
                    candidate=tuple(map(int,coordinates@B))
                    limit=max(map(abs,old))if improve_incumbent else cap
                    if np.any(Z@np.asarray(candidate))or max(map(abs,candidate))>limit:raise ValueError('integer candidate violated exact zero/cap constraints')
                    if improve_incumbent and max(map(abs,candidate))>=limit:
                        if model.Status==gp.GRB.OPTIMAL:break
                        continue
                    if winner is not None and score(candidate)>=score(winner[0]):
                        if model.Status==gp.GRB.OPTIMAL:break
                        continue
                    bad,audit=checker.scan(candidate,exact=True,deadline=deadline)
                    if bad is None:break
                    if bad:
                        if not add(bad):raise ValueError('prime lattice counterexample was not new')
                        continue
                    winner=(candidate,audit)
                    if not polish_to_end:break
                    retain(candidate,audit);save()
                    if model.Status==gp.GRB.OPTIMAL:break
    if winner is not None:
        retain(*winner)
    elif report['status']=='integer_kernel_prepared':report['status']='finite_prime_lattice_no_incumbent_NOT_infeasibility'
    report['known_constraint_words']=sorted(known);save()
    print(dict(modulus=m,status=report['status'],score=report.get('actual_score'),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('profile','relaxation','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--cap',type=int,required=True);p.add_argument('--seconds',type=float,default=100)
    p.add_argument('--improve-incumbent',action='store_true');p.add_argument('--polish-to-end',action='store_true');a=p.parse_args()
    run(a.profile,a.relaxation,a.output,cap=a.cap,seconds=a.seconds,improve_incumbent=a.improve_incumbent,polish_to_end=a.polish_to_end)
