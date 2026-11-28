"""Exact LP conflict learning for context-addressed residual encoders.

No coefficient cap in the feasibility oracle and no Sidon proxy. Equal
arithmetic residual fibres may share a representative, optionally conditioned
on a few controller bits. This is an explicit RESTRICTED encoder family;
neither its UNSAT nor a timeout excludes other encoders or radices.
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
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict,verify_farkas_conflict,verify_rup_proof
from scripts.search_reencoded_residual_radix import residual_geometry,portfolio,exact_small_candidate,shared_candidate
from scripts.search_routed_copy_inverse_leaf import geometry,HalfCubeOracle,wrap
from scripts.polish_streaming_fixed_leaf import common_denominator_candidates,atomic_json,score
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def encoder_cnf(groups,controller_bits=None,context_mask=0):
    """One exact choice per encoder address, reused across semantic groups."""
    if controller_bits is not None and (type(controller_bits) is not int or not 1<=controller_bits<=7 or
            type(context_mask) is not int or not 0<=context_mask<1<<controller_bits):
        raise ValueError('finite controller context required')
    variables={};rowvar={};classes={};clauses=[]
    for index,group in enumerate(groups):
        if not group or any(type(w) is not int or w<0 for w in group):raise ValueError('exact nonempty row groups required')
        if controller_bits is None:
            key=(index,);labels=tuple(group)
        else:
            prefixes={w&((1<<controller_bits)-1) for w in group}
            if len(prefixes)!=1:raise ValueError('one controller prefix per arithmetic group')
            labels=tuple(sorted(w>>controller_bits for w in group))
            key=(labels,next(iter(prefixes))&context_mask)
        if len(set(labels))!=len(group):raise ValueError('distinct state labels required')
        for word in group:
            if word in rowvar:raise ValueError('arithmetic groups must be disjoint')
            label=word if controller_bits is None else word>>controller_bits
            rowvar[word]=variables.setdefault((key,label),len(variables)+1)
        if key not in classes:
            literals=[rowvar[w] for w in group];classes[key]=tuple(literals)
            clauses.append(literals);clauses.extend([-a,-b] for a,b in combinations(literals,2))
    if len(variables)>4096:raise ValueError('bounded SAT encoder required')
    return rowvar,clauses,len(classes)


def integer_recovery(gp,env,F,bounds,zeroF,hint,deadline):
    for point in common_denominator_candidates(hint,zeroF,maximum=64,denominator_limit=256):
        if np.all(F.astype(np.int64)@np.asarray(point)>=bounds):return point,{'method':'exact_common_denominator'}
        if time.monotonic()>=deadline:return None,{'method':'deadline'}
    remaining=deadline-time.monotonic()
    if remaining<=0:return None,{'method':'deadline'}
    with gp.Model('integer_recovery_AFTER_unbounded_feasibility',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.TimeLimit=min(5.,remaining)
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1
        q=model.addMVar(F.shape[1],lb=-64,ub=64,vtype=gp.GRB.INTEGER)
        model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
        model.addMConstr(zeroF.astype(float),q,gp.GRB.EQUAL,np.zeros(len(zeroF)))
        distance=model.addMVar(F.shape[1],lb=0)
        model.addConstr(distance>=q-hint);model.addConstr(distance>=hint-q)
        model.setObjective(distance.sum(),gp.GRB.MINIMIZE);q.Start=np.clip(np.rint(hint),-64,64)
        model.optimize()
        point=tuple(map(int,np.rint(q.X))) if model.SolCount else None
        return point,dict(method='nearest_integer_after_LP',numeric_status=int(model.Status),
            solutions=int(model.SolCount),runtime=float(model.Runtime),recovery_cap=64,
            exact_UNSAT_proved=False)


def probe(F,bounds,groups,seconds=8,controller_bits=None,context_mask=0,preferred=None,maximum_lps=2000):
    import gurobipy as gp
    from pysat.solvers import Solver
    F=np.asarray(F);bounds=np.asarray(bounds)
    if (F.ndim!=2 or not 1<=F.shape[1]<=100 or len(F)>8192 or bounds.shape!=(len(F),) or
            np.any((F!=0)&(F!=1)) or np.any((bounds!=0)&(bounds!=1)) or not 0<seconds<=120 or
            not 1<=maximum_lps<=4000):raise ValueError('finite exact small-cube model required')
    groups=tuple(tuple(g) for g in groups)
    rowvar,base,nclasses=encoder_cnf(groups,controller_bits,context_mask)
    if any(w>=len(F) or bounds[w] for group in groups for w in group):raise ValueError('true arithmetic representatives required')
    preferred=tuple(preferred) if preferred is not None else tuple(min(g,key=lambda w:(w.bit_count(),w)) for g in groups)
    if len(preferred)!=len(groups) or any(w not in g for w,g in zip(preferred,groups)):raise ValueError('one warm witness per group')
    positive={rowvar[w] for w in preferred}
    if any(sum(rowvar[w] in positive for w in group)!=1 for group in groups):raise ValueError('warm encoder disagrees at a shared address')
    start=time.monotonic();deadline=start+seconds;learned=[];point=None;numeric=None;reason='deadline';lps=0;proof=[];rup=None;recovery=None
    with Solver(name='g4',bootstrap_with=base,with_proof=True) as master:
        master.set_phases([v if v in positive else -v for v in sorted(set(rowvar.values()))])
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('context_encoder_UNBOUNDED_feasibility',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=.75;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
                q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
                gap=model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
                selected=np.asarray(preferred,dtype=np.int64)
                eq=model.addMConstr(F[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                model.setObjective(0);model.update();eqvars=eq.tolist();qvars=q.tolist()
                while time.monotonic()<deadline and lps<maximum_lps:
                    if lps:
                        master.conf_budget(10000);state=master.solve_limited()
                        if state is None:continue
                        if state is False:
                            reason='SAT_UNSAT';proof=master.get_proof() or []
                            # Incremental add_clause can already establish a
                            # unit contradiction, without logging an empty
                            # clause. Propose it explicitly; the independent
                            # checker must STILL derive it by propagation.
                            if not proof or proof[-1].strip()!='0':proof.append('0')
                            if len(proof)<=20000 and sum(map(len,proof))<=2000000:
                                try:rup=verify_rup_proof(base+[r['learned_clause'] for r in learned],proof)
                                except ValueError as error:
                                    reason='SAT_UNSAT_without_independent_RUP'
                                    rup=dict(independent_RUP_replay=False,error=str(error))
                            else:reason='SAT_UNSAT_proof_guard_not_certified'
                            break
                        positives={v for v in master.get_model() if v>0}
                        chosen=[]
                        for group in groups:
                            choices=[w for w in group if rowvar[w] in positives]
                            if len(choices)!=1:raise AssertionError('encoder exact-one choice failed')
                            chosen.append(choices[0])
                        chosen=np.asarray(chosen,dtype=np.int64)
                        for i in np.flatnonzero(chosen!=selected):
                            old,new=F[selected[i]],F[chosen[i]]
                            for j in np.flatnonzero(old!=new):model.chgCoeff(eqvars[i],qvars[j],int(new[j]))
                        selected=chosen
                    remaining=deadline-time.monotonic()
                    if remaining<=0:break
                    model.Params.TimeLimit=min(1.,remaining);model.optimize();lps+=1
                    if model.Status==gp.GRB.INFEASIBLE:
                        conflict=recover_farkas_conflict(F,bounds,F,selected,gap.FarkasDual,eq.FarkasDual,
                            kernel_support_limit=100,kernel_feature_limit=100)
                        if conflict is None:reason='unrecovered_numeric_ray_NOT_pruned';break
                        conflict['learned_clause']=sorted({-rowvar[w] for w in conflict['zero_rows']})
                        master.add_clause(conflict['learned_clause']);learned.append(conflict)
                    elif model.SolCount:
                        hint=q.X.copy();numeric=dict(coefficients=list(map(float,hint)),selected_rows=list(map(int,selected)),integer_certificate=False)
                        # Feasibility is settled numerically before norm minimization.
                        radius=model.addVar(lb=0);model.addConstr(q<=radius);model.addConstr(q>=-radius)
                        model.setObjective(radius,gp.GRB.MINIMIZE)
                        if deadline-time.monotonic()>.05:
                            model.Params.TimeLimit=min(2.,deadline-time.monotonic());model.optimize()
                            if model.SolCount:hint=q.X.copy();numeric.update(coefficients=list(map(float,hint)),radius=float(radius.X))
                        point,recovery=integer_recovery(gp,env,F,bounds,F[selected],hint,deadline)
                        if point is not None and not exact_small_candidate(F,bounds,groups,point):raise AssertionError('integer cone replay failed')
                        reason='verified_integer_core' if point is not None else 'numeric_positive_without_integer_recovery'
                        break
                    else:reason='unresolved_numeric_LP_status';break
    negative=reason=='SAT_UNSAT' and bool(rup and rup['independent_RUP_replay'])
    return dict(status='verified_integer_core' if point is not None else 'exact_RESTRICTED_encoder_UNSAT' if negative else 'unresolved',
        stop_reason=reason,coefficients=point,numeric_positive=numeric,integer_recovery=recovery,
        controller_bits=controller_bits,context_mask=context_mask,encoder_addresses=nclasses,
        selector_variables=len(set(rowvar.values())),semantic_groups=len(groups),LPs=lps,
        coefficient_envelope_in_feasibility_oracle=None,exact_conflicts=learned,
        RUP_proof_lines=proof,RUP_replay=rup,restricted_infeasibility_proved=negative,
        global_infeasibility_proved=False,seconds=time.monotonic()-start)


def verify_probe(F,bounds,groups,report):
    rowvar,base,_=encoder_cnf(groups,report['controller_bits'],report['context_mask'])
    for conflict in report['exact_conflicts']:
        verify_farkas_conflict(F,bounds,F,conflict)
        if conflict['learned_clause']!=sorted({-rowvar[w] for w in conflict['zero_rows']}):raise ValueError('incorrect encoder conflict clause')
    if report['restricted_infeasibility_proved']:
        verify_rup_proof(base+[r['learned_clause'] for r in report['exact_conflicts']],report['RUP_proof_lines'])
    if report['coefficients'] is not None and not exact_small_candidate(F,bounds,groups,report['coefficients']):raise ValueError('bad core certificate')
    return dict(exact_conflicts_replayed=len(report['exact_conflicts']),integer_core_verified=report['coefficients'] is not None,
        restricted_negative_verified=report['restricted_infeasibility_proved'])


def source_control():
    old=geometry(1024);na=old['left_active']
    controllers=tuple(old['active_source_axes'].index(i) for i in old['right_source_axes'])
    tail=tuple(i for i in range(na) if i not in controllers);order=controllers+tail;k=len(controllers)
    digits=tuple(old['left_weights'][i]//64 for i in tail)
    case,F,b,groups=residual_geometry(old,digits)
    warm=tuple(sorted(sum(((w>>i)&1)<<j for j,i in enumerate(order)) for w in old['selected']))
    by_prefix={w&((1<<k)-1):w for w in warm};preferred=tuple(by_prefix[i] for i in range(1<<k))
    q=restrict_coefficients(old['seed'],tuple((order.index(i),0,1) if i<na else (i-na,0,1) for i in range(old['width'])),case['width'])
    if not exact_small_candidate(F,b,groups,q):raise AssertionError('positive source control lost exact arithmetic')
    return case,F,b,groups,preferred


def run(modulus,output,seconds=110):
    if modulus not in (1024,2048) or not 1<=seconds<=140:raise ValueError('finite research lane required')
    start=time.monotonic();deadline=start+seconds;old=geometry(modulus);stages=[];positive=None
    def checkpoint():
        report=positive or dict(format='cryptoqubo.context-residual-encoder-scan.v1',modulus=modulus,
            status='no_new_certificate',best_certificate=None)
        report.update(stages=stages,seconds=time.monotonic()-start,public_catalog_mutated=False,
            uniform_linear_recurrence_proved=False,global_minimality_proved=False,
            scope='Fixed controller kernel; dyadic residual radix plus one digit; residual-only or measured3-bit context encoder. Exact negatives restrict only that family.')
        atomic_json(output,report);return report
    checkpoint()
    for digits in portfolio(modulus//64):
        data=residual_geometry(old,digits)
        if data is None:continue
        case,F,b,groups=data
        for mask in (0,21 if modulus==1024 else 7):
            remaining=deadline-time.monotonic()
            if remaining<=1:break
            result=probe(F,b,groups,min(4. if mask==0 else 8.,remaining),case['controller_variables'],mask)
            result['independent_replay']=verify_probe(F,b,groups,result)
            stages.append(dict(state_digits=digits,probe=result));checkpoint()
            if result['coefficients'] is None:continue
            leaf=shared_candidate(case,tuple(result['coefficients']));routed=geometry(modulus,leaf)
            bad,audit=HalfCubeOracle(routed).scan(routed['seed'],exact=True,deadline=deadline)
            if bad is None:stages[-1]['wrapper_audit']='deadline';break
            if bad:raise AssertionError('integer COPY core composition failed')
            certificate=wrap(routed,routed['seed'],audit,offset_penalty='joint')
            positive=dict(format='cryptoqubo.routed-counted-COPY-inverse-leaf.v1',modulus=modulus,
                status='verified_context_residual_encoder',stop_reason='verified_integer_leaf',
                seed_source=leaf,seed_core_coefficients=routed['seed'],best_core_coefficients=routed['seed'],
                verified_zero_origin_gauge=routed['verified_zero_origin_gauge'],offset_penalty='joint',
                best_certificate=certificate,best_score=score(certificate['coefficients']),
                method='unbounded_exact_LP_context_addressed_residual_encoder',
                uniform_linear_recurrence_proved=False,global_minimality_proved=False)
            break
        if positive or time.monotonic()>=deadline:break
    report=checkpoint();print(dict(modulus=modulus,status=report['status'],probes=len(stages),best=report.get('best_score'),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,choices=(1024,2048),required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=110)
    a=p.parse_args();run(a.modulus,a.output,a.seconds)
