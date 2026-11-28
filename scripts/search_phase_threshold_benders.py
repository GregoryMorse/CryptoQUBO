"""SAT/LP phase discovery with EXACT threshold and quadratic theory cuts.

The SAT master chooses every affine phase over existing physical coordinates.
Each label chart first faces a tiny continuous linear-threshold oracle. Exact
integer Farkas dependencies learn clauses on only the conflicting labels.
Survivors face an unbounded conditional quadratic care-graph LP, not a full
cube. An integer care graph is globally repaired by the independently checked
parent penalty and exported with every COPY/offset port. No radix/global
infeasibility or uniform recurrence is inferred from a finite search.
"""
from pathlib import Path
import argparse
import json
import sys
import time
from threading import Timer
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.search_conditional_scalar_carry import set_classifier_truth
from scripts.synthesize_promoted_carry_relation_cell import audit_sparse_conditional_cell
from scripts.compile_conditional_promoted_carry import compile_record


def phase_cnf(X,carry):
    n=X.shape[1];nextvar=n+1;labels=[];clauses=[];cache={}
    def xor(a,b):
        nonlocal nextvar
        key=tuple(sorted((a,b)))
        if key in cache:return cache[key]
        t=nextvar;nextvar+=1;cache[key]=t
        clauses.extend(([-a,-b,-t],[a,b,-t],[a,-b,t],[-a,b,t]))
        return t
    for row,c in zip(X,carry):
        label=nextvar;nextvar+=1;labels.append(label)
        terms=[i+1 for i,v in enumerate(row) if v]
        if not terms:clauses.append([label if c else -label]);continue
        t=terms[0]
        for u in terms[1:]:t=xor(t,u)
        z=-label if c else label
        clauses.extend(([-t,z],[t,-z]))
    return clauses,tuple(labels),nextvar-1


def recover_threshold_obstruction(A,truth,ray):
    if not np.all(np.isfinite(ray)):return None
    support=np.flatnonzero(np.abs(ray)>0)
    signed=(1-2*np.asarray(truth,dtype=np.int64))[support,None]*np.asarray(A,dtype=np.int64)[support]
    values=np.abs(np.asarray(ray)[support])
    for scale in (*range(1,65),*(1<<j for j in range(7,21))):
        if np.max(values*scale,initial=0)>=2**38:continue
        w=np.rint(values*scale).astype(np.int64)
        if not np.any(w) or np.any(w<0) or sum(map(int,w))>=2**40 or np.any(w@signed):continue
        return dict(rows=tuple(int(i) for i,v in zip(support,w) if v),
            labels=tuple(int(truth[i]) for i,v in zip(support,w) if v),
            weights=tuple(int(v) for v in w if v),strict_integer_gap=int(w.sum()))
    # A ray can have a large or arbitrarily scaled denominator. Recover its
    # exact small-support integer kernel rather than round forever. No result
    # is accepted until positivity and the exact signed dependence both hold.
    if not 1<=len(support)<=64:return None
    import sympy as sp
    from fractions import Fraction
    from math import gcd,lcm
    M=sp.Matrix(signed.T.tolist());basis=M.nullspace()
    candidates=list(basis)
    if len(basis)>1:
        _,pivots=M.rref();free=[i for i in range(len(support)) if i not in pivots]
        for denominator in (10000,1000000):
            coefficients=[Fraction(float(values[i])).limit_denominator(denominator) for i in free]
            candidates.append(sum((sp.Rational(v.numerator,v.denominator)*b for v,b in zip(coefficients,basis)),sp.zeros(len(support),1)))
    for vector in candidates:
        multiple=lcm(*(int(v.q) for v in vector));w=[int(v*multiple) for v in vector]
        if all(v<=0 for v in w):w=[-v for v in w]
        if any(v<0 for v in w) or not any(w):continue
        divisor=gcd(*w);w=[v//divisor for v in w]
        if sum(w)>=2**40 or np.any(np.asarray(w,dtype=np.int64)@signed):continue
        return dict(rows=tuple(int(i) for i,v in zip(support,w) if v),
            labels=tuple(int(truth[i]) for i,v in zip(support,w) if v),
            weights=tuple(int(v) for v in w if v),strict_integer_gap=sum(w),
            exact_small_support_kernel_recovery=True)
    return None


def replay_threshold_obstruction(A,certificate):
    ii=certificate['rows'];truth=certificate['labels'];w=certificate['weights']
    if (not len(ii)==len(truth)==len(w) or not w or len(set(ii))!=len(ii) or sum(w)>=2**40 or any(type(v) is not int or v<=0 for v in w)
        or any(type(t) is not int or t not in (0,1) for t in truth)
        or any(type(i) is not int or not 0<=i<len(A) for i in ii)):
        raise ValueError('literal positive integer threshold dependence required')
    signed=(1-2*np.asarray(truth,dtype=np.int64))[:,None]*np.asarray(A,dtype=np.int64)[list(ii)]
    if np.any(np.asarray(w,dtype=np.int64)@signed) or sum(w)!=certificate['strict_integer_gap']:
        raise ValueError('exact threshold dependence failed')
    return True


def replay_quadratic_obstruction(X,proof):
    rows=tuple(proof['rows']);labels=tuple(proof['labels']);N=len(X);inputs=X.shape[1]
    if len(rows)!=len(labels) or len(set(rows))!=len(rows):raise ValueError('distinct complete label core required')
    truth={i:t for i,t in zip(rows,labels)}
    if any(type(i) is not int or not 0<=i<N or type(t) is not int or t not in (0,1) for i,t in truth.items()):
        raise ValueError('literal finite quadratic core labels required')
    iw=proof['inequality_rows'];zw=proof['zero_rows']
    if (not iw or any(type(i) is not int or not 0<=i<2*N or type(v) is not int or v<=0 for i,v in iw) or
        any(type(i) is not int or not 0<=i<N or type(v) is not int for i,v in zw) or
        sum(abs(v) for i,v in (*iw,*zw))>=2**40):raise ValueError('bounded exact Farkas integers required')
    if any(i%N not in truth for i,v in iw) or any(i not in truth for i,v in zw):
        raise ValueError('a required label is missing from the claimed core')
    words=np.asarray([sum(int(v)<<j for j,v in enumerate(row)) for row in X],dtype=np.uint64)
    iwords=[int(words[i%N])+((i//N)<<inputs) for i,v in iw]
    zwords=[int(words[i])+(truth[i]<<inputs) for i,v in zw]
    _,F=features(iwords,inputs+1);_,Z=features(zwords,inputs+1)
    vector=np.asarray([v for i,v in iw],dtype=np.int64)@F.astype(np.int64)
    if zw:vector+=np.asarray([v for i,v in zw],dtype=np.int64)@Z.astype(np.int64)
    rhs=sum(v*(truth[i%N] if i<N else 1-truth[i%N]) for i,v in iw)
    if np.any(vector) or rhs<=0 or rhs!=proof['strict_integer_gap']:raise ValueError('exact unbounded quadratic dependence failed')
    return True


def quadratic_care_oracle(env,X,truth,*,seconds=3):
    import gurobipy as gp
    inputs=X.shape[1];n=inputs+1;words=np.asarray([sum(int(v)<<i for i,v in enumerate(row)) for row in X],dtype=np.uint64)
    allwords=np.concatenate((words,words+(1<<inputs)));_,F=features(allwords,n)
    b=np.concatenate((truth,1-truth)).astype(np.int64)
    selected=words+(np.asarray(truth,dtype=np.uint64)<<inputs);_,Z=features(selected,n)
    with gp.Model('conditional_scalar_care_graph',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.6;model.Params.Method=1;model.Params.TimeLimit=seconds
        model.Params.FeasibilityTol=1e-9;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        ci=model.addConstr(F.astype(float)@q>=b.astype(float));cz=model.addConstr(Z.astype(float)@q==0)
        model.optimize()
        if model.SolCount:
            care=tuple((int(p),int(t)) for p,t in zip(words,truth))
            for candidate in common_denominator_candidates(q.X,Z,maximum=1000000,denominator_limit=1024):
                cell=audit_sparse_conditional_cell(inputs,1,candidate,care)
                if cell:return dict(status='integer_care_graph',integer_cell=cell,parity_by_live_pattern=care)
            return dict(status='numeric_care_graph_NOT_integer_certificate',numeric_coefficients=tuple(map(float,q.X)),parity_by_live_pattern=care)
        if model.Status!=gp.GRB.INFEASIBLE:return dict(status='quadratic_oracle_unresolved')
        lam=np.abs(ci.FarkasDual);mu=np.asarray(cz.FarkasDual)
        isup=np.flatnonzero(lam>1e-10);zsup=np.flatnonzero(np.abs(mu)>1e-10)
        Fi=F[isup].astype(np.int64);Zi=Z[zsup].astype(np.int64)
        for scale in (*range(1,65),*(1<<j for j in range(7,21))):
            if max(np.max(scale*lam[isup],initial=0),np.max(np.abs(scale*mu[zsup]),initial=0))>=2**38:continue
            l=np.rint(scale*lam[isup]).astype(np.int64);z=np.rint(scale*mu[zsup]).astype(np.int64)
            if np.any(l<0) or sum(abs(int(v)) for v in (*l,*z))>=2**40:continue
            rhs=int(l@b[isup])
            if rhs<=0:continue
            for sign in (-1,1):
                if np.any(l@Fi+sign*z@Zi):continue
                rows=tuple(sorted({int(i%len(X)) for i,v in zip(isup,l) if v}|{int(i) for i,v in zip(zsup,z) if v}))
                proof=dict(status='exact_conditional_quadratic_obstruction',rows=rows,
                    labels=tuple(int(truth[i]) for i in rows),
                    inequality_rows=tuple((int(i),int(v)) for i,v in zip(isup,l) if v),
                    zero_rows=tuple((int(i),int(sign*v)) for i,v in zip(zsup,z) if v),strict_integer_gap=rhs)
                replay_quadratic_obstruction(X,proof);return proof
    return dict(status='quadratic_infeasible_no_exact_certificate_recovered')


def run(source,output,*,seconds=90,maximum_iterations=3000,resume=None):
    import gurobipy as gp
    from pysat.solvers import Solver
    if not 1<=seconds<=150 or not 1<=maximum_iterations<=10000:raise ValueError('finite exact-cut search required')
    started=time.monotonic();snapshot=json.loads(source.read_text());base=audited_active_core(snapshot['source']);g=promoted_geometry(base)
    X=np.asarray([[w>>i&1 for i in range(len(g['columns']))] for w in g['words']],dtype=np.int8)
    carry=np.asarray([g['carry']>>j&1 for j in range(len(X))],dtype=np.int8)
    A=np.column_stack((X,np.ones(len(X),dtype=np.int8)))
    cnf,labels,nvars=phase_cnf(X,carry);deadline=time.monotonic()+seconds;cuts=[];numeric_points=[]
    if resume:
        prior=json.loads(resume.read_text())
        if prior['source']!=snapshot['source']:raise ValueError('resume source/chart changed')
        if prior['status'] not in ('deadline','iteration_limit','SAT_master_timeout','threshold_reject_without_exact_cut'):
            raise ValueError('only a terminal incomplete exact-cut search can resume')
        for proof in prior['cuts']:
            if proof['kind']=='threshold':replay_threshold_obstruction(A,proof)
            elif proof['kind']=='quadratic':replay_quadratic_obstruction(X,proof)
            else:raise ValueError('unknown exact-cut kind')
            clause=[-labels[i] if t else labels[i] for i,t in zip(proof['rows'],proof['labels'])]
            if clause!=proof['learned_clause']:raise ValueError('resumed clause differs from exact core')
            cnf.append(clause);cuts.append(proof)
    report=dict(format='cryptoqubo.exact-cut-phase-threshold-benders.v1',source=snapshot['source'],
        status='running',all_affine_phases_allowed=True,phase_variables=X.shape[1],
        source_rows=len(X),SAT_variables=nvars,initial_CNF_clauses=len(cnf),cuts=cuts,
        numeric_points=numeric_points,public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        resumed_from=str(resume) if resume else None,imported_exact_cuts=len(cuts))
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('necessary_full_parent_scalar_threshold',env=env) as model,Solver(name='g4',bootstrap_with=cnf,with_proof=True) as master:
            model.Params.Threads=1;model.Params.SoftMemLimit=.6;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
            v=model.addMVar(A.shape[1],lb=-gp.GRB.INFINITY);constraints=model.addConstr(A.astype(float)@v>=np.ones(len(X)))
            for iteration in range(maximum_iterations):
                if time.monotonic()>=deadline:report['status']='deadline';break
                timer=Timer(min(2,max(.01,deadline-time.monotonic())),master.interrupt);timer.daemon=True;timer.start()
                answer=master.solve_limited(expect_interrupt=True);timer.cancel();master.clear_interrupt()
                if answer is None:report['status']='SAT_master_timeout';break
                if not answer:
                    report.update(status='SAT_master_reported_UNSAT_exact_cuts_scope_only',SAT_proof_NOT_independently_checked=master.get_proof());break
                assignment=set(z for z in master.get_model() if z>0);truth=np.asarray([int(z in assignment) for z in labels],dtype=np.int8)
                phase=np.asarray([int(i+1 in assignment) for i in range(X.shape[1])],dtype=np.int8)
                if np.any((X@phase+carry)%2!=truth):raise ValueError('SAT phase-label encoding failed arithmetic replay')
                set_classifier_truth(constraints,truth);model.Params.TimeLimit=min(.5,max(.01,deadline-time.monotonic()));model.optimize()
                if model.Status==gp.GRB.INFEASIBLE:
                    proof=recover_threshold_obstruction(A,truth,constraints.FarkasDual)
                    if proof is None:
                        report.update(status='threshold_reject_without_exact_cut',
                            unrecovered_threshold_candidate=dict(phase=tuple(map(int,phase)),
                                truth=tuple(map(int,truth)),numeric_ray=tuple(map(float,constraints.FarkasDual))))
                        break
                    replay_threshold_obstruction(A,proof);proof['kind']='threshold'
                elif model.SolCount:
                    if np.min((1-2*truth)*(A@v.X))<1-1e-7:report['status']='numeric_threshold_inconsistent';break
                    point=quadratic_care_oracle(env,X,truth,seconds=min(3,max(.01,deadline-time.monotonic())))
                    if point['status']=='integer_care_graph':
                        record=dict(point,source=snapshot['source'],input_axes=tuple(range(X.shape[1])),outputs=1)
                        report.update(status='verified_constructed_scalar_lift',cell=record,compiled=compile_record(record));save();return report
                    if point['status']!='exact_conditional_quadratic_obstruction':
                        numeric_points.append(dict(phase=tuple(map(int,phase)),point=point))
                        report['status']='threshold_survivor_quadratic_or_integer_recovery_unresolved';break
                    proof=point;proof['kind']='quadratic'
                else:report['status']='threshold_oracle_unresolved';break
                clause=[-labels[i] if t else labels[i] for i,t in zip(proof['rows'],proof['labels'])]
                proof['learned_clause']=clause;cuts.append(proof);master.add_clause(clause)
                report['iterations']=iteration+1+report['imported_exact_cuts']
                if iteration%25==0:save()
            else:report['status']='iteration_limit'
    save();print({k:report.get(k) for k in ('status','iterations','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--maximum-iterations',type=int,default=3000);p.add_argument('--resume',type=Path)
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds,maximum_iterations=a.maximum_iterations,resume=a.resume)
