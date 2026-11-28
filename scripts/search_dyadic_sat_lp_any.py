"""Exact conflict learning for ANY zero representatives at a fixed affine phase.

The SAT master selects one valid semantic row per unit group. The unbounded
real LP asks for a quadratic separator with these rows at zero. A failed LP
learns ONLY a checked integer Farkas conflict: nonnegative gap multipliers,
signed zero-equality multipliers, coefficient sum0 and strict RHS>0.
No Sidon requirement, coefficient envelope, pinned old chart, or MIP Big-M.
An UNSAT claim additionally needs an independently checked RUP proof. A
positive point needs integer recovery, domain repair and a FULL child audit.
Scope: fixed decoders/phase, retained lower domain, controller-free energy.
"""
from __future__ import annotations
import argparse
from collections import defaultdict,deque
from fractions import Fraction
from functools import reduce
import hashlib
import itertools
import json
from math import gcd,lcm
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_dyadic_repeated_input_lift import make_case,required,accept
from scripts.refine_dyadic_partial_zero_faces import validate_seed
from scripts.search_dyadic_weighted_any_faces import valid_groups
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf


def coefficient_cone(case,phase):
    g=case['g'];rhs=required(case,phase)
    invalid=case['case']['reduced']['invalid_matrix']
    matrix=np.vstack((g['matrix'],invalid)).astype(np.int64)
    bounds=np.concatenate((rhs,np.ones(len(invalid),dtype=np.int8))).astype(np.int64)
    groups=valid_groups(case,rhs)
    if groups is None:raise ValueError('fixed phase has an arithmetically missing unit')
    return matrix,bounds,groups


def verify_farkas_conflict(matrix,bounds,semantic,proof,*,maximum_bigint_features=128):
    if type(maximum_bigint_features)is not int or not 1<=maximum_bigint_features<=256:
        raise ValueError('bounded exact big-integer feature budget required')
    gap_rows=proof['gap_rows'];weights=proof['gap_weights']
    zeros=proof['zero_rows'];multipliers=proof['zero_weights']
    for rows,values,limit,name in ((gap_rows,weights,len(matrix),'gap'),(zeros,multipliers,len(semantic),'zero')):
        if not rows or len(rows)!=len(values) or len(set(rows))!=len(rows):
            raise ValueError('nonempty distinct '+name+' rows required')
        if any(type(i) is not int or not 0<=i<limit for i in rows):raise ValueError(name+' row out of range')
        if any(type(w) is not int or w==0 for w in values):raise ValueError('nonzero integer multipliers required')
    if any(w<=0 for w in weights):raise ValueError('positive gap multipliers required')
    if any(bounds[i]!=0 for i in zeros):raise ValueError('zero equality must be a decoded-valid semantic row')
    gap_features=np.asarray(matrix[gap_rows]);zero_features=np.asarray(semantic[zeros])
    if gap_features.dtype.kind not in 'biu' or zero_features.dtype.kind not in 'biu':
        raise ValueError('integer quadratic features required for exact audit')
    magnitude=sum(map(abs,weights))+sum(map(abs,multipliers))
    feature_bound=max(abs(int(gap_features.min(initial=0))),abs(int(gap_features.max(initial=0))),
                      abs(int(zero_features.min(initial=0))),abs(int(zero_features.max(initial=0))))
    # Bound the entire signed sum, not each multiply separately. The previous
    # fixed2**55 multiplier cutoff rejected valid52-bit rays on Boolean0/1
    # features, while not actually guarding arbitrarily weighted features.
    if magnitude*max(1,feature_bound)<2**62:
        total=(gap_features.astype(np.int64).T @ np.asarray(weights,dtype=np.int64)+
               zero_features.astype(np.int64).T @ np.asarray(multipliers,dtype=np.int64))
        if np.any(total):raise ValueError('Farkas coefficient sum is not exactly zero')
    else:
        # A bounded exact fallback is preferable to losing a valid basic ray.
        # No int64 cast/rounding is performed on its multipliers or products.
        if (len(weights)+len(multipliers)>256 or semantic.shape[1]>maximum_bigint_features or
            max(abs(w).bit_length() for w in weights+multipliers)>1024):
            raise ValueError('bounded big-integer certificate audit exceeded')
        for column in range(semantic.shape[1]):
            total=sum(w*int(v) for w,v in zip(weights,gap_features[:,column]))
            total+=sum(w*int(v) for w,v in zip(multipliers,zero_features[:,column]))
            if total:raise ValueError('Farkas coefficient sum is not exactly zero')
    contradiction=sum(w*int(bounds[i]) for i,w in zip(gap_rows,weights))
    if contradiction<=0:raise ValueError('no strict integer RHS contradiction')
    return contradiction


def recover_farkas_conflict(matrix,bounds,semantic,selected,gap_dual,zero_dual,*,kernel_support_limit=80,kernel_feature_limit=100):
    # Gurobi uses lambda<=0 on >= inequalities. Negate its ENTIRE ray,
    # including equality multipliers; equality signs must not be discarded.
    values=-np.concatenate((np.asarray(gap_dual,dtype=float),np.asarray(zero_dual,dtype=float)))
    scale=float(np.max(np.abs(values),initial=0))
    if not np.isfinite(scale) or scale<=0:return None
    positions=np.flatnonzero(np.abs(values)>scale*1e-9)
    # A solver ray often already has a simple rational scale (including a
    # unit multiplier). Dividing by its largest, nonintegral entry can turn a
    # denominator of 582 into 167476. Try that original scale first, then
    # bounded alternative scales. EVERY candidate still needs an exact audit;
    # neither rational approximation nor numerical INFEASIBLE learns a clause.
    normalizers=list(dict.fromkeys((1.,scale,float(np.min(np.abs(values[positions]))))))
    for normalizer in normalizers:
        for bound in (64,256,4096,65536,1000000):
            fractions=[Fraction(float(values[i]/normalizer)).limit_denominator(bound) for i in positions]
            denominator=1
            for fraction in fractions:
                denominator=lcm(denominator,fraction.denominator)
                if denominator>2**48:break
            if denominator>2**48:continue
            integer=[int(f*denominator) for f in fractions]
            divisor=reduce(gcd,map(abs,integer))
            if not divisor:continue
            integer=[v//divisor for v in integer]
            gaps=[];weights=[];zeros=[];multipliers=[]
            for i,value in zip(positions,integer):
                if not value:continue
                if i<len(matrix):gaps.append(int(i));weights.append(value)
                else:zeros.append(int(selected[i-len(matrix)]));multipliers.append(value)
            proof=dict(gap_rows=gaps,gap_weights=weights,zero_rows=zeros,zero_weights=multipliers)
            try:proof['strict_integer_contradiction']=verify_farkas_conflict(matrix,bounds,semantic,proof,
                maximum_bigint_features=max(128,kernel_feature_limit))
            except ValueError:continue
            proof['recovery_method']='rational_reconstruction_exact_check'
            return proof
    return recover_support_kernel_conflict(matrix,bounds,semantic,selected,positions,
        maximum_support=kernel_support_limit,maximum_features=kernel_feature_limit)


def recover_support_kernel_conflict(matrix,bounds,semantic,selected,positions,*,maximum_support=80,maximum_features=100):
    """Recover a basic ray exactly from its small numerical support.

    The support is only a candidate, NOT a certificate. A one-dimensional
    integer kernel determines its primitive multipliers without guessing a
    common denominator. Nonunique/oversized kernels fail closed. The original
    signed Farkas audit still decides whether this is a valid conflict.
    """
    # Defaults remain80/100. The promised-domain19-coordinate cell explicitly
    # opts into191features; at most128support columns are still permitted.
    if not 1<=maximum_support<=128 or not 1<=maximum_features<=256:
        raise ValueError('bounded exact-kernel experiment required')
    if not 1<=len(positions)<=maximum_support or matrix.shape[1]>maximum_features:return None
    from sympy import Matrix
    from sympy.polys.matrices import DomainMatrix
    columns=np.vstack([matrix[i] if i<len(matrix) else semantic[selected[i-len(matrix)]]
                       for i in positions]).T
    kernel=DomainMatrix.from_Matrix(Matrix(columns.tolist())).nullspace().to_Matrix()
    if kernel.rows!=1:return None
    integer=list(map(int,list(kernel.row(0))))
    divisor=reduce(gcd,map(abs,integer))
    if not divisor:return None
    integer=[v//divisor for v in integer]
    if next((v for i,v in zip(positions,integer) if i<len(matrix) and v),0)<0:
        integer=[-v for v in integer]
    gaps=[];weights=[];zeros=[];multipliers=[]
    for i,value in zip(positions,integer):
        if not value:continue
        if i<len(matrix):gaps.append(int(i));weights.append(value)
        else:zeros.append(int(selected[i-len(matrix)]));multipliers.append(value)
    proof=dict(gap_rows=gaps,gap_weights=weights,zero_rows=zeros,zero_weights=multipliers,
               recovery_method='exact_integer_support_kernel')
    try:proof['strict_integer_contradiction']=verify_farkas_conflict(matrix,bounds,semantic,proof,
        maximum_bigint_features=max(128,maximum_features))
    except ValueError:return None
    return proof


def selection_cnf(groups):
    rows=sorted(set(int(r) for group in groups for r in group))
    variables={row:i+1 for i,row in enumerate(rows)};clauses=[]
    for group in groups:
        literals=[variables[int(row)] for row in group]
        clauses.append(literals)
        clauses.extend([-a,-b] for a,b in itertools.combinations(literals,2))
    return variables,clauses


class RUPChecker:
    """Independent unit-propagation checker; RAT-only steps fail closed.

    Deletions are safely ignored: retaining already verified consequences
    only strengthens propagation, without adding any unjustified axiom.
    """
    def __init__(self,clauses):
        self.clauses=[];self.occurrences=defaultdict(list);self.units=[];self.empty=False
        for clause in clauses:self.add(clause)

    def add(self,clause):
        clause=tuple(dict.fromkeys(clause))
        if any(type(v) is not int or v==0 or abs(v)>4096 for v in clause):raise ValueError('invalid RUP literal')
        index=len(self.clauses);self.clauses.append(clause)
        if not clause:self.empty=True
        if len(clause)==1:self.units.append(clause[0])
        for lit in clause:self.occurrences[lit].append(index)

    def propagates_conflict(self,assumptions):
        if self.empty:return True
        assignments={};queue=deque()
        def assign(lit):
            key=abs(lit);value=lit>0
            if key in assignments:return assignments[key]==value
            assignments[key]=value;queue.append(lit);return True
        for lit in (*assumptions,*self.units):
            if not assign(lit):return True
        while queue:
            literal=queue.popleft()
            for index in self.occurrences[-literal]:
                waiting=[];satisfied=False
                for lit in self.clauses[index]:
                    value=assignments.get(abs(lit))
                    if value is None:waiting.append(lit)
                    elif value==(lit>0):satisfied=True;break
                if satisfied:continue
                if not waiting:return True
                if len(waiting)==1 and not assign(waiting[0]):return True
        return False


def verify_rup_proof(clauses,lines):
    checker=RUPChecker(clauses);steps=0;empty_derived=False
    for line in lines:
        tokens=line.strip().split()
        if not tokens or tokens[0]=='c':continue
        if tokens[0]=='d':continue
        try:values=list(map(int,tokens))
        except ValueError:raise ValueError('noninteger RUP proof step')
        if not values or values[-1]!=0 or 0 in values[:-1]:raise ValueError('terminated clause required')
        clause=values[:-1]
        if any(abs(v)>4096 for v in clause):raise ValueError('proof exceeds finite variable bound')
        if not checker.propagates_conflict([-v for v in clause]):raise ValueError('proof step is not RUP')
        checker.add(clause);steps+=1
        if not clause:empty_derived=True
    if not empty_derived:raise ValueError('no independently derived empty clause')
    return dict(independent_RUP_replay=True,proof_addition_steps=steps)


def run(parent,source,output,d=1,seconds=80,maximum_lps=4000,control=False):
    import gurobipy as gp
    from pysat.solvers import Solver
    if not 1<=seconds<=120 or not 1<=maximum_lps<=10000:raise ValueError('finite resource/deadline bound required')
    started=time.monotonic();deadline=started+seconds
    case=make_case(parent,d,control);g=case['g']
    _,phase,_,_,preferred,_=validate_seed(case,source)
    matrix,bounds,groups=coefficient_cone(case,phase);semantic=g['matrix']
    variables,base_clauses=selection_cnf(groups)
    learned=[];proof_lines=[];proof_replay=None;best=None;reason='deadline';iterations=0;unrecovered_ray=None
    counts={};sat_seconds=lp_seconds=proof_seconds=0.;limited_calls=0
    with Solver(name='g4',bootstrap_with=base_clauses,with_proof=True) as master:
        preferred_set=set(map(int,preferred))
        master.set_phases([var if row in preferred_set else -var for row,var in variables.items()])
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('ANY_separator_unbounded_LP_oracle',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
                q=model.addMVar(semantic.shape[1],lb=-gp.GRB.INFINITY)
                gap=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
                selected=np.asarray([group[0] for group in groups],dtype=np.int64)
                equalities=model.addMConstr(semantic[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                model.setObjective(0);model.update()
                eq_scalars=equalities.tolist();q_scalars=q.tolist()
                while time.monotonic()<deadline and iterations<maximum_lps:
                    before=time.monotonic();master.conf_budget(10000)
                    state=master.solve_limited();sat_seconds+=time.monotonic()-before;limited_calls+=1
                    if state is None:continue  # same live solver state; NOT an UNSAT decision
                    if state is False:
                        reason='SAT_solver_UNSAT';proof_lines=master.get_proof() or []
                        before=time.monotonic()
                        try:proof_replay=verify_rup_proof(base_clauses+[p['learned_clause'] for p in learned],proof_lines)
                        except ValueError as error:proof_replay=dict(independent_RUP_replay=False,error=str(error))
                        proof_seconds+=time.monotonic()-before;break
                    positives=set(v for v in master.get_model() if v>0)
                    chosen=[]
                    for group in groups:
                        rows=[int(row) for row in group if variables[int(row)] in positives]
                        if len(rows)!=1:raise AssertionError('SAT master violated exact-one unit selection')
                        chosen.append(rows[0])
                    chosen=np.asarray(chosen,dtype=np.int64)
                    for i in np.flatnonzero(chosen!=selected):
                        old,new=semantic[selected[i]],semantic[chosen[i]]
                        for j in np.flatnonzero(old!=new):model.chgCoeff(eq_scalars[i],q_scalars[j],float(new[j]))
                    selected=chosen
                    if deadline-time.monotonic()<=.05:reason='deadline';break
                    model.Params.TimeLimit=min(1,deadline-time.monotonic())
                    before=time.monotonic();model.optimize();lp_seconds+=time.monotonic()-before;iterations+=1
                    key=str(int(model.Status));counts[key]=counts.get(key,0)+1
                    if model.Status==gp.GRB.INFEASIBLE:
                        before=time.monotonic()
                        conflict=recover_farkas_conflict(matrix,bounds,semantic,selected,gap.FarkasDual,equalities.FarkasDual)
                        proof_seconds+=time.monotonic()-before
                        if conflict is None:
                            unrecovered_ray=dict(gap_dual=list(map(float,gap.FarkasDual)),
                                zero_dual=list(map(float,equalities.FarkasDual)),selected_rows=list(map(int,selected)))
                            reason='numeric_infeasibility_without_exact_ray';break
                        conflict['learned_clause']=[-variables[row] for row in conflict['zero_rows']]
                        conflict['iteration']=iterations
                        master.add_clause(conflict['learned_clause']);learned.append(conflict)
                        if iterations%250==0:
                            print(dict(LPs=iterations,exact_conflicts=len(learned),SAT_seconds=sat_seconds,
                                LP_seconds=lp_seconds,certificate_seconds=proof_seconds),flush=True)
                    elif model.SolCount:
                        best=accept(case,phase,q.X,selected)
                        reason='verified_integer_leaf' if best else 'numeric_positive_without_integer_reconstruction'
                        break
                    else:reason='unresolved_LP_status';break
                else:reason='LP_limit' if iterations>=maximum_lps else 'deadline'
    exact_negative=reason=='SAT_solver_UNSAT' and bool(proof_replay and proof_replay['independent_RUP_replay'])
    report=dict(format='cryptoqubo.fixed-phase-SAT-LP-ANY.v1',
        status='verified_finite_lift' if best else 'exact_fixed_phase_ANY_infeasible' if exact_negative else 'unresolved',
        stop_reason=reason,modulus=1024,physical_variables=case['case']['physical_variables'],auxiliary_bits=0,
        fixed_phase=phase,new_digit_high_lift=d,control=control,coefficient_envelope=None,
        unit_groups=len(groups),master_selector_variables=len(variables),LPs_solved=iterations,
        numeric_LP_status_counts=counts,exact_Farkas_conflicts=learned,
        SAT_proof_RUP_lines=proof_lines,SAT_proof_replay=proof_replay,
        all_pruning_clauses_have_exact_integer_certificates=True,
        SAT_seconds=sat_seconds,LP_seconds=lp_seconds,certificate_seconds=proof_seconds,
        SAT_limited_calls=limited_calls,scoped_infeasibility_independently_proved=exact_negative,
        scope='fixed512 affine decoders/high phase; repeated64 input digit; retained256 domain; controller-independent energy; ANY one zero per actual unit group',
        global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,
        partial_faces_are_not_catalog_entries=True,public_catalog_mutated=False,
        parent_decoder_sha256=hashlib.sha256(json.dumps(parent,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        unrecovered_numeric_ray=unrecovered_ray,
        seconds=time.monotonic()-started)
    if best:report['best_certificate']=best
    atomic_json(output,report)
    print({k:report[k] for k in ('status','stop_reason','LPs_solved','SAT_seconds','LP_seconds','seconds')},flush=True)
    return report


def verify_report(parent,source,record):
    case=make_case(parent,record['new_digit_high_lift'],record['control']);phase=tuple(record['fixed_phase'])
    if phase!=tuple(source['best_numeric_candidate']['phase']):raise ValueError('phase/source mismatch')
    digest=hashlib.sha256(json.dumps(parent,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    if digest!=record['parent_decoder_sha256']:raise ValueError('parent/source mismatch')
    matrix,bounds,groups=coefficient_cone(case,phase);variables,clauses=selection_cnf(groups)
    for conflict in record['exact_Farkas_conflicts']:
        value=verify_farkas_conflict(matrix,bounds,case['g']['matrix'],conflict)
        if value!=conflict['strict_integer_contradiction']:raise ValueError('reported contradiction incorrect')
        if conflict['learned_clause']!=[-variables[row] for row in conflict['zero_rows']]:raise ValueError('incorrect learned clause')
        clauses.append(conflict['learned_clause'])
    if record['scoped_infeasibility_independently_proved']:
        verify_rup_proof(clauses,record['SAT_proof_RUP_lines'])
    if record.get('best_certificate'):verify_shared_leaf(record['best_certificate'])
    return dict(all_integer_conflicts_replayed=True,conflicts=len(record['exact_Farkas_conflicts']),
        complete_leaf_verified=bool(record.get('best_certificate')),
        scoped_negative_verified=record['scoped_infeasibility_independently_proved'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path);parser.add_argument('--index',type=int)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--d',type=int,choices=(0,1),default=1)
    parser.add_argument('--seconds',type=float,default=80);parser.add_argument('--maximum-lps',type=int,default=4000)
    parser.add_argument('--control',action='store_true');parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    parent=(json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate']
            if args.portfolio else compile_shared_inverse_leaf(512))
    source=json.loads(args.source.read_text())
    record=run(parent,source,args.output,args.d,args.seconds,args.maximum_lps,args.control)
    record['independent_replay']=verify_report(parent,source,record)
    atomic_json(args.output,record)
