"""Tiny joint graph/readout synthesis ONLY after exact locality succeeds.

Select all16 two-bit outputs and their affine arithmetic readout together.
An exact face oracle separates incompatible graphs without searching QUBO
coefficients. A positive result is independently rebuilt as an integer QUBO.
Timeouts never establish infeasibility;all negatives retain their actual
arithmetic-coordinate restrictions.
"""
from itertools import combinations
from math import gcd
import numpy as np
from compiler.six_cell_pair_graphs import graph_mask,truth_table,verify_graph


def problem(projection,inputs,nonlinear_coefficients,*,scale=None):
    P=projection['prepared'];B=projection['bits'];m=P['modulus'];inputs=list(inputs)
    if len(inputs)!=4 or len(set(inputs))!=4:raise ValueError('four exact locality-certified input axes required')
    X=np.asarray(nonlinear_coefficients,dtype=np.int64)
    H=np.column_stack([np.prod(B[:,[inputs[j]for j in subset]],axis=1)
        for size in range(2,5)for subset in combinations(range(4),size)])
    if X.shape!=(11,2):raise ValueError('complete nonlinear readout witness required')
    G=H@X%m;C=P['inverse']@(P['T'][P['pivots']]-G[P['pivots']])%m
    if np.any((P['A']@C+G-P['T'])%m)or np.any(G[:,1]):raise ValueError('exact one-port local arithmetic problem did not replay')
    natural_scale=gcd(m,*map(int,G[:,0]));divisor=natural_scale if scale is None else scale
    if type(divisor)is not int or divisor<1 or natural_scale%divisor:raise ValueError('exact divisor of the local target scale required')
    order=m//divisor
    if not 2<=order<=4096 or order&(order-1):raise ValueError('bounded dyadic effective arithmetic modulus required')
    patterns=(B[:,inputs]*(1<<np.arange(4))).sum(axis=1)
    if set(map(int,patterns))!=set(range(16)):raise ValueError('this joint graph constructor requires the complete16 input domain')
    first=[int(np.flatnonzero(patterns==x)[0])for x in range(16)]
    target=G[:,0]//divisor;table=target[first]
    if np.any(target!=table[patterns]):raise ValueError('local arithmetic target is not a function of the chosen inputs')
    A=P['A'];individual=[j for j in range(A.shape[1])if np.array_equal(A[:,j],A[first,j][patterns])]
    differences=A-A[first][patterns];differences=np.unique(differences[np.any(differences,axis=1)],axis=0)
    # A linear COMBINATION of individually nonlocal coordinates can be local.
    # Keep every retained coefficient and impose exact within-pattern equations.
    columns=list(range(A.shape[1]))
    return dict(inputs=inputs,effective_modulus=order,scale=divisor,natural_scale=natural_scale,local_affine_columns=columns,
        individually_local_affine_columns=individual,within_pattern_differences=differences,
        local_affine_table=A[first],target_table=table,base_coefficients=C,patterns=patterns)


def closure_implications(catalog,wanted,*,limit=6,forbidden=None):
    """Exact coefficient-free cuts: all source zeros S imply another zero b.

    Each implication is independently replayed against EVERY facet in the
    existing published complete cone. It is not a Sidon/plane-free proxy.
    """
    Z=catalog.Z;allowed=(Z&np.uint64(wanted))==np.uint64(wanted)
    closure=int(np.bitwise_and.reduce(Z[allowed],initial=np.uint64((1<<64)-1)))
    wrong=closure&(~wanted if forbidden is None else forbidden);result=[]
    for bad in range(64):
        if not(wrong>>bad&1):continue
        excluding=Z[(Z&np.uint64(1<<bad))==0];support=wanted
        for point in range(64):
            if not(support>>point&1):continue
            smaller=support^(1<<point)
            if not np.any((excluding&np.uint64(smaller))==np.uint64(smaller)):support=smaller
        if not support or np.any((excluding&np.uint64(support))==np.uint64(support)):
            raise ValueError('minimal zero-implication failed complete-facet replay')
        result.append(dict(required_zero_points=[i for i in range(64)if support>>i&1],implied_zero_point=bad,
            every_published_facet_replayed=True,published_facet_completeness_required=True))
        if len(result)>=limit:break
    return result


def solve(data,catalog,*,seconds=55,threads=2,coefficient_cap=1024,rule_bank=None):
    """Small arithmetic master plus exact quadratic-face Benders separation.

    No separator coefficient cap or optimization is used here. The unused
    coefficient_cap keyword preserves the explicit baseline control API.
    Positive integer cells are synthesized AFTER arithmetic feasibility.
    """
    import gurobipy as gp
    import time
    if not 1<=seconds<=90 or threads not in(1,2):raise ValueError('bounded arithmetic master required')
    started=time.monotonic();order=data['effective_modulus'];A=data['local_affine_table'];target=data['target_table']
    rules=[]if rule_bank is None else rule_bank;initial_rules=len(rules);iterations=0;lp_status=None;last_status=None
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.start()
        with gp.Model('arithmetic_master_exact_face_oracle',env=env)as model:
            model.Params.Threads=threads;model.Params.SoftMemLimit=1.0;model.Params.MIPFocus=1
            D=model.addVars(A.shape[1],lb=0,ub=order-1,vtype=gp.GRB.INTEGER)
            a=model.addVar(lb=0,ub=order-1,vtype=gp.GRB.INTEGER);b=model.addVar(lb=0,ub=order-1,vtype=gp.GRB.INTEGER)
            model.addConstr(a<=b);model.addConstr(a+b>=1)
            z=model.addVars(16,4,vtype=gp.GRB.BINARY);U=model.addVars(16,lb=0,ub=order-1)
            V=model.addVars(16,lb=0,ub=order-1);quotient=model.addVars(16,lb=-64,ub=64,vtype=gp.GRB.INTEGER)
            for x in range(16):
                model.addConstr(gp.quicksum(z[x,y]for y in range(4))==1)
                F=z[x,1]+z[x,3];G=z[x,2]+z[x,3]
                for value,weight,flag in((U[x],a,F),(V[x],b,G)):
                    model.addConstr(value<=weight);model.addConstr(value<=(order-1)*flag)
                    model.addConstr(value>=weight-(order-1)*(1-flag))
                model.addConstr(gp.quicksum(int(A[x,j])*D[j]for j in range(A.shape[1]))+U[x]+V[x]-order*quotient[x]==int(target[x]))
            def add_rule(rule):
                S=rule['required_zero_points'];bad=rule['implied_zero_point']
                model.addConstr(gp.quicksum(z[w&15,w>>4]for w in S)-z[bad&15,bad>>4]<=len(S)-1)
            for row in data.get('within_pattern_differences',[]):
                quotient_difference=model.addVar(lb=-64,ub=64,vtype=gp.GRB.INTEGER)
                model.addConstr(gp.quicksum(int(v)*D[j]for j,v in enumerate(row)if v)==order*quotient_difference)
            for rule in rules:add_rule(rule)
            model.setObjective(0);model.update();relaxation=model.relax();relaxation.Params.OutputFlag=0
            relaxation.Params.Threads=threads;relaxation.Params.TimeLimit=min(5,seconds);relaxation.optimize()
            lp_status=int(relaxation.Status);relaxation.dispose()
            def report(status):
                return dict(status=status,LP_status=lp_status,MIP_status=last_status,seconds=time.monotonic()-started,
                    iterations=iterations,initial_transferred_rules=initial_rules,new_exact_implications=len(rules)-initial_rules,
                    implication_certificates=rules[initial_rules:],coefficient_cap_used=False,
                    coefficient_optimizer_used=False,global_infeasibility_NOT_claimed=True)
            while time.monotonic()-started<seconds:
                model.Params.TimeLimit=max(.05,seconds-(time.monotonic()-started));model.optimize();last_status=int(model.Status)
                if not model.SolCount:return report('arithmetic_master_no_incumbent_NOT_global_infeasibility')
                def integer(v):
                    value=float(v.X);rounded=round(value)
                    if abs(value-rounded)>1e-5:raise ValueError('arithmetic master did not produce integral discrete values')
                    return int(rounded)
                code=sum(next(y for y in range(4)if integer(z[x,y]))<<(2*x)for x in range(16))
                d=np.asarray([integer(D[j])for j in range(A.shape[1])],dtype=np.int64);weights=np.asarray([integer(a),integer(b)],dtype=np.int64)
                if np.any((A@d+truth_table(code)@weights-target)%order):raise ValueError('master arithmetic witness failed integer replay')
                iterations+=1;new_rules=closure_implications(catalog,graph_mask(code))
                if not new_rules:
                    exact=catalog.synthesize(graph_mask(code),6)
                    if exact['status']!='verified':raise ValueError('face oracle and exact integer relation construction disagree')
                    verify_graph(code,exact['coefficients'])
                    return dict(report('independently_integer_verified_joint_arithmetic_graph'),graph_code=code,
                        coefficients=list(exact['coefficients']),local_affine_coefficients=d.tolist(),output_weights=weights.tolist(),
                        exact_graph_verification=exact)
                for rule in new_rules:rules.append(rule);add_rule(rule)
            return report('arithmetic_face_Benders_deadline_NOT_infeasibility')


def readouts(projection,data,answer):
    m=projection['prepared']['modulus'];C=data['base_coefficients'].copy();scale=data['scale']
    for j,v in zip(data['local_affine_columns'],answer['local_affine_coefficients']):C[j,0]=(C[j,0]+scale*v)%m
    extra=np.zeros((2,2),dtype=np.int64);extra[:,0]=scale*np.asarray(answer['output_weights'],dtype=np.int64)%m
    F=truth_table(answer['graph_code'])[data['patterns']]
    if np.any((projection['prepared']['A']@C+F@extra-projection['prepared']['T'])%m):raise ValueError('joint graph failed full original operand label replay')
    return C,extra


def solve_sat(data,catalog,*,seconds=55,rule_bank=None,redundant_outputs=False):
    """Exact bit-vector arithmetic master;no floating arithmetic or big-M."""
    import z3,time
    if not 1<=seconds<=90:raise ValueError('bounded exact arithmetic SAT master required')
    started=time.monotonic();order=data['effective_modulus'];width=order.bit_length()-1
    if order!=1<<width:raise ValueError('dyadic effective modulus required')
    A=data['local_affine_table'];target=data['target_table'];solver=z3.SolverFor('QF_BV')
    D=[z3.BitVec('d'+str(j),width)for j in range(A.shape[1])];a,b=z3.BitVecs('left_weight right_weight',width)
    F=[z3.Bool('f'+str(x))for x in range(16)];G=[z3.Bool('g'+str(x))for x in range(16)]
    zero=z3.BitVecVal(0,width)
    def affine(row):
        return sum((int(v)*D[j]for j,v in enumerate(row)if v),zero)
    solver.add(z3.ULE(a,b),z3.Or(a!=zero,b!=zero))
    affine_values=[affine(row) for row in A]
    if redundant_outputs:
        # A genuinely nonfunctional zero fiber needs two codes with the
        # same arithmetic label. These are exactly the possible collisions
        # among 0, a, b, a+b. The injective case is the deterministic test.
        solver.add(z3.Or(a==zero,b==zero,a==b,a+b==zero))
    for x in range(16):solver.add(affine_values[x]+z3.If(F[x],a,zero)+z3.If(G[x],b,zero)==int(target[x]))
    for row in data.get('within_pattern_differences',[]):solver.add(affine(row)==zero)
    rules=[]if rule_bank is None else rule_bank;initial=len(rules);iterations=0
    def point(word):
        x=word&15;y=word>>4
        return z3.And(F[x]if y&1 else z3.Not(F[x]),G[x]if y&2 else z3.Not(G[x]))
    def legal(word):
        x=word&15;y=word>>4
        return affine_values[x]+(a if y&1 else zero)+(b if y&2 else zero)==int(target[x])
    def add_rule(rule):
        bad=rule['implied_zero_point']
        solver.add(z3.Implies(z3.And([point(w)for w in rule['required_zero_points']]),
                             legal(bad) if redundant_outputs else point(bad)))
    for rule in rules:add_rule(rule)
    def report(status):
        return dict(status=status,engine='Z3_QF_BV_exact_arithmetic_plus_complete_facet_oracle',
            seconds=time.monotonic()-started,iterations=iterations,initial_transferred_rules=initial,
            new_exact_implications=len(rules)-initial,implication_certificates=rules[initial:],
            all_retained_affine_coefficients_allowed=True,within_pattern_difference_rows=len(data.get('within_pattern_differences',[])),
            coefficient_cap_used=False,coefficient_optimizer_used=False,
            redundant_outputs_allowed=redundant_outputs,
            scope='THIS fixed projected chart, four inputs, and the declared readout ring; not all QUBOs.')
    while time.monotonic()-started<seconds:
        solver.set(timeout=max(1,int(1000*(seconds-(time.monotonic()-started)))));status=solver.check()
        if status==z3.unsat:
            return dict(report('exact_SAT_UNSAT_restricted_arithmetic_graph_scope'),
                exact_master_SMT2=solver.to_smt2(),all_applied_zero_implications=list(rules),
                formal_unsatisfiability_proof_NOT_claimed=True)
        if status!=z3.sat:return dict(report('SAT_deadline_or_unknown_NOT_infeasibility'),reason=solver.reason_unknown())
        model=solver.model();code=sum((int(z3.is_true(model.eval(F[x],model_completion=True)))+
            2*int(z3.is_true(model.eval(G[x],model_completion=True))))<<(2*x)for x in range(16))
        d=np.asarray([model.eval(v,model_completion=True).as_long()for v in D],dtype=np.int64)
        weights=np.asarray([model.eval(v,model_completion=True).as_long()for v in(a,b)],dtype=np.int64)
        if(np.any((A@d+truth_table(code)@weights-target)%order)
                or any(int(np.asarray(row)@d)%order for row in data.get('within_pattern_differences',[]))):
            raise ValueError('exact bit-vector model failed independent native integer arithmetic')
        iterations+=1;required=graph_mask(code);forbidden=None
        if redundant_outputs:
            decoded=A@d
            forbidden=sum(1<<(x+16*y) for x in range(16) for y in range(4)
                if (int(decoded[x]-target[x])+sum(int(weights[i]) for i in range(2) if y>>i&1))%order)
            if required&forbidden:raise ValueError('arithmetic witness selected a forbidden code')
        new_rules=closure_implications(catalog,required,forbidden=forbidden)
        if not new_rules:
            exact=(catalog.synthesize_partial(required,forbidden,6) if redundant_outputs
                   else catalog.synthesize(required,6))
            if exact['status']!='verified':raise ValueError('exact SAT face oracle and constructive cell disagree')
            if not redundant_outputs:verify_graph(code,exact['coefficients'])
            return dict(report('independently_integer_verified_joint_arithmetic_graph'),graph_code=code,
                coefficients=list(exact['coefficients']),local_affine_coefficients=d.tolist(),output_weights=weights.tolist(),
                exact_graph_verification=exact)
        for rule in new_rules:rules.append(rule);add_rule(rule)
    return report('SAT_face_Benders_deadline_NOT_infeasibility')
