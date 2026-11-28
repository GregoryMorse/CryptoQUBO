"""Joint ANY-representative small multi-output quadratic relation synthesis.

Three old gates are replaced by two fresh states. Every observed input has
at least one selected zero output with required parity;all wrong-parity
outputs have energy>=1. The entire small Boolean cube is nonnegative.
QUBO coefficients are REAL during the mixed-integer code search;verified
rational reconstruction supplies integers afterward. No coefficient cap.
"""
from pathlib import Path
from itertools import combinations
from math import gcd,lcm
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_two_gate_arbitrary_cells import prepare
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution


def audit_primitive(q,X,observed,n,target):
    E=X.astype(np.int64)@np.asarray(q,dtype=np.int64)
    if np.any(E<0):return None
    zeros=[]
    for p,t in zip(observed,target):
        good=[p+(code<<n)for code in range(4)if code.bit_count()%2==int(t)]
        bad=[p+(code<<n)for code in range(4)if code.bit_count()%2!=int(t)]
        if np.any(E[bad]<1)or not np.any(E[good]==0):return None
        zeros.append([code for code in range(4)if E[p+(code<<n)]==0])
    return zeros


def recover_exact_vertex(values,X,rhs,selected):
    import sympy as sp
    values=np.asarray(values);slack=X@values-rhs
    equations=[list(map(int,row))for row in X[selected]];right=[0]*len(equations)
    for i in np.flatnonzero(abs(slack)<1e-7):equations.append(list(map(int,X[i])));right.append(int(rhs[i]))
    for j in np.flatnonzero(abs(values)<1e-7):
        row=[0]*len(values);row[int(j)]=1;equations.append(row);right.append(0)
    M=sp.Matrix(equations);r=sp.Matrix(right);indices=M.T.rref()[1]
    try:
        solution,parameters=M[list(indices),:].gauss_jordan_solve(r[list(indices),:])
        substitutions={p:0 for p in parameters};numbers=[v.subs(substitutions)for v in solution]
        denominator=lcm(*(int(v.q)for v in numbers));integer=[int(v*denominator)for v in numbers];divisor=gcd(*integer)
        if divisor:integer=[v//divisor for v in integer]
        if max(map(abs,integer),default=0)>10**9:return None
        return tuple(integer)
    except (ValueError,ZeroDivisionError):return None


def run(source,carry,output,*,subset=(0,2,3),seconds=45):
    import gurobipy as gp
    started=time.monotonic()
    if not 1<=seconds<=100 or len(subset)!=3 or len(set(subset))!=3:raise ValueError('bounded strict-saving three-to-two relation required')
    if output.exists():raise ValueError('fresh immutable relation solve required')
    data=prepare(source,carry,tuple(subset),maximum_inputs=9);n=data['inputs'];observed=data['observed'];basis=data['phase_basis'];m=len(observed)
    _,X=features(np.arange(1<<(n+2),dtype=np.uint64),n+2);dimension=X.shape[1]
    result=dict(format='cryptoqubo.small-joint-ANY-quadratic-relation.v1',status='small_ANY_relation_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        replaced_outputs=list(subset),inputs=n,outputs=2,input_forms=data['forms'],observed_patterns=observed,
        anchored_phase_basis=basis,all_parent_affine_local_phases_modulo_one_output_complement=True,
        both_valid_output_codes_allowed_NOT_fixed_representative=True,real_QUBO_coefficients_during_search=True,
        no_coefficient_cap=True,full_small_Boolean_cube_nonnegative=True,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('small_joint_ANY_relation',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.PreSOS1BigM=0
            q=model.addMVar(dimension,lb=-gp.GRB.INFINITY);radius=model.addVar(lb=0)
            model.addConstr(q<=radius);model.addConstr(q>=-radius);model.addConstr(X.astype(float)@q>=0)
            z=model.addMVar((m,4),vtype=gp.GRB.BINARY);h=model.addMVar(m,vtype=gp.GRB.BINARY)
            phi=model.addMVar(len(basis),vtype=gp.GRB.BINARY);wrap=model.addMVar(m,lb=0,ub=(len(basis)+1)//2+1,vtype=gp.GRB.INTEGER)
            model.addConstr(z.sum(axis=1)==1);model.addConstr(h==z[:,1]+z[:,2])
            phase_matrix=np.asarray([[b>>i&1 for b in basis]for i in range(m)],dtype=float)
            model.addConstr(h+phase_matrix@phi-2*wrap==data['target']);scalar_q=q.tolist();scalar_z=z.tolist();scalar_h=h.tolist()
            for i,p in enumerate(observed):
                for code in range(4):
                    row=X[p+(code<<n)];axes=np.flatnonzero(row);expression=gp.LinExpr([1.]*len(axes),[scalar_q[int(j)]for j in axes])
                    model.addGenConstrIndicator(scalar_z[i][code],True,expression,gp.GRB.EQUAL,0)
                    model.addGenConstrIndicator(scalar_h[i],bool(1-code.bit_count()%2),expression,gp.GRB.GREATER_EQUAL,1)
            # Hints only:the solver may choose ANY parity-correct representatives.
            hints=np.zeros((m,4));old=data['a']['old'];reps=data['reps']
            for i,row in enumerate(reps):
                first=int(old[row,subset[0]]);second=first^int(data['target'][i]);hints[i,first+(second<<1)]=1
            z.Start=hints;h.Start=data['target'];phi.Start=np.zeros(len(basis));wrap.Start=np.zeros(m)
            model.setObjective(radius);model.Params.SolutionLimit=1;model.Params.TimeLimit=max(.01,seconds-(time.monotonic()-started));model.optimize()
            result.update(solver_status=int(model.Status),solutions=int(model.SolCount),solver_seconds=float(model.Runtime),
                model_variables=model.NumVars,model_constraints=model.NumConstrs,indicator_constraints=model.NumGenConstrs)
            if model.SolCount:
                phase_bits=np.rint(phi.X).astype(np.int64);phase=0
                for v,b in zip(phase_bits,basis):
                    if v:phase^=b
                target=data['target']^np.asarray([phase>>j&1 for j in range(m)],dtype=np.int64)
                codes=np.argmax(z.X,axis=1);selected=np.asarray([p+(int(c)<<n)for p,c in zip(observed,codes)],dtype=np.int64)
                rhs=np.zeros(len(X),dtype=np.int64)
                for p,t in zip(observed,target):
                    for code in range(4):
                        if code.bit_count()%2!=int(t):rhs[p+(code<<n)]=1
                integer=None;zeros=None
                for candidate in common_denominator_candidates(q.X,X[selected],maximum=1000000,denominator_limit=256):
                    zeros=audit_primitive(candidate,X,observed,n,target)
                    if zeros is not None:integer=candidate;break
                if integer is None:
                    candidate=recover_exact_vertex(q.X,X,rhs,selected)
                    if candidate is not None:
                        zeros=audit_primitive(candidate,X,observed,n,target)
                        if zeros is not None:integer=candidate
                result.update(numeric_coefficients=list(map(float,q.X)),phase_bits=phase_bits.tolist(),selected_codes=list(map(int,codes)))
                if integer is not None:
                    from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
                    from scripts.mine_conditioned_facet_carry_coordinates import bit_column
                    table={p:phase>>j&1 for j,p in enumerate(observed)};column=bit_column([table[int(p)]for p in data['patterns']])
                    rem,physical_phase=BinarySpan(data['physical_columns']).reduce(column)
                    if rem:raise ValueError('ANY relation phase lost parent-affine interface')
                    width=data['native_input_width'];forms=[(f[0],tuple(f[1:])+(0,0))for f in data['forms']]
                    forms.extend((0,tuple([0]*width+[int(j==out)for j in range(2)]))for out in range(2))
                    compiled,weights=extend_on_affine_forms(integer,forms);audit=verify_integer_safe_substitution(integer,forms,compiled,weights)
                    result.update(status='integer_safe_joint_ANY_relation_REQUIRES_native_compilation',primitive_coefficients=list(integer),
                        actual_zero_output_codes=zeros,integer_safe_native_coefficients=list(compiled),integer_safe_domain_weights=list(weights),
                        scalar_substitution_audit=audit,physical_affine_phase=[physical_phase>>j&1 for j in range(len(data['physical_columns']))],
                        nominal_output_saving=1,requires_full_native_carry_COPY_decoder_and_unitcoverage=True)
                else:result['status']='numeric_ANY_relation_REQUIRES_exact_rational_recovery_NOT_a_QUBO'
            elif model.Status==gp.GRB.INFEASIBLE:result['status']='solver_reported_small_ANY_relation_UNSAT_NOT_independent_proof'
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','replaced_outputs','inputs','solutions','seconds')},flush=True);return result


def control(folder):
    from scripts.probe_two_gate_arbitrary_cells import control as first
    from scripts.search_all_retained_count import published_teacher_forms
    first(folder);path=folder/'carry.json';known=json.loads(path.read_text())
    known['cells'].append(dict(kind='and',forms=[[0,[0,0]],[0,[0,0]]]))
    atomic_json(path,known)
    with np.load(folder/'source.npz',allow_pickle=False)as f:A=f['A']
    forms=published_teacher_forms(known,3)
    np.savez_compressed(folder/'source.npz',A=A,teacher_forms=forms,old=A@forms.T//2,
        metadata=np.asarray(json.dumps(dict(control=True,carry_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--subset',type=int,nargs=3,default=[0,2,3]);p.add_argument('--seconds',type=float,default=45)
    a=p.parse_args();run(a.source,a.carry,a.output,subset=tuple(a.subset),seconds=a.seconds)
