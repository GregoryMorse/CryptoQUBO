"""Reuse exact SAT/field-LP cuts on a complete actual small gate union.

Unlike structured-code screens this permits every output code and every
physical affine phase. Every learned cut is an integer-replayed Farkas
identity. Partial domains use only present cube edges and return conditional
positive cells requiring global repair; complete cubes also certify global
Boolean nonnegativity.
"""
from pathlib import Path
from threading import Timer
import argparse, hashlib, sys, time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_actual_carry_gate_union import run as prepare_union
from scripts.search_phase_threshold_benders import phase_cnf
from scripts.search_relation_code_field_benders import oracle,replay_code_cut,potential_order_filter
from scripts.synthesize_promoted_carry_relation_cell import audit_cell,verify_parity_family
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json


def master_cnf(patterns,particular,kernel,outputs,*,fix_first=False):
    A=np.asarray([[k>>p&1 for k in kernel] for p in patterns],dtype=np.int8)
    truth=np.asarray([particular>>p&1 for p in patterns],dtype=np.int8)
    clauses,labels,last=phase_cnf(A,truth);ports=[]
    for label in labels:
        bits=tuple(range(last+1,last+outputs+1));last+=outputs;ports.append(bits);a=bits[0]
        for j,b in enumerate(bits[1:],1):
            if j==outputs-1:t=label
            else:last+=1;t=last
            clauses.extend(([-a,-b,-t],[a,b,-t],[a,-b,t],[-a,b,t]));a=t
    if fix_first:clauses.extend([-v] for v in ports[0])
    return clauses,ports,A,truth


def all_axis_order_filter(inputs,ports,lastvar,patterns=None):
    """All 17 weak-order faces on every input axis, including tie faces.

    At two zero codes c0,c1 on an input-bit edge, nonnegativity gives
    V(c1)<=V(c0), strictly if their output parities differ. V is the
    input/output-coupling linear potential. No acyclic circuit is assumed.
    """
    patterns=list(range(1<<inputs)) if patterns is None else list(patterns)
    if len(ports)!=len(patterns) or len(set(patterns))!=len(patterns) or any(not 0<=p<1<<inputs for p in patterns) or any(len(bits)!=2 for bits in ports):raise ValueError('aligned two-output input domain required')
    lookup={p:i for i,p in enumerate(patterns)}
    clauses=[];stats=[]
    for axis in range(inputs):
        order=[q for p in patterns if not p>>axis&1 and p|(1<<axis) in lookup for q in (p,p|(1<<axis))]
        if not order:continue
        axes=[j for j in range(inputs) if j!=axis]+[axis]
        X=np.asarray([[p>>j&1 for j in axes] for p in order],dtype=np.int8)
        extra,lastvar,info=potential_order_filter(X,[ports[lookup[p]] for p in order],lastvar)
        clauses.extend(extra);stats.append(info)
    return clauses,lastvar,stats


def run(source,output,subset,*,seconds=40,iterations=1000,control=False,potential_all_axes=False):
    import gurobipy as gp
    from pysat.solvers import Solver
    started=time.monotonic();deadline=started+seconds;prepared=prepare_union(source,output,subset,prepare_only=True)
    inputs=prepared['inputs'];patterns=prepared['actual_input_patterns'];outputs=3 if control else 2
    if inputs>8:raise ValueError('local input union of at most eight inputs required')
    full_cube=patterns==list(range(1<<inputs));care=sum(1<<p for p in patterns);particular=prepared['parity_particular'];kernel=prepared['physical_parity_kernel']
    if BinarySpan(tuple(kernel)).reduce(care)[0]:raise ValueError('free constant phase needed for output-complement gauge')
    cnf,ports,A,truth=master_cnf(patterns,particular,kernel,outputs,fix_first=not control)
    order_info=None
    if potential_all_axes:
        if control:raise ValueError('all-axis order filter is two-output only; use its constructive two-output unit controls')
        extra,_,order_info=all_axis_order_filter(inputs,ports,max(abs(v) for clause in cnf for v in clause),patterns);cnf.extend(extra)
    X=np.asarray([[p>>j&1 for j in range(inputs)] for p in patterns],dtype=np.int8)
    report=dict(format='cryptoqubo.actual-gate-union-exact-code-Benders.v1',status='running',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),subset=subset,inputs=inputs,outputs=outputs,
        all_physical_affine_phases_and_output_codes_allowed=True,coefficient_bound_NOT_used=True,
        complete_input_cube=full_cube,cuts=[],field_LPs=0,quadratic_LPs=0,control=control,
        necessary_potential_orders_on_all_axes=order_info,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with Solver(name='g4',bootstrap_with=cnf,with_proof=True) as master:
            for iteration in range(iterations):
                if time.monotonic()>=deadline:report['status']='deadline_NOT_infeasible';break
                assumptions=[]
                if control:
                    assumptions=[-(i+1) for i in range(len(kernel))]
                    assumptions += [v if prepared['actual_three_gate_codes'][p]>>j&1 else -v for p,bits in enumerate(ports) for j,v in enumerate(bits)]
                # The complete seven-axis filter is ~120k clauses; the old
                # one-second unfiltered-master slice is not a fair first
                # presolve budget. Still stay within the absolute deadline.
                sat_slice=10. if potential_all_axes and iteration==0 else 2. if potential_all_axes else 1.
                timer=Timer(min(sat_slice,max(.01,deadline-time.monotonic())),master.interrupt);timer.daemon=True;timer.start()
                try:answer=master.solve_limited(assumptions=assumptions,expect_interrupt=True)
                finally:timer.cancel();master.clear_interrupt()
                if answer is None:report['status']='SAT_timeout_NOT_infeasible';break
                if not answer:
                    report.update(status='solver_reported_UNSAT_local_cube_family_ONLY',SAT_proof_NOT_independently_replayed=master.get_proof());break
                true={v for v in master.get_model() if v>0}
                codes=np.asarray([sum(int(v in true)<<j for j,v in enumerate(bits)) for bits in ports],dtype=np.int8)
                parity=sum((int(c).bit_count()%2)<<p for p,c in zip(patterns,codes));verify_parity_family(parity,particular,kernel)
                if np.any((A@np.asarray([int(i+1 in true) for i in range(len(kernel))])+truth)%2!=np.asarray([int(c).bit_count()%2 for c in codes])):
                    raise ValueError('SAT code/physical-phase arithmetic failed')
                report['field_LPs']+=1;point=oracle(env,X,codes,'field',min(.7,max(.01,deadline-time.monotonic())),outputs)
                if point['status']=='field_feasible':
                    report['quadratic_LPs']+=1;point=oracle(env,X,codes,'quadratic',min(1.,max(.01,deadline-time.monotonic())),outputs)
                if point['status']=='integer_quadratic_care_graph':
                    cell=audit_cell(inputs,outputs,tuple(point['integer_cell']['coefficients']),parity,care,conditional=not full_cube)
                    if cell is None:raise ValueError('full cube integer positive failed independent local audit')
                    report.update(status='known_three_output_Benders_control_verified' if control else 'verified_integer_two_output_cell_REQUIRES_complete_leaf' if full_cube else 'verified_conditional_two_output_cell_REQUIRES_global_repair_and_leaf',
                        integer_cell=cell,numeric_parity_table=parity,codes=list(map(int,codes)),geometry=prepared);break
                if point['status']!='exact_obstruction':report.update(status=point['status'],unresolved_point=point);break
                replay_code_cut(X,point)
                clause=[-var if code>>j&1 else var for i,code in zip(point['rows'],point['codes']) for j,var in enumerate(ports[i])]
                point['learned_clause']=clause;report['cuts'].append(point);master.add_clause(clause)
                if iteration%25==0:save()
            else:report['status']='iteration_limit_NOT_infeasible'
    if control and report['status']!='known_three_output_Benders_control_verified':raise ValueError('known code control failed')
    save();print({k:report.get(k) for k in ('status','field_LPs','quadratic_LPs','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--subset',type=int,nargs=3,required=True);p.add_argument('--seconds',type=float,default=40);p.add_argument('--iterations',type=int,default=1000);p.add_argument('--control',action='store_true');p.add_argument('--potential-all-axes',action='store_true')
    a=p.parse_args();run(a.source,a.output,tuple(a.subset),seconds=a.seconds,iterations=a.iterations,control=a.control,potential_all_axes=a.potential_all_axes)
