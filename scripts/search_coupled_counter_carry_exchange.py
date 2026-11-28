"""Jointly replace3+carry states with a two-output affine count cell.

Search ALL integer-affine S taking values0..7 on the fixed complete care,
not merely sums of known Boolean roots. The cell
 (S-2u-4v)*(S-2u-4v-1)/2
is globally nonnegative on integer inputs and has unique u,v on that care.
The parity u XOR v is the residue predicate S mod8 in{2,3,4,5}.

A shared signed-range BDD enforces the entire integer care simultaneously
with a residue BDD,arbitrary physical affine phase,and a selectable subset
of old carry functions. No coefficient bound or integer-polish search is
imposed. Positives require full native compilation and independent proof.
"""
from pathlib import Path
from threading import Timer
import argparse, hashlib, json, sys, time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_modular_boolean_cell_remainders import ResidueBDD
from scripts.certify_affine_root_enumeration import replay_rup,explicit_empty_step
from scripts.export_current_affine_root_problem import root_problem
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.mine_conditioned_facet_carry_coordinates import bit_column


def xor_literal(bdd,terms):
    if not terms:return -bdd.truth
    current=terms[0]
    for value in terms[1:]:
        v=bdd.next_id;bdd.next_id+=1
        for clause in((-current,-value,-v),(current,value,-v),(current,-value,v),(-current,value,v)):
            bdd.add(clause)
        current=v
    return current


def add_counter_rows(bdd,axes,A,C,old,rows):
    projected=bool(axes.get('project_phase'))
    if projected:
        minor=np.asarray(axes['projection_minor_rows'],dtype=np.int64)
        old_residual=old^((C%2)@old[minor]%2)
    for i in rows:
        if projected and i in axes['projection_minor_rows']:continue
        row=C[i]
        terms=tuple((3*j+t+1,int(v)*(1<<t))for j,v in enumerate(row)if v for t in range(3))
        bounded=bdd.encode(terms,0,7);bdd.add([bounded])
        parity=bdd.encode_residue(terms,60,8)
        if projected:
            rhs=[3*j+t for j in np.flatnonzero(row%2)for t in(2,3)]
            rhs.extend(axes['selector_variables'][j]for j in np.flatnonzero(old_residual[i]))
        else:
            rhs=[axes['phase_variables'][j]for j in np.flatnonzero(A[i])]+[axes['selector_variables'][j]for j in np.flatnonzero(old[i])]
        bdd.add([-xor_literal(bdd,[parity,*rhs])])


def build_counter_master(A,C,old,*,maximum_nodes=420000,rows=None,project_phase=False,minor=None):
    from pysat.card import CardEnc,EncType
    d=A.shape[1];K=old.shape[1]
    if (not 3<=d<=34 or len(A)>2048 or C.shape!=A.shape or old.shape[0]!=len(A)
            or not 3<=K<=9 or np.any((old!=0)&(old!=1))):
        raise ValueError('bounded complete coupled counter problem required')
    # Complementing S to7-S complements BOTH output bits,preserving parity.
    # Hence its value on minor-row0may be restricted to0..3 without loss.
    parameters=3*d;phase=[]if project_phase else list(range(parameters+1,parameters+d+1))
    selected=list(range(parameters+len(phase)+1,parameters+len(phase)+K+1))
    bdd=ResidueBDD(parameters+len(phase)+K,maximum_nodes=maximum_nodes);bdd.add([-3])
    axes=dict(parameter_variables=parameters,phase_variables=phase,selector_variables=selected,project_phase=project_phase)
    if project_phase:
        if minor is None or len(minor)!=d or not np.array_equal(C[np.asarray(minor)],np.eye(d,dtype=np.int64)):
            raise ValueError('an exact identity minor is required to eliminate physical affine phase')
        axes['projection_minor_rows']=list(map(int,minor))
    add_counter_rows(bdd,axes,A,C,old,range(len(A))if rows is None else rows)
    minimum=CardEnc.atleast(selected,bound=3,top_id=bdd.next_id-1,encoding=EncType.seqcounter)
    bdd.clauses.extend(minimum.clauses);bdd.next_id=max(bdd.next_id,minimum.nv+1)
    return bdd,axes


def restore_counter_master(A,C,old,batches,*,project_phase=False,minor=None):
    if not batches or any(not batch for batch in batches):raise ValueError('nonempty explicit row batches required')
    active=set();bdd=axes=None
    for index,batch in enumerate(batches):
        if any(type(i)is not int or not 0<=i<len(A)for i in batch)or len(set(batch))!=len(batch)or active.intersection(batch):
            raise ValueError('unique disjoint literal care row batches required')
        if not index:bdd,axes=build_counter_master(A,C,old,rows=batch,project_phase=project_phase,minor=minor)
        else:add_counter_rows(bdd,axes,A,C,old,batch)
        active.update(batch)
    return bdd,axes,active


def model_point(assignment,axes,N,minor,old):
    d=N.shape[0]
    values=np.asarray([sum(assignment[3*j+t+1]<<t for t in range(3))for j in range(d)],dtype=np.int64)
    selected=np.asarray([assignment[j]for j in axes['selector_variables']],dtype=np.int64)
    if axes['project_phase']:
        low_parity=((values//2)&1)^((values//4)&1)
        phase=N@(low_parity^(old[minor]@selected%2))%2
    else:phase=np.asarray([assignment[j]for j in axes['phase_variables']],dtype=np.int64)
    return values,phase,selected


def verify_counter_point(A,C,inverse,minor,old,values,phase,selected):
    values=np.asarray(values,dtype=np.int64);phase=np.asarray(phase,dtype=np.int64);selected=np.asarray(selected,dtype=np.int64)
    if (values.shape!=(A.shape[1],)or phase.shape!=values.shape or selected.shape!=(old.shape[1],)
            or np.any((values<0)|(values>7))or np.any((phase!=0)&(phase!=1))
            or np.any((selected!=0)&(selected!=1))or int(selected.sum())<3):
        raise ValueError('literal count values,phase,and3+selectedoldfunctions required')
    coeff=inverse@values;S=A@coeff
    if not np.array_equal(S,C@values)or np.any((S<0)|(S>7)):
        raise ValueError('coupled counter leaves exact actual care count domain')
    u=(S//2)%2;v=S//4
    if not np.array_equal((u^v)^(A@phase%2),old@selected%2):
        raise ValueError('coupled output parity does not match selected old carry states')
    if any(len([code for code in range(4)if int(s)-2*(code&1)-4*(code>>1)in(0,1)])!=1 for s in S):
        raise ValueError('counter outputs are not uniquely encoded on entire care')
    return coeff,S,u,v


def run(source,problem,carry,output,*,seconds=65,control=False,fix_control=False,lazy=False,resume=None,project_phase=False):
    from pysat.solvers import Solver
    if not 5<=seconds<=100:raise ValueError('bounded coupled counter search required')
    started=time.monotonic();data=known=None
    if control:
        words=list(range(128));A,minor,N,C=root_problem(words,7);minor=np.asarray(minor,dtype=np.int64)
        literal=np.asarray([0,*([1]*7)],dtype=np.int64);S=A@literal;h=(S//2%2)^(S//4)
        old=np.column_stack((h,h,h));metadata=dict(control=True,synthetic_truth_control_NOT_modular_result=True)
    else:
        data=json.loads(source.read_text());known=json.loads(carry.read_text())
        with np.load(problem,allow_pickle=False)as f:A=f['A'];C=f['C'];N=f['inverse'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
        g=promoted_geometry(data['parent_base'])
        if (meta['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
                or data['source_parent_carry_sha256']!=known['parent_carry_sha256']
                or tuple(g['words'])!=tuple(data['input_words'])or g['carry']!=bit_column(data['carry_bits'])
                or not np.array_equal(A,np.asarray([[1,*(w>>j&1 for j in range(data['inputs']))]for w in data['input_words']],dtype=np.int64))):
            raise ValueError('actual carry care and known teacher source differ')
        targets=[]
        for cell in known['cells']:
            form=np.asarray([sum(c for c,_ in cell['forms']),*(sum(row[j]for _,row in cell['forms'])for j in range(A.shape[1]-1))],dtype=np.int64)
            S=A@form
            if np.any((S<0)|(S>3)):raise ValueError('known teacher is not an exact affine count cell')
            targets.append(S//2)
        old=np.asarray(targets,dtype=np.int64).T
        from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
        span=BinarySpan(bit_column(A[:,j])for j in range(A.shape[1]))
        if span.reduce(bit_column(old.sum(axis=1)%2)^g['carry'])[0]:raise ValueError('old teacher does not implement the whole actual carry')
        metadata=dict(control=False,source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),problem_sha256=hashlib.sha256(problem.read_bytes()).hexdigest(),
                      carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest())
    if not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64))or not np.array_equal(A@N,C):raise ValueError('exact unimodular minor required')
    result=dict(format='cryptoqubo.coupled-affine-counter-carry-exchange.v1',status='coupled_counter_search_unresolved_NOT_infeasibility',
        source_metadata=metadata,inputs=A.shape[1]-1,care_rows=len(A),old_outputs=old.shape[1],new_cell_outputs=2,
        scope='One unrestricted integer-affine0..7count,two coupled outputs,replacing ANY3+oldcarryfunctions up to ANYphysical affine phase on THIS care.',
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    active=set(range(len(A)))if not lazy else set(map(int,minor))|set(map(int,np.linspace(0,len(A)-1,16)))
    result.update(lazy_care_rows=lazy,initial_active_care_rows=len(active),trace=[],projected_phase=project_phase)
    batches=[sorted(active)];prior=None
    if resume is not None:
        prior=json.loads(resume.read_text())
        if (not lazy or control or prior['source_metadata']!=metadata or not prior['lazy_care_rows']
                or prior['status']!='coupled_counter_search_unresolved_NOT_infeasibility'):
            raise ValueError('only a bound terminal unresolved lazy counter checkpoint may continue')
        batches=prior.get('row_batches',[sorted(active),*[entry['added_rows']for entry in prior['trace']]])
        result.update(resume_checkpoint_sha256=hashlib.sha256(resume.read_bytes()).hexdigest(),
                      prior_active_care_rows=prior['active_care_rows'],prior_seconds=prior['seconds'])
        old_projected=bool(prior.get('projected_phase'))
        if old_projected and not project_phase:raise ValueError('do not silently restore removed phase variables')
        result['resume_exact_affine_phase_reparameterization']=bool(project_phase and not old_projected)
    try:bdd,axes,active=restore_counter_master(A,C,old,batches,project_phase=project_phase,minor=minor)
    except ValueError as error:
        if 'node cap'not in str(error)and'node RAM guard'not in str(error):raise
        result.update(status='finite_BDD_node_guard_NOT_infeasibility',guard=str(error),seconds=time.monotonic()-started)
        atomic_json(output,result);return result
    if prior is not None and(len(active)!=prior['active_care_rows']or(not result['resume_exact_affine_phase_reparameterization']and(len(bdd.clauses)!=prior['CNF_clauses']or bdd.next_id-1!=prior['CNF_variables']))):
        raise ValueError('reconstructed checkpoint CNF differs;do not silently cold restart')
    result['row_batches']=batches
    clauses=bdd.clauses;K=old.shape[1];d=A.shape[1]
    if fix_control:
        if not control:raise ValueError('only synthetic control may fix known point')
        values=(A@literal)[minor]
        clauses.extend([3*j+t+1 if int(v)>>t&1 else -(3*j+t+1)]for j,v in enumerate(values)for t in range(3))
        clauses.extend([-v]for v in axes['phase_variables']);clauses.extend([v]for v in axes['selector_variables'])
    result.update(BDD_nodes=len(bdd.nodes),CNF_variables=bdd.next_id-1,CNF_clauses=len(clauses),model_build_seconds=time.monotonic()-started)
    atomic_json(output,result)
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True)as solver:
        if control:
            hint=(A@literal)[minor]
            solver.set_phases([3*j+t+1 if int(v)>>t&1 else -(3*j+t+1)for j,v in enumerate(hint)for t in range(3)]
                              +[-v for v in axes['phase_variables']]+axes['selector_variables'])
        timer=Timer(max(.01,seconds-(time.monotonic()-started)),solver.interrupt);timer.start()
        try:
            while True:
                answer=solver.solve_limited(expect_interrupt=True)
                if answer is not True:break
                assignment={abs(v):int(v>0)for v in solver.get_model()}
                values,phase,selected=model_point(assignment,axes,N,minor,old)
                S=C@values;h=((S//2)&1)^((S//4)&1)
                bad=np.flatnonzero((S<0)|(S>7)|((h^(A@phase%2))!=(old@selected%2)))
                if not len(bad):break
                if not lazy:raise ValueError('full counter CNF admitted a bad integer care row')
                new=sorted(set(map(int,bad))-active)
                if not new:raise ValueError('counter row separation rediscovered an enforced violation')
                add=new if len(new)<=24 else[new[int(i)]for i in np.linspace(0,len(new)-1,24)]
                result['trace'].append(dict(seconds=time.monotonic()-started,active_rows=len(active),
                    violated_rows=len(bad),added_rows=add,proposed_selected_outputs=int(selected.sum())))
                result['last_rejected_point']=dict(minor_count_values=list(map(int,values)),physical_affine_phase=list(map(int,phase)),
                                                  selected_old_outputs=list(map(int,np.flatnonzero(selected))))
                before=len(bdd.clauses)
                try:add_counter_rows(bdd,axes,A,C,old,add)
                except ValueError as error:
                    if 'node cap'not in str(error)and'node RAM guard'not in str(error):raise
                    result.update(status='finite_BDD_node_guard_NOT_infeasibility',guard=str(error));answer=None;break
                active.update(add);batches.append(add);solver.append_formula(bdd.clauses[before:])
                result.update(seconds=time.monotonic()-started,active_care_rows=len(active),BDD_nodes=len(bdd.nodes),
                              CNF_variables=bdd.next_id-1,CNF_clauses=len(bdd.clauses))
                atomic_json(output,result)
                if time.monotonic()-started>=seconds:answer=None;break
        finally:timer.cancel()
        if answer is False:
            lines=explicit_empty_step(solver.get_proof());p=output.with_suffix('.drup');p.write_text('\n'.join(lines)+'\n')
            replay=replay_rup(clauses,lines,bdd.next_id-1)
            result.update(status='exact_NO_one_affine_counter_two_output_3plus_exchange_ON_THIS_CARE',proof_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),independent_RUP=replay)
        elif answer:
            assignment={abs(v):int(v>0)for v in solver.get_model()};values,phase,selected=model_point(assignment,axes,N,minor,old)
            coeff,S,u,v=verify_counter_point(A,C,N,minor,old,values,phase,selected)
            result.update(status='verified_coupled_counter_exchange_REQUIRES_native_compilation',integer_affine_form=list(map(int,coeff)),
                          physical_affine_phase=list(map(int,phase)),selected_old_outputs=list(map(int,np.flatnonzero(selected))),
                          outputs=K-int(selected.sum())+2,strict_new_output_saving=int(selected.sum())-2,
                          all_actual_care_count_range_and_output_parity_checked=True)
    if control and result['status']!='verified_coupled_counter_exchange_REQUIRES_native_compilation':raise ValueError('known synthetic coupled counter control failed')
    result.update(seconds=time.monotonic()-started,active_care_rows=len(active),BDD_nodes=len(bdd.nodes),
                  CNF_variables=bdd.next_id-1,CNF_clauses=len(bdd.clauses));atomic_json(output,result)
    print({k:result.get(k)for k in('status','outputs','BDD_nodes','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry'):p.add_argument('--'+name,type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=65)
    p.add_argument('--control',action='store_true');p.add_argument('--fix-control',action='store_true')
    p.add_argument('--lazy',action='store_true')
    p.add_argument('--resume',type=Path)
    p.add_argument('--project-phase',action='store_true')
    a=p.parse_args();run(a.source,a.problem,a.carry,a.output,seconds=a.seconds,control=a.control,fix_control=a.fix_control,lazy=a.lazy,resume=a.resume,project_phase=a.project_phase)
