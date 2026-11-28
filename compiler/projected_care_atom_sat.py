"""Exact existential-output projection for a bounded sparse-care atom master.

The master has ONLY cell selectors and a shared affine phase. Each care row's
at-most256 output words are eliminated exactly by bitset intersection. A wrong
zero gives a positive coverage cut;no correct zero gives a small irredundant
selector core,guarded by its actual affine phase. This is logic Benders on the
finite supplied cell alphabet,not a uniform constructor or global QUBO bound.
"""
import time
import numpy as np
from compiler.sparse_care_atom_sat import lifted_output_mask,verify_sparse_solution


def minimal_empty_core(masks,allowed):
    """Exact deletion core;indices refer to masks,not to literal variables."""
    core=list(range(len(masks)))
    def meet(indices):
        result=allowed
        for j in indices:result&=masks[j]
        return result
    if meet(core):raise ValueError('a nonempty output fiber has no exclusion core')
    for j in tuple(core):
        reduced=[a for a in core if a!=j]
        if not meet(reduced):core=reduced
    if not core or meet(core)or any(not meet([a for a in core if a!=j])for j in core):
        raise ValueError('exact irredundant empty-intersection core replay failed')
    return core


def synthesize_projected_care_atoms(features,atoms,outputs,carry_bits,input_words,*,input_count,
        joint_phase=True,phase_hint=None,label_hint=None,seconds=60,coverage_batch=32,
        maximum_iterations=2000,maximum_clauses=2000000,maximum_literals=20000000,
        progress=None,clause_stream=None,compatibility_blocks=False,compatibility_seed_pairs=(),maximum_seed_blocks=128):
    from pysat.solvers import Solver
    features=np.asarray(features);atoms=tuple(atoms);cases=len(carry_bits);M=len(atoms)
    if(features.ndim!=2 or features.shape[0]!=cases or len(input_words)!=cases or not 1<=cases<=2048
            or not np.issubdtype(features.dtype,np.integer)or np.any(features<0)or np.any(features>255)
            or not 1<=outputs<=8 or not 0<=input_count<=64 or any(type(w)is not int or not 0<=w<1<<input_count for w in input_words)
            or any(type(v)is not int or v not in(0,1)for v in carry_bits)):
        raise ValueError('bounded literal care data and counted outputs required')
    for atom in atoms:
        if(not 0<=atom.feature<features.shape[1]or not atom.output_axes or len(set(atom.output_axes))!=len(atom.output_axes)
                or any(not 0<=i<outputs for i in atom.output_axes)or np.max(features[:,atom.feature])>=len(atom.local_zero_masks)
                or any(type(mask)is not int or not 0<=mask<1<<(1<<len(atom.output_axes))for mask in atom.local_zero_masks)):
            raise ValueError('actual bounded local masks and output placements required')
    phase_hint=tuple(phase_hint or(0,)*(input_count+1))
    if len(phase_hint)!=input_count+1 or any(type(v)is not int or v not in(0,1)for v in phase_hint):raise ValueError('complete exact affine phase required')
    started=time.monotonic();deadline=started+seconds;next_var=M;clauses=0;literals=0;coverage=0;core_cuts=[];trace=[]
    solver=Solver(name='g4');solution=None;last_model=None;seen_coverage=set();seen_cores=set()
    def variable():
        nonlocal next_var
        next_var+=1;return next_var
    def add(clause):
        nonlocal clauses,literals
        clause=list(map(int,clause));solver.add_clause(clause);clauses+=1;literals+=len(clause)
        if clause_stream is not None:clause_stream.write(' '.join(map(str,clause))+' 0\n')
    def parity_equation(values,rhs):
        current=values[0]
        for value in values[1:]:
            out=variable()
            for clause in((current,value,-out),(-current,-value,-out),(-current,value,out),(current,-value,out)):add(clause)
            current=out
        add([current if rhs else-current])
    phases=[variable()for _ in range(input_count+1)]if joint_phase else[];targets=[variable()for _ in range(cases)]
    grouped={}
    for j,atom in enumerate(atoms):grouped.setdefault((atom.feature,atom.output_axes),[]).append(j)
    groups=list(grouped.items());helpers={}
    compatibility=None
    if compatibility_blocks:
        from compiler.relation_atom_compatibility import RelationAtomCompatibility
        compatibility=RelationAtomCompatibility(features,atoms)
    def cover_literals(i,y):
        result=[]
        for gid,((feature,axes),members)in enumerate(groups):
            pattern=int(features[i,feature]);local=sum((y>>axis&1)<<j for j,axis in enumerate(axes));key=(gid,pattern,local)
            if key not in helpers:
                positive=[j+1 for j in members if not atoms[j].local_zero_masks[pattern]>>local&1]
                if len(positive)<2:helpers[key]=positive[0]if positive else 0
                else:
                    helper=variable();add([-helper,*positive]);helpers[key]=helper
            if helpers[key]:result.append(helpers[key])
        return result
    all_codes=(1<<(1<<outputs))-1
    parity_masks=[sum(1<<y for y in range(1<<outputs)if y.bit_count()%2==p)for p in(0,1)]
    def zero_mask(j,i):
        atom=atoms[j]
        return lifted_output_mask(outputs,atom.output_axes,atom.local_zero_masks[int(features[i,atom.feature])])
    try:
        for i in range(cases):
            if joint_phase:
                parity_equation([phases[0],*(phases[j+1]for j in range(input_count)if input_words[i]>>j&1),targets[i]],carry_bits[i])
            else:
                target=carry_bits[i]^phase_hint[0]
                for j,p in enumerate(phase_hint[1:]):target^=p*(input_words[i]>>j&1)
                add([targets[i]if target else-targets[i]])
        if compatibility is not None:
            for a,b in compatibility_seed_pairs:
                if len(compatibility.emitted)>=maximum_seed_blocks:break
                if not 0<=a<M or not 0<=b<M:raise ValueError('actual source-bound atom pair required')
                compatibility.compile(a,b,add,variable,deadline=deadline,remaining_literals=maximum_literals-literals)
        solver.set_phases([-j for j in range(1,M+1)]+[v if p else-v for v,p in zip(phases,phase_hint)])
        status='iteration_limit_NOT_infeasibility';verified=None
        for iteration in range(maximum_iterations):
            if time.monotonic()>=deadline:status='deadline_NOT_infeasibility';break
            if clauses>=maximum_clauses or literals>=maximum_literals:status='clause_memory_guard_NOT_infeasibility';break
            while True:
                solver.conf_budget(5000);answer=solver.solve_limited()
                if answer is not None or time.monotonic()>=deadline:break
            if answer is None:status='SAT_deadline_NOT_infeasibility';break
            if not answer:status='scoped_catalog_UNSAT_solver_status_NOT_independent_certificate';break
            model={v for v in solver.get_model()if v>0};selected=[j for j in range(M)if j+1 in model]
            phase=tuple(int(v in model)for v in phases)if joint_phase else phase_hint
            chosen=[];bad_coverage=[];bad_cores=[]
            for i in range(cases):
                target=carry_bits[i]^phase[0]
                for j,p in enumerate(phase[1:]):target^=p*(input_words[i]>>j&1)
                if int(targets[i]in model)!=target:raise ValueError('shared affine parity identity failed')
                masks=[zero_mask(j,i)for j in selected];zero=all_codes
                for mask in masks:zero&=mask
                correct=zero&parity_masks[target]
                chosen.append((correct&-correct).bit_length()-1 if correct else None)
                if not correct and len(bad_cores)<coverage_batch:
                    # If NO output is possible,the conflict is independent of
                    # affine phase. Guarding that same selector core by each
                    # care row's target bit needlessly relearns it thousands
                    # of times. Only parity-specific conflicts need a guard.
                    forbidden=None if not zero else target
                    core=tuple(selected[j]for j in minimal_empty_core(masks,all_codes if forbidden is None else parity_masks[target]))
                    bad_cores.append((i,forbidden,core))
                wrong=zero&parity_masks[1-target]
                if wrong and len(bad_coverage)<coverage_batch:bad_coverage.append((i,(wrong&-wrong).bit_length()-1))
                if len(bad_cores)>=coverage_batch and len(bad_coverage)>=coverage_batch:break
            last_model=dict(selected_atoms=selected,affine_phase=phase)
            row=dict(iteration=iteration,selected_atoms=len(selected),coverage_clauses=coverage,core_cuts=len(core_cuts),
                new_wrong_parity_rows=len(bad_coverage),new_empty_correct_fibers=len(bad_cores),clauses=clauses,literals=literals,seconds=time.monotonic()-started)
            trace.append(row)
            if progress is not None:progress(dict(stage='projected_separation',trace=row,last_model=last_model))
            if not bad_coverage and not bad_cores:
                if len(chosen)!=cases or any(y is None for y in chosen):raise ValueError('incomplete projected positive witness')
                solution=dict(**last_model,labels=chosen)
                verified=verify_sparse_solution(features,atoms,outputs,carry_bits,input_words,selected,chosen,phase)
                status='verified_projected_ANY_atom_solution_REQUIRES_global_compilation';break
            pending=set()
            for i,target,core in bad_cores:
                guard=0 if target is None else(targets[i]if target==0 else-targets[i]);key=(guard,core)
                if key in pending:continue
                if key in seen_cores:raise ValueError('a satisfied projected core clause still has an empty correct fiber')
                pending.add(key);seen_cores.add(key);add([*([guard]if guard else[]),*(-(j+1)for j in core)])
                core_cuts.append(dict(care_row=i,forbidden_target_parity=target,atom_indices=core))
                if compatibility is not None and target is None and len(core)==2:
                    block=compatibility.compile(*core,add,variable,deadline=deadline,remaining_literals=maximum_literals-literals)
                    if block is not None:
                        A=block['atom_indices_A'];B=block['atom_indices_B'];a,b=core
                        if a not in A or b not in B:a,b=b,a
                        if not block['incompatible_columns_by_row'][A.index(a)]>>B.index(b)&1:
                            raise ValueError('overlap projection failed to recognize an exact pair core')
            for i,y in bad_coverage:
                if(i,y)in seen_coverage:raise ValueError('a satisfied coverage clause still leaves a wrong zero')
                seen_coverage.add((i,y));add([targets[i]if y.bit_count()%2 else-targets[i],*cover_literals(i,y)]);coverage+=1
            if clause_stream is not None:clause_stream.flush()
        result=dict(status=status,scoped_only=True,atoms=M,care_rows=cases,counted_outputs=outputs,
            joint_affine_phase=joint_phase,SAT_variables=next_var,SAT_label_variables=0,
            existential_output_fibers_projected_exactly=True,SAT_clauses=clauses,SAT_literals=literals,
            compatibility_clauses=0,coverage_clauses=coverage,exact_empty_fiber_core_cuts=core_cuts,
            trace=trace,last_model=last_model,verification=verified,seconds=time.monotonic()-started,
            SAT_variables_NOT_QUBO_auxiliaries=True,uniform_compiler_or_global_optimality_NOT_claimed=True)
        if compatibility is not None:result['exact_pair_compatibility_blocks']=list(compatibility.emitted.values())
        if solution is not None:result['solution']=solution
        return result
    finally:solver.delete()
