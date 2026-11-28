"""Joint ANY-output/affine-phase SAT over compact nonnegative relation cells.

Only explicitly supplied care rows exist in the master. Output labels,
shared affine phase,and cell selections are optimization variables,NOT
additional QUBO variables. Cell compatibility is activated lazily;wrong
parity rows give coverage clauses guarded by their current phase bit.
Every positive result is independently replayed with exact local masks.
Catalogue UNSAT is scoped to the supplied atoms and is not a global bound.
All bit/coordinate indices here are little-endian,unlike older atom APIs.
"""
from dataclasses import dataclass
from functools import lru_cache
import time
import numpy as np


@dataclass(frozen=True)
class SparseRelationAtom:
    feature: int
    output_axes: tuple[int,...]
    local_zero_masks: tuple[int,...]
    cell_id: int=-1


@lru_cache(maxsize=32768)
def lifted_output_mask(output_count,axes,local_mask):
    return sum(1<<code for code in range(1<<output_count)
        if local_mask>>sum((code>>axis&1)<<j for j,axis in enumerate(axes))&1)


def verify_sparse_solution(features,atoms,outputs,carry_bits,input_words,selected,labels,phase):
    cases=len(carry_bits);universe=(1<<(1<<outputs))-1;zeros=[]
    for i in range(cases):
        target=int(carry_bits[i])^int(phase[0])
        for j,p in enumerate(phase[1:]):target^=int(p)*(int(input_words[i])>>j&1)
        mask=universe
        for j in selected:
            atom=atoms[j];local=atom.local_zero_masks[int(features[i,atom.feature])]
            mask&=lifted_output_mask(outputs,atom.output_axes,local)
        if not mask>>int(labels[i])&1 or int(labels[i]).bit_count()%2!=target:
            raise ValueError('selected ANY witness violates a cell or actual affine carry')
        if any(code.bit_count()%2!=target for code in range(1<<outputs)if mask>>code&1):
            raise ValueError('a wrong-parity code remains zero')
        zeros.append(mask)
    return dict(all_explicit_care_groups_have_a_valid_zero=True,all_wrong_parity_codes_covered=True,
        care_groups=cases,care_output_assignments_checked=cases*(1<<outputs),zero_output_masks=zeros,
        additional_QUBO_variables_from_SAT_labels_or_phase=0)


def synthesize_sparse_care_atoms(features,atoms,outputs,carry_bits,input_words,*,input_count,
        joint_phase=True,phase_hint=None,label_hint=None,seconds=60,coverage_batch=32,
        maximum_iterations=1000,maximum_clauses=2000000,progress=None,clause_stream=None,
        compatibility_batch=256,eager_compatibility=False,factor_coverage=True,maximum_literals=20000000):
    from pysat.solvers import Solver
    features=np.asarray(features);atoms=tuple(atoms);cases=len(carry_bits)
    if(features.ndim!=2 or features.shape[0]!=cases or len(input_words)!=cases or not 1<=cases<=2048
            or not np.issubdtype(features.dtype,np.integer)or np.any(features<0)or np.any(features>255)
            or not 1<=outputs<=8 or not 0<=input_count<=64 or any(type(w)is not int or not 0<=w<1<<input_count for w in input_words)
            or any(type(v)is not int or v not in(0,1)for v in carry_bits)):
        raise ValueError('bounded explicit care rows,literal carry bits,and counted outputs required')
    features=features.astype(np.uint8)
    for atom in atoms:
        if(not 0<=atom.feature<features.shape[1]or not atom.output_axes or len(set(atom.output_axes))!=len(atom.output_axes)
                or any(not 0<=i<outputs for i in atom.output_axes)or np.max(features[:,atom.feature])>=len(atom.local_zero_masks)
                or any(type(mask)is not int or not 0<=mask<1<<(1<<len(atom.output_axes))for mask in atom.local_zero_masks)):
            raise ValueError('actual local cell table/feature/output placement required')
    phase_hint=tuple(phase_hint or(0,)*(input_count+1))
    if len(phase_hint)!=input_count+1 or any(type(p)is not int or p not in(0,1)for p in phase_hint):raise ValueError('complete affine phase hint required')
    if label_hint is not None and(len(label_hint)!=cases or any(type(y)is not int or not 0<=y<1<<outputs for y in label_hint)):
        raise ValueError('one bounded optional label phase hint per care row required')
    if type(compatibility_batch)is not int or compatibility_batch<1 or type(eager_compatibility)is not bool:
        raise ValueError('positive lazy compatibility batch and explicit eager-control flag required')
    started=time.monotonic();deadline=started+seconds;M=len(atoms);next_var=M
    def variable():
        nonlocal next_var
        next_var+=1;return next_var
    phases=[variable()for _ in range(input_count+1)]if joint_phase else[]
    targets=[variable()for _ in range(cases)];labels=[[variable()for _ in range(outputs)]for _ in range(cases)]
    clauses=0;literals=0;compatibility=0;coverage=0;activated=set();trace=[];solver=Solver(name='g4');last_model=None
    def add(clause):
        nonlocal clauses,literals
        clause=list(map(int,clause));solver.add_clause(clause);clauses+=1;literals+=len(clause)
        if clause_stream is not None:clause_stream.write(' '.join(map(str,clause))+' 0\n')
    def xor_output(a,b,c):
        for clause in((a,b,-c),(-a,-b,-c),(-a,b,c),(a,-b,c)):add(clause)
    def parity_equation(values,rhs):
        values=list(values)
        if not values:
            if rhs:add([])
            return
        current=values[0]
        for value in values[1:]:
            out=variable();xor_output(current,value,out);current=out
        add([current if rhs else-current])
    try:
        for i in range(cases):
            if joint_phase:
                active=[phases[0],*(phases[j+1]for j in range(input_count)if input_words[i]>>j&1),targets[i]]
                parity_equation(active,carry_bits[i])
            else:
                target=carry_bits[i]^phase_hint[0]
                for j,p in enumerate(phase_hint[1:]):target^=p*(input_words[i]>>j&1)
                add([targets[i]if target else-targets[i]])
            parity_equation([*labels[i],targets[i]],0)
        if not M:return dict(status='empty_scoped_atom_catalog',scoped_only=True,clauses=clauses)
        # Compact limb arrays let one wrong-row clause inspect every atom in C.
        max_patterns=max(len(a.local_zero_masks)for a in atoms);limbs=((1<<outputs)+63)//64
        tables=np.zeros((M,max_patterns,limbs),dtype=np.uint64);feature_ids=np.asarray([a.feature for a in atoms],dtype=np.intp)
        atom_indices=np.arange(M,dtype=np.intp)
        for j,atom in enumerate(atoms):
            for p,mask in enumerate(atom.local_zero_masks):
                full=lifted_output_mask(outputs,atom.output_axes,mask)
                for limb in range(limbs):tables[j,p,limb]=(full>>(64*limb))&((1<<64)-1)
        grouped={}
        for j,atom in enumerate(atoms):grouped.setdefault((atom.feature,atom.output_axes),[]).append(j)
        groups=list(grouped.items());cover_helpers={}
        def factored_positive_literals(i,y):
            result=[]
            for gid,((feature,axes),members)in enumerate(groups):
                pattern=int(features[i,feature]);local=sum((y>>axis&1)<<j for j,axis in enumerate(axes));key=(gid,pattern,local)
                if key not in cover_helpers:
                    positive=[j+1 for j in members if not atoms[j].local_zero_masks[pattern]>>local&1]
                    if len(positive)<2:cover_helpers[key]=positive[0]if positive else 0
                    else:
                        helper=variable();add([-helper,*positive]);cover_helpers[key]=helper
                if cover_helpers[key]:result.append(cover_helpers[key])
            return result
        hints=[-j for j in range(1,M+1)]
        if joint_phase:hints.extend(v if p else-v for v,p in zip(phases,phase_hint))
        if label_hint is not None:
            hints.extend(v if label_hint[i]>>k&1 else-v for i,row in enumerate(labels)for k,v in enumerate(row))
        solver.set_phases(hints);seen_coverage=set();seen_compatibility=set();all_codes=(1<<(1<<outputs))-1
        parity_masks=[sum(1<<y for y in range(1<<outputs)if y.bit_count()%2==p)for p in(0,1)]
        status='iteration_limit_NOT_infeasibility';witness=None
        for iteration in range(maximum_iterations):
            if time.monotonic()>=deadline:status='deadline_NOT_infeasibility';break
            if clauses>=maximum_clauses or literals>=maximum_literals:status='clause_memory_guard_NOT_infeasibility';break
            while True:
                solver.conf_budget(5000);answer=solver.solve_limited()
                if answer is not None or time.monotonic()>=deadline:break
            if answer is None:status='SAT_deadline_NOT_infeasibility';break
            if not answer:status='scoped_catalog_UNSAT_solver_status_NOT_independent_certificate';break
            model=set(literal for literal in solver.get_model()if literal>0);selected=[j for j in range(M)if j+1 in model]
            code=[sum(int(v in model)<<k for k,v in enumerate(row))for row in labels]
            phase=tuple(int(v in model)for v in phases)if joint_phase else phase_hint
            last_model=dict(selected_atoms=selected,labels=code,affine_phase=phase)
            fresh=[j for j in selected if j not in activated]if eager_compatibility else[]
            interrupted=False
            for j in fresh:
                atom=atoms[j];subset=atom.output_axes
                for i in range(cases):
                    if i%128==0 and(time.monotonic()>=deadline or clauses>=maximum_clauses):
                        interrupted=True;break
                    mask=atom.local_zero_masks[int(features[i,atom.feature])]
                    for local in range(1<<len(subset)):
                        if mask>>local&1:continue
                        add([-(j+1),*( -labels[i][axis]if local>>k&1 else labels[i][axis]for k,axis in enumerate(subset))]);compatibility+=1
                if interrupted:break
                activated.add(j)
            new_compatibility=0
            if not eager_compatibility:
                for j in selected:
                    atom=atoms[j];subset=atom.output_axes
                    for i in range(cases):
                        local=sum((code[i]>>axis&1)<<k for k,axis in enumerate(subset))
                        if atom.local_zero_masks[int(features[i,atom.feature])]>>local&1:continue
                        key=(j,i,local)
                        if key in seen_compatibility:raise ValueError('SAT model violates an existing compatibility clause')
                        seen_compatibility.add(key)
                        add([-(j+1),*(-labels[i][axis]if local>>k&1 else labels[i][axis]for k,axis in enumerate(subset))])
                        compatibility+=1;new_compatibility+=1;activated.add(j)
                        if new_compatibility>=compatibility_batch or clauses>=maximum_clauses:break
                    if new_compatibility>=compatibility_batch or clauses>=maximum_clauses:break
            row=dict(iteration=iteration,selected_atoms=len(selected),activated_atoms=len(activated),new_compatibility_clauses=new_compatibility,
                coverage_clauses=coverage,clauses=clauses,literals=literals,seconds=time.monotonic()-started)
            trace.append(row)
            if progress is not None:progress(dict(stage='activate'if fresh or new_compatibility else'separate',trace=row,last_model=last_model))
            if interrupted:
                status='activation_resource_guard_NOT_infeasibility';break
            bads=[]
            for i in range(cases):
                target=carry_bits[i]^phase[0]
                for k,p in enumerate(phase[1:]):target^=p*(input_words[i]>>k&1)
                if int(targets[i]in model)!=target or code[i].bit_count()%2!=target:raise ValueError('SAT affine parity encoding failed exact replay')
                zero=all_codes
                for j in selected:
                    atom=atoms[j];zero&=lifted_output_mask(outputs,atom.output_axes,atom.local_zero_masks[int(features[i,atom.feature])])
                if not zero>>code[i]&1 and not(fresh or new_compatibility):raise ValueError('activated cell compatibility encoding failed exact replay')
                wrong=zero&parity_masks[1-target]
                if wrong:
                    y=(wrong&-wrong).bit_length()-1;bads.append((i,y))
                    if len(bads)>=coverage_batch:break
            if not bads:
                if fresh or new_compatibility:continue
                witness=verify_sparse_solution(features,atoms,outputs,carry_bits,input_words,selected,code,phase)
                status='verified_sparse_care_ANY_atom_solution_REQUIRES_global_compilation';break
            for i,y in bads:
                key=(i,y)
                if key in seen_coverage:raise ValueError('satisfied guarded coverage clause still has an uncovered wrong word')
                seen_coverage.add(key)
                if factor_coverage:positive=factored_positive_literals(i,y)
                else:
                    patterns=features[i,feature_ids];values=tables[atom_indices,patterns,y//64]
                    positive=[int(j)+1 for j in np.flatnonzero(((values>>np.uint64(y%64))&np.uint64(1))==0)]
                guard=targets[i]if y.bit_count()%2 else-targets[i]
                add([guard,*positive]);coverage+=1
            if clause_stream is not None:clause_stream.flush()
        result=dict(status=status,scoped_only=True,atoms=M,care_rows=cases,counted_outputs=outputs,
            joint_affine_phase=joint_phase,SAT_variables=next_var,SAT_clauses=clauses,compatibility_clauses=compatibility,
            coverage_clauses=coverage,activated_atoms=sorted(activated),trace=trace,seconds=time.monotonic()-started,
            coverage_factored_by_actual_feature_and_output_placement=factor_coverage,
            coverage_helper_definitions=len(cover_helpers),SAT_literals=literals,
            compatibility_mode='whole_selected_atom_control'if eager_compatibility else'violated_current_labels_only',
            last_model=last_model,verification=witness,SAT_variables_NOT_QUBO_auxiliaries=True,
            uniform_compiler_or_global_optimality_NOT_claimed=True)
        if status.startswith('verified'):result['solution']=last_model
        return result
    finally:solver.delete()
