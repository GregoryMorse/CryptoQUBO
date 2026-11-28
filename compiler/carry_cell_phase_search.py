"""Exact GF2 phase search for parallel or cascaded AND/majority carry cells.

The truth table is a specified source zero chart. This is arithmetic circuit
recognition,not QUBO feasibility and not an all-width recurrence theorem.
"""
from itertools import combinations
import time


def linear_basis(columns):
    basis={}
    for i,value in enumerate(columns):
        phase=1<<i
        while value:
            pivot=value.bit_length()-1
            if pivot not in basis:basis[pivot]=(value,phase);break
            row,mask=basis[pivot];value^=row;phase^=mask
    return basis


def reduce_phase(value,basis):
    phase=0
    for pivot,(row,mask)in sorted(basis.items(),reverse=True):
        if value>>pivot&1:value^=row;phase^=mask
    return value,phase


def truth(kind,values):
    if kind=='and2':return values[0]&values[1]
    if kind=='maj3':
        a,b,c=values;return(a&b)|(a&c)|(b&c)
    raise ValueError('reviewed two/three-input cells only')


def first_cells(columns,all_rows):
    seen={}
    for kind,arity in(('and2',2),('maj3',3)):
        for axes in combinations(range(len(columns)),arity):
            for flip in range(1<<arity):
                f=truth(kind,[columns[i]^(all_rows if flip>>j&1 else 0)for j,i in enumerate(axes)])
                if f not in seen:seen[f]=dict(kind=kind,axes=list(axes),input_flip_mask=flip)
    return seen


def search(columns,carry,row_count,seconds=45,maximum_saved=64):
    n=len(columns);all_rows=(1<<row_count)-1;began=time.monotonic();basis=linear_basis(columns)
    if not 1<=row_count<=1024 or not 2<=n<=30:raise ValueError('bounded exact source table required')
    if reduce_phase(all_rows,basis)[0]:raise ValueError('a represented constant is required for free NOT normalization')
    target,linear=reduce_phase(carry,basis)
    if not target:return dict(status='carry_already_linear_on_source_chart',phase=linear,matches=[],complete=True)
    first=first_cells(columns,all_rows);pairs=list(combinations(range(n),2))
    old_pairs={(i,j):reduce_phase(columns[i]&columns[j],basis)[0]for i,j in pairs}
    matches=[];processed=0;total=0;complete=True
    items=list(first.items());buckets={};parallel=0
    for index,(value,description)in enumerate(items):
        buckets.setdefault(reduce_phase(value,basis)[0],[]).append(index)
    for i,(f,a)in enumerate(items):
        for j in buckets.get(target^reduce_phase(f,basis)[0],()):
            if j<=i:continue
            parallel+=1;g,b=items[j];residual,phase=reduce_phase(carry^f^g,basis)
            if residual:raise AssertionError('parallel-cell phase failed')
            if len(matches)<maximum_saved:
                matches.append(dict(architecture='parallel',first=a,second=b,
                    affine_weight_lift_mask=phase,
                    carry_equals_XOR_of_two_cell_outputs_and_parent_phase=True))
    total+=parallel
    for f,description in first.items():
        if time.monotonic()-began>seconds:complete=False;break
        processed+=1;f_residual=reduce_phase(f,basis)[0]
        products=[reduce_phase(f&c,basis)[0]for c in columns]
        choices=[('and2',(i,),products[i])for i in range(n)]
        choices.extend(('maj3',(i,j),products[i]^products[j]^old_pairs[i,j])for i,j in pairs)
        for kind,axes,base_residual in choices:
            if f_residual^base_residual==target:flip=0
            elif base_residual==target:flip=1
            else:continue
            total+=1
            if len(matches)>=maximum_saved:continue
            values=[columns[i]^(all_rows if flip>>j&1 else 0)for j,i in enumerate(axes)]+[f]
            second=truth(kind,values);residual,phase=reduce_phase(carry^f^second,basis)
            if residual:raise AssertionError('cascaded cell phase does not replay')
            matches.append(dict(architecture='cascade',first=description,second=dict(kind=kind,old_axes=list(axes),input_flip_mask=flip),
                affine_weight_lift_mask=phase,
                carry_equals_XOR_of_two_cell_outputs_and_parent_phase=True))
    return dict(status='two_cell_carry_candidates_REQUIRE_QUBO_construction'if matches else'no_parallel_or_cascaded_two_cell_circuit_found_on_source_chart',
        complete=complete,linear_rank=len(basis),unique_first_cell_truths=len(first),processed_first_cell_truths=processed,
        matched_circuits=total,parallel_circuits=parallel,cascaded_circuits=total-parallel,matches=matches,seconds=time.monotonic()-began,
        only_fixed_source_zero_chart_and_two_cell_architecture=True,
        QUBO_feasibility_or_uniform_linear_recurrence_NOT_proved=True)


def replay(match,columns,carry,row_count):
    all_rows=(1<<row_count)-1;a=match['first'];b=match['second']
    f=truth(a['kind'],[columns[i]^(all_rows if a['input_flip_mask']>>j&1 else 0)for j,i in enumerate(a['axes'])])
    if match.get('architecture','cascade')=='parallel':
        g=truth(b['kind'],[columns[i]^(all_rows if b['input_flip_mask']>>j&1 else 0)for j,i in enumerate(b['axes'])])
    else:
        g=truth(b['kind'],[columns[i]^(all_rows if b['input_flip_mask']>>j&1 else 0)for j,i in enumerate(b['old_axes'])]+[f])
    phase=0
    for i,column in enumerate(columns):
        if match['affine_weight_lift_mask']>>i&1:phase^=column
    if phase^f^g!=carry:raise ValueError('exact source carry identity failed')
    return True
