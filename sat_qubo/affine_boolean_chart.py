"""Exact finite interpolation of integer-affine Boolean coordinates.

This describes functions on a supplied finite chart, not arbitrary Boolean
functions, not ALL transversals, and not a modulus-lift constructor. Full
affine rank is necessary: otherwise unbounded affine identities remain.
"""
from __future__ import annotations


def integer_affine_boolean_forms(bits, *, maximum_width=10):
    """Enumerate EVERY integer-affine f=c+sum(a_i*x_i) Boolean on these rows.

    Select b+1 independent [1,x] rows. Their binary output assignments determine
    the coefficients uniquely by exact interpolation. Enumerating 2**(b+1)
    assignments is complete; divisibility and the remaining rows are checked
    with integer arithmetic. This bound does not require a coefficient bound.
    The truth table of the ambient cube is never allocated.
    """
    import numpy as np
    from sympy import Matrix
    data=np.asarray(bits)
    if data.ndim!=2 or not 1<=data.shape[1]<=maximum_width or maximum_width not in (6,10,12):
        raise ValueError('finite nonempty Boolean chart with width at most the explicit budget (<=12) required')
    if not len(data) or not np.all((data==0)|(data==1)):
        raise ValueError('nonempty Boolean rows required')
    data=np.unique(data.astype(np.int64),axis=0);width=data.shape[1]
    rows=np.column_stack((np.ones(len(data),dtype=np.int64),data))
    matrix=Matrix(rows.tolist());pivots=matrix.T.rref()[1]
    if len(pivots)!=width+1:
        raise ValueError('full affine rank required; affine identities need a separate elimination lane')
    independent=matrix[list(pivots),:];determinant=int(independent.det())
    adjugate=np.asarray(independent.adjugate().tolist(),dtype=np.int64)
    if np.max(np.abs(adjugate),initial=0)>10**6:
        raise ValueError('exact interpolation exceeds finite integer arithmetic budget')
    truth_words=np.arange(1<<(width+1),dtype=np.uint64)
    assignments=((truth_words[:,None]>>np.arange(width+1,dtype=np.uint64))&1).astype(np.int64)
    numerators=assignments@adjugate.T
    integral=np.all(numerators%determinant==0,axis=1)
    coefficient_rows=numerators[integral]//determinant
    values=coefficient_rows@rows.T
    boolean=np.all((values==0)|(values==1),axis=1)
    forms=sorted({tuple(map(int,row)) for row in coefficient_rows[boolean]})
    proof=dict(format='cryptoqubo.exact-affine-boolean-interpolation.v1',
        width=width,distinct_source_rows=len(data),exact_affine_rank=width+1,
        independent_row_indices=list(map(int,pivots)),independent_rows=rows[list(pivots)].tolist(),
        determinant=determinant,enumerated_binary_output_assignments=1<<(width+1),
        integral_interpolations=int(integral.sum()),integer_boolean_forms=len(forms),
        all_integer_affine_forms_on_supplied_chart_enumerated=True,
        coefficient_bound_assumed=False,coefficient_solver_used=False,
        all_semantic_transversals_enumerated=False,uniform_width_recurrence_proved=False)
    return forms,proof


def unimodular_single_coordinate_forms(bits,*,maximum_width=10):
    """All nontrivial one-coordinate replacements with a unit integer pivot.

    Complement a form with pivot -1 to give pivot +1. Its inverse is integer,
    permitting the certified QUBO integer-domain pullback. Other coefficients
    may be any integer; no unproved restriction to +/-1 is made.
    """
    forms,proof=integer_affine_boolean_forms(bits,maximum_width=maximum_width);changes=set()
    for offset,*coefficients in forms:
        for node,pivot in enumerate(coefficients):
            if abs(pivot)!=1:continue
            adjusted=coefficients if pivot==1 else [-a for a in coefficients]
            constant=offset if pivot==1 else 1-offset
            indices=tuple(i for i,a in enumerate(adjusted) if i!=node and a)
            if not indices:continue
            changes.add((node,indices,tuple(adjusted[i] for i in indices),constant))
    proof.update(nontrivial_unimodular_single_coordinate_changes=len(changes),
        scope='Complete on this fixed supplied raw-zero chart, not all valid radix charts or all QUBOs')
    return sorted(changes),proof
