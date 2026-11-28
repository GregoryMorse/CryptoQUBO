"""Solver-free two-state elimination followed by one technology-cell replacement.

Arithmetic readouts are recovered simultaneously, not assumed from energy
decimation. The technology cells below have explicit nonnegative quadratic
graph penalties; adding one preserves the exact projected ground states.
"""
from itertools import combinations
import math
import numpy as np
from compiler.exact_local_min_projection import eliminate,eliminate_block
from compiler.dyadic_affine_cell_fit import prepare,fit
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def gate_penalty(variables,inputs,kind,flips):
    """Output is coordinate variables; input NOTs are exact substitutions."""
    size=len(inputs)
    if kind=='AND'and size==2:
        q=_zero_auxiliary_vector(0,[0,0,3],{(0,1):1,(0,2):-2,(1,2):-2})
    elif kind=='MAJ'and size==3:
        q=_zero_auxiliary_vector(0,[0,0,0,3],{(i,j):1 for i,j in combinations(range(3),2)}|{(i,3):-2 for i in range(3)})
    else:raise ValueError('explicit verified AND2 or MAJ3 technology cell required')
    aliases=[(i,flips>>j&1,1-2*(flips>>j&1))for j,i in enumerate(inputs)]+[(variables,0,1)]
    return restrict_coefficients(q,aliases,variables+1)


def palette(bits,*,affine_equivalence_pruned=False):
    n=bits.shape[1]
    for size,kind in((2,'AND'),(3,'MAJ')):
        for inputs in combinations(range(n),size):
            # Input-negated AND/MAJ columns differ from the unnegated
            # column only by sign and an integer affine input expression.
            # They give the same arithmetic readout span. This pruning is
            # for feasibility, not a claim about raw coefficient optima.
            for flips in range(1 if affine_equivalence_pruned else 4):
                cols=[bits[:,i]^(flips>>j&1)for j,i in enumerate(inputs)]
                value=cols[0]&cols[1]if kind=='AND'else(cols[0]+cols[1]+cols[2]>=2).astype(np.int64)
                yield dict(kind=kind,inputs=list(inputs),flips=flips),value


def prepare_projection(parent,axes,*,joint=False):
    if not 2<=len(axes)<=4 or len(set(axes))!=len(axes):raise ValueError('two to four distinct source state coordinates required')
    n,m=parent['variables'],parent['modulus'];kept=list(range(n));energy=parent['coefficients'];steps=[]
    if joint:
        projection=eliminate_block(energy,n,axes);steps.append(projection)
        if projection['coefficients']is None:return dict(status='exact_JOINT_energy_minimum_NOT_quadratic')
        energy=projection['coefficients'];kept=projection['retained_source_coordinates']
    else:
        for axis in axes:
            projection=eliminate(energy,len(kept),kept.index(axis));steps.append(projection)
            if projection['coefficients']is None:return dict(status=f'exact_energy_minimum_step{len(steps)}_NOT_quadratic')
            energy=projection['coefficients'];kept=[kept[j]for j in projection['retained_source_coordinates']]
    arithmetic=_prepare_retained_readouts(parent,kept)
    if arithmetic['status']!='exact_arithmetic_projection_prepared':return arithmetic
    return dict(arithmetic,status='exact_energy_and_affine_quotient_prepared',eliminations=steps,energy_coefficients=energy,
                energy_feasibility_NOT_established=False)


def prepare_arithmetic_projection(parent,axes):
    """Preserve all original operand labels WITHOUT restricting the new energy.

    A nonquadratic minimum of the old energy does not exclude a DIFFERENT
    quadratic separator on the projected coordinates. This routine makes
    no energy-feasibility assertion and supplies no fake zero polynomial.
    """
    n=parent['variables']
    if not 2<=len(axes)<=4 or len(set(axes))!=len(axes)or any(type(i)is not int or not 0<=i<n for i in axes):
        raise ValueError('two to four distinct source coordinate indices required')
    return _prepare_retained_readouts(parent,[i for i in range(n)if i not in axes])


def _prepare_retained_readouts(parent,kept):
    m=parent['modulus'];labels={}
    for word in parent['verification']['all_zero_words']:
        new=sum((word>>i&1)<<j for j,i in enumerate(kept))
        pair=tuple((parent[s+'_offset']+sum(v*(word>>i&1)for i,v in enumerate(parent[s+'_weights'])))%m for s in('left','right'))
        if new in labels and labels[new]!=pair:return dict(status='projected_zero_loses_distinct_original_unit_labels')
        labels[new]=pair
    words=sorted(labels);bits=np.asarray([[(w>>i)&1 for i in range(len(kept))]for w in words],dtype=np.int64)
    matrix=np.column_stack((np.ones(len(words),dtype=np.int64),bits));targets=np.asarray([labels[w]for w in words],dtype=np.int64)
    try:prepared=prepare(matrix,targets,m)
    except ValueError as exc:return dict(status='affine_basis_needs_separate_torsion_profile',reason=str(exc))
    return dict(status='exact_arithmetic_projection_prepared',kept=kept,words=words,bits=bits,
                prepared=prepared,energy_feasibility_NOT_established=True)


def candidate(parent,projection,answer,gate=None,truth=None):
    return candidate_cells(parent,projection,answer['base_coefficients'],
        [answer['new_column_coefficients']]if gate is not None else[],
        [gate]if gate is not None else[],[truth]if gate is not None else[])


def candidate_cells(parent,projection,base_coefficients,extra_coefficients,gates,truths):
    m=parent['modulus'];base=projection['bits'].shape[1]
    C=np.asarray(base_coefficients,dtype=np.int64)
    coefficients=projection['energy_coefficients']
    if len(gates)!=len(truths)or len(gates)!=len(extra_coefficients):raise ValueError('one truth and decoder column per technology cell required')
    for j,gate in enumerate(gates):
        c,L,P=_zero_auxiliary_terms(coefficients,base+j)
        coefficients=_zero_auxiliary_vector(c,[*L,0],P)
        gadget=gate_penalty(base+j,gate['inputs'],gate['kind'],gate['flips'])
        coefficients=[int(x+y)for x,y in zip(coefficients,gadget)]
    divisor=math.gcd(*coefficients)or 1;coefficients=[int(v//divisor)for v in coefficients]
    L=C[1:,0].tolist();R=C[1:,1].tolist();words=projection['words']
    for j,(extra,truth)in enumerate(zip(extra_coefficients,truths)):
        L.append(int(extra[0]));R.append(int(extra[1]));words=[w|(int(v)<<(base+j))for w,v in zip(words,truth)]
    n=base+len(gates)
    return dict(modulus=m,target=1,variables=n,auxiliary_bits=sum(not a and not b for a,b in zip(L,R)),
        left_offset=int(C[0,0]),left_weights=L,right_offset=int(C[0,1]),right_weights=R,coefficients=coefficients,
        mapped_source_zero_words=sorted(words),separator_required_zero_words_before_final_complement=sorted(words),
        construction_type='two_exact_local_energy_minima_plus_one_arithmetic_readout_technology_cell',
        exact_minimum_certificates=projection['eliminations'],replacement_cells=gates,
        original_retained_coordinates=projection['kept'],coefficient_solver_used=False,
        source_polynomial_restriction_claimed=False,uniform_linear_recurrence_proved=False,global_minimality_proved=False)
