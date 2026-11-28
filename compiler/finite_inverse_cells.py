"""Small solver-free inverse cells with explicit, finite arithmetic proofs.

These are individual technology cells, not a uniform all-prime or all-width
inverse compiler. Counts exclude adapters, ranges, and minor embeddings.
"""
from itertools import combinations
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,scaled_target


PENTAGON_ORDER=(0,1,2,4,3)


def pentagon_relation_coefficients():
    """Q = |S|(|S|+1)/2 - 3 * edges_C5(S), with max|Qij|=2.

    For 0<|S|<5 an induced proper subset has at most |S|-1 cycle edges.
    Hence Q >= (|S|-2)(|S|-3)/2 >= 0 for integral |S|. Empty and full
    subsets also have energy zero. The other zeros are the five cycle
    edges and their five complementary triples: twelve states in total.
    """
    cycle={tuple(sorted((PENTAGON_ORDER[i],PENTAGON_ORDER[(i+1)%5])))for i in range(5)}
    pairs={pair:-2 if pair in cycle else 1 for pair in combinations(range(5),2)}
    return tuple(_zero_auxiliary_vector(0,[1]*5,pairs))


def pentagon_inverse13_leaf():
    """Compile the verified five-bit, maxQ2 unit-inverse cell modulo13.

    x=3+12b0+2b1+10b2+4b3+5b4,
    y=9+7b0+7b1+4b2+8b3+8b4 (both modulo13).
    Empty plus five cycle edges yield six opposite-pair representatives;
    complements negate both outputs and supply the remaining six units.
    """
    leaf=dict(modulus=13,target=1,variables=5,auxiliary_bits=0,source_variables=10,
        source_variable_count_meaning='equivalent disjoint COPY roles; adapters excluded',
        left_offset=3,right_offset=9,left_weights=(12,2,10,4,5),right_weights=(7,7,4,8,8),
        coefficients=pentagon_relation_coefficients(),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type='finite_solver_free_pentagon_unit13_cell',pentagon_cycle_order=PENTAGON_ORDER,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False,
        binary_modulo_adapter_cost_included=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf


UNIT23_ROOT_NUMERATORS=(
    (0,1,1,-1,0,0,0,0,0,0,0),
    (1,0,-1,1,0,0,-1,0,0,0,0),
    (0,0,0,0,0,2,0,1,-1,0,-1),
    (0,0,0,-1,1,0,0,0,-1,1,1),
    (0,1,0,0,1,0,-1,1,-1,0,0),
    (-1,-1,0,0,0,1,1,0,1,1,0),
    (1,0,-1,1,0,1,-1,0,0,0,-1),
    (0,1,0,0,-1,1,1,1,0,-1,-1),
    (0,1,0,0,1,1,-1,1,-1,0,-1),
    (1,1,1,-1,-1,-1,0,-1,1,0,0),
    (2,0,-1,-1,-1,1,1,0,-1,-1,0),
    (1,-2,-1,-1,0,1,1,-1,0,1,1))
UNIT23_ROOT_WEIGHTS=(1,1,1,2,1,1,1,1,1,1,1,1)


def affine_root_inverse23_coefficients():
    """Q = sum_i w_i*t_i*(t_i-1)/4, with integer affine t_i.

    Every summand is nonnegative for ALL integer t_i, not only for bits.
    Expand t_i*(t_i-1)/2 integrally, then divide their weighted sum by2.
    The final coefficients are integral and have maximum magnitude2.
    This is a finite explicit cell, NOT a uniform all-prime recurrence.
    """
    n=10;total=[0]*(1+n+n*(n-1)//2)
    for weight,root in zip(UNIT23_ROOT_WEIGHTS,UNIT23_ROOT_NUMERATORS):
        c,*a=root
        q=_zero_auxiliary_vector(c*(c-1)//2,
            [v*(v+2*c-1)//2 for v in a],
            {(i,j):a[i]*a[j]for i,j in combinations(range(n),2)})
        total=[old+weight*value for old,value in zip(total,q)]
    if any(value%2 for value in total):raise AssertionError('root-network normalization lost integrality')
    coefficients=tuple(value//2 for value in total)
    if max(map(abs,coefficients))!=2:raise AssertionError('finite23 root-network coefficient bound changed')
    return coefficients


def affine_root_inverse23_leaf(unit_target=1):
    """Compile the exact ten-bit/Q2 modulo23 inverse cell without a solver.

    Completeness is a finite1024-state proof. All22 unit targets use the
    same energy and scale the right affine decoder. Adapters are excluded.
    """
    if type(unit_target)is not int or not 1<=unit_target<23:
        raise ValueError('unit target1 through22 required')
    leaf=dict(modulus=23,target=1,variables=10,auxiliary_bits=0,source_variables=18,
        source_variable_count_meaning='equivalent disjoint COPY roles; adapters excluded',
        left_offset=15,left_weights=(15,15,8,8,11,18,14,16,16,10),
        right_offset=22,right_weights=(18,6,12,13,1,2,0,21,0,21),
        coefficients=affine_root_inverse23_coefficients(),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type='finite_solver_free_weighted_affine_root_unit23_cell',
        integer_affine_root_numerators=UNIT23_ROOT_NUMERATORS,
        integer_affine_root_weights=UNIT23_ROOT_WEIGHTS,
        integer_affine_root_product_divisor=4,
        coefficient_solver_used=False,uniform_linear_recurrence_proved=False,
        global_minimality_proved=False,binary_modulo_adapter_cost_included=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return scaled_target(leaf,unit_target)
