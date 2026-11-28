"""Portable rank lower bounds for an affine GF2 matrix solution space.

Find T such that K*T is symmetric for every matrix K in the homogeneous
measurement kernel. Then B=X*T+(X*T)^t is fixed on the affine space and
rank(X)>=rank(B)/2. Exact scalar replay, no SAT decision is trusted.
The chosen symmetrizer need not give the strongest possible lower bound.
"""
from itertools import combinations
from compiler.two_count_clique_linearization import linear_family
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def _rows(word,a,b):
    mask=(1 << b)-1
    return [word >> (i*b)&mask for i in range(a)]


def _symmetrized(X,T,a,b):
    x=_rows(X,a,b);t=_rows(T,b,a)
    product=[]
    for row in x:
        value=0
        for j in range(b):
            if row >> j & 1:value^=t[j]
        product.append(value)
    return [product[i]^sum(((product[j] >> i)&1) << j for j in range(a)) for i in range(a)]


def verify(columns,target,a,b,T):
    if (not 1 <= a <= 13 or not 1 <= b <= 47 or a*b>512 or len(columns)!=a*b
            or type(T) is not int or not 0 <= T < 1 << (a*b)):
        raise ValueError('bounded exact matrix measurement and symmetrizer required')
    family=linear_family(columns,target)
    if family is None:raise ValueError('affine matrix measurement must be consistent')
    point,kernel=family
    for K in kernel:
        if any(_symmetrized(K,T,a,b)):
            raise ValueError('symmetrizer fails a literal measurement-kernel direction')
    B=_symmetrized(point,T,a,b);rank=len(BinarySpan(tuple(B)).basis)
    if rank%2:raise ValueError('alternating GF2 matrix must have even rank')
    return dict(rank_lower_bound=rank//2,fixed_alternating_matrix_rows=B,
        alternating_rank=rank,homogeneous_kernel_dimension=len(kernel),
        all_literal_kernel_directions_replayed=True)


def discover(columns,target,a,b):
    if not 1 <= a <= 13 or not 1 <= b <= 47 or a*b>512 or len(columns)!=a*b:
        raise ValueError('bounded exact symmetrizer search required')
    family=linear_family(columns,target)
    if family is None:raise ValueError('affine matrix measurement must be consistent')
    point,kernel=family
    constraints=[]
    for K in kernel:
        rows=_rows(K,a,b)
        for i,h in combinations(range(a),2):
            equation=0
            for j in range(b):
                if rows[i] >> j & 1:equation^=1 << (j*a+h)
                if rows[h] >> j & 1:equation^=1 << (j*a+i)
            if equation:constraints.append(equation)
    independent=[v[0] for v in BinarySpan(tuple(constraints)).basis.values()]
    transpose=[sum(((r >> j)&1) << i for i,r in enumerate(independent)) for j in range(a*b)]
    _,space=linear_family(transpose,0)
    best=dict(symmetrizer=0,**verify(columns,target,a,b,0))
    candidates=[0]
    if len(space)<=12:
        for v in space:candidates.extend(x^v for x in tuple(candidates))
    else:
        # A bounded candidate bank, NOT an exhaustive max-rank assertion.
        seeds=space[:64];candidates.extend(seeds)
        candidates.extend(u^v for u,v in combinations(seeds,2))
    for T in candidates:
        B=_symmetrized(point,T,a,b);rank=len(BinarySpan(tuple(B)).basis)
        if rank>best['alternating_rank']:
            best=dict(symmetrizer=T,**verify(columns,target,a,b,T))
            if rank==2*(a//2):break
    return dict(best,symmetrizer_space_dimension=len(space),
        rank_lower_bound_is_exactly_verified=True,
        maximal_possible_lower_bound_NOT_claimed=True)
