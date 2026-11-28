"""Read-only streamed next-carry geometry for bounded certified large leaves.

This does NOT enlarge any existing constructor/native-cube guard. Complete
zeros come from a freshly replayed typed proof, not trusted metadata. Packed
columns avoid materializing a dense native cube or feature matrix.
"""
import hashlib
import json
import time
from itertools import combinations
import numpy as np
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate, inverse_leaf_fingerprint


def quadratic_profile(B, labels):
    raw = np.asarray(B)
    target = np.asarray(labels)
    if (raw.ndim != 2 or raw.dtype.kind not in 'biu' or not 1 <= len(raw) <= 32768
            or not 1 <= raw.shape[1] <= 48 or np.any((raw != 0) & (raw != 1))
            or target.shape != (len(raw),) or target.dtype.kind not in 'biu'
            or np.any((target != 0) & (target != 1))):
        raise ValueError('bounded literal Boolean chart and carry labels required')
    B = raw.astype(np.int64, copy=False)
    n = B.shape[1]
    full = (1 << len(B))-1
    physical = list(map(pack, B.T))
    keys = [[], *[[i] for i in range(n)], *[list(p) for p in combinations(range(n), 2)]]
    columns = [full, *physical, *[physical[i]&physical[j] for i, j in combinations(range(n), 2)]]
    affine = BinarySpan(tuple(columns[:n+1]))
    space = BinarySpan(tuple(columns))
    truth = pack(target)
    residual, word = space.reduce(truth)
    result = dict(physical_variables=n, complete_care_rows=len(B), affine_rank=len(affine.basis),
        degree_at_most2_feature_rank=len(space.basis), degree_at_most2_feature_columns=len(columns),
        packed_column_bytes=(len(B)+7)//8, dense_native_cube_allocated=False,
        scope='QuadraticBooleancarryrepresentationonTHIScompletecertifiedchart,notallQUBOsorallparentcharts.')
    if not residual:
        replay = 0
        for i, col in enumerate(columns):
            if word >> i & 1:
                replay ^= col
        if replay != truth:
            raise ValueError('quadratic carry witness failed independent packed-column replay')
        result.update(status='next_carry_in_THIS_quadratic_care_span',
                      Boolean_polynomial_monomials=[keys[i] for i in range(len(keys)) if word >> i & 1])
    else:
        missing = residual.bit_length()-1
        dual = 1 << missing
        # Ascending pivot back-substitution constructs a row functional
        # annihilating the entire feature span, not a heuristic proxy.
        for pivot in sorted(space.basis):
            vector = space.basis[pivot][0]
            if (dual & vector).bit_count()%2:
                dual ^= 1 << pivot
        if any((dual & col).bit_count()%2 for col in columns) or (dual & truth).bit_count()%2 != 1:
            raise ValueError('exact separating row functional failed original feature/target replay')
        result.update(status='next_carry_OUTSIDE_THIS_quadratic_care_span',
            dual_row_indices=[i for i in range(len(B)) if dual >> i & 1],
            all_degree_at_most2_feature_moments_even=True, target_carry_moment_odd=True,
            independent_finite_row_trade_verified=True,
            excluded='ANYnumberofparallel0..3integer-affinecountbit1outputsplusphysicalaffinephase,onTHISchartONLY')
    return result


def certified_chart(leaf):
    """Fresh proof and integer replay; return a bounded chart, never a cube."""
    n, m = leaf['variables'], leaf['modulus']
    if (type(n) is not int or not 1 <= n <= 48 or type(m) is not int or not 4 <= m <= 65536
            or m & (m-1) or leaf['target'] != 1):
        raise ValueError('bounded certified dyadic leaf required for read-only next-carry profile')
    proof = verify_shared_leaf_certificate(leaf)
    zeros = proof['all_zero_words']
    if (len(zeros) != m//2 or len(zeros) > 32768 or len(set(zeros)) != len(zeros)
            or any(type(w) is not int or not 0 <= w < 1 << n for w in zeros)):
        raise ValueError('complete bounded unique inverse-unit chart required')
    words = np.asarray(zeros, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    if sum(map(abs, leaf['coefficients'])) >= 2**60:
        raise ValueError('exact sparse energy exceeds guarded int64 arithmetic')
    c, linear, pairs = _zero_auxiliary_terms(leaf['coefficients'], n)
    energy = c+B@np.asarray(linear, dtype=np.int64)
    for (i, j), value in pairs.items():
        if value:
            energy += value*B[:, i]*B[:, j]
    if np.any(energy):
        raise ValueError('fresh typed zero chart failed independent sparse energy replay')
    bounds = [abs(leaf[s+'_offset'])+sum(map(abs, leaf[s+'_weights'])) for s in ('left', 'right')]
    if max(bounds) >= 2**30 or bounds[0]*bounds[1] >= 2**60:
        raise ValueError('exact raw-decoder product exceeds guarded int64 arithmetic')
    L, R = [leaf[s+'_offset']+B@np.asarray(leaf[s+'_weights'], dtype=np.int64) for s in ('left', 'right')]
    if (np.any((L*R-1)%m) or np.any((L & 1) != 1) or np.any((R & 1) != 1)
            or len(set(map(int, L%m))) != m//2):
        raise ValueError('raw affine decoders do not replay complete inverse-unit arithmetic')
    carry = ((L*R-1)//m) & 1
    return dict(B=B, labels=carry, zeros=zeros, proof=proof, L=L, R=R)


def profile_leaf(leaf):
    started = time.monotonic()
    context = certified_chart(leaf)
    B, carry, zeros = (context[k] for k in ('B', 'labels', 'zeros'))
    m = leaf['modulus']
    result = quadratic_profile(B, carry)
    result.update(source_fingerprint=inverse_leaf_fingerprint(leaf), modulus=m, next_modulus=2*m,
        fresh_typed_proof_replayed=True, unique_complete_unit_pairs=m//2,
        zero_chart_sha256=hashlib.sha256(json.dumps(zeros, separators=(',', ':')).encode()).hexdigest(),
        carry_sha256=hashlib.sha256(np.packbits(carry.astype(np.uint8), bitorder='little').tobytes()).hexdigest(),
        seconds=time.monotonic()-started, existing_construction_guards_UNCHANGED=True,
        next_width_QUBO_NOT_constructed=True)
    return result
