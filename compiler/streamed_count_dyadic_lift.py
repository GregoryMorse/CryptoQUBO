"""Portable bounded count lift: at most48 parent/64 child coordinates.

The complete parent graph has at most16,384 rows; its child graph has at
most32,768. This explicit profile never enumerates a native child cube and
does not relax the old constructor. Integer adjacent-root nonnegativity and
unique count outputs make the listed graph complete, not merely sampled.
"""
import copy
from itertools import combinations
import numpy as np
from compiler.affine_count_circuit import expression
from compiler.butterfly_rewriter import program_for
from compiler.certified_cell_program import coefficients, verify_leaf_program
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint

PROOF_FORMAT = 'cryptoqubo.streamed-integer-count-dyadic-lift-proof.16384.v1'


def construct(parent, forms, phase):
    old, m = parent['variables'], parent['modulus']
    forms = tuple(tuple(f) for f in forms)
    if (type(old) is not int or not 1 <= old <= 48 or type(m) is not int
            or not 4 <= m <= 32768 or m & (m-1) or parent['target'] != 1
            or not 1 <= len(forms) <= 8 or old+len(forms)+1 > 64
            or any(len(f) != old+1 or any(type(x) is not int for x in f)
                   or sum(map(abs, f)) >= 2**20 for f in forms)
            or len(phase) != old+1 or any(type(x) is not int or x not in (0,1) for x in phase)):
        raise ValueError('explicit bounded streamed integer-count lift required')
    n = old+len(forms)+1
    program = copy.deepcopy(program_for(parent))
    program['variables'] = n
    fingerprint = inverse_leaf_fingerprint(parent)
    for j, f in enumerate(forms):
        program['atoms'].append(dict(id='streamed_count_lift:'+fingerprint[:24]+':'+str(j),
            kind='integer_root', form=expression(f[0], [*((i,v) for i,v in enumerate(f[1:]) if v), (old+j,-2)])))
    point = dict(modulus=2*m, target=1, variables=n, coefficients=coefficients(program),
        certified_cell_program=program,
        left_offset=(parent['left_offset']+m*phase[0])%(2*m),
        left_weights=[*(w+m*d for w,d in zip(parent['left_weights'],phase[1:])), *([m]*len(forms)), m],
        right_offset=parent['right_offset'], right_weights=[*parent['right_weights'], *([0]*len(forms)), m],
        parent_fingerprint=fingerprint, general_count_forms=[list(f) for f in forms],
        affine_high_lift_phase=list(phase), construction='certified_streamed_general_integer_count_dyadic_lift',
        interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
        uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    point['auxiliary_bits'] = sum(not a and not b for a,b in zip(point['left_weights'],point['right_weights']))
    return point


def attach(parent, child):
    from compiler.affine_port_lift_certificate import MATERIAL, KINDS
    anchor = {k:copy.deepcopy(parent[k]) for k in (*MATERIAL,*KINDS,'certified_cell_program') if k in parent}
    if not any(k in anchor for k in KINDS) and parent['variables'] > 24:
        raise ValueError('large streamed anchor needs an independently replayable typed proof')
    point = copy.deepcopy(child)
    point['affine_port_lift'] = dict(format=PROOF_FORMAT, parent=anchor,
        forms=copy.deepcopy(child['general_count_forms']), phase=copy.deepcopy(child['affine_high_lift_phase']))
    return point


def _energy(q, B):
    if any(type(v) is not int for v in q) or sum(map(abs,q)) >= 2**60:
        raise ValueError('bounded exact sparse energy required')
    n = B.shape[1]
    c, linear, pairs = _zero_auxiliary_terms(q,n)
    result = c+B@np.asarray(linear,dtype=np.int64)
    for (i,j),value in pairs.items():
        if value:
            result += value*B[:,i]*B[:,j]
    return result


def verify(leaf, *, deadline=None, proof_depth=0):
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
    payload = leaf['affine_port_lift']
    if (payload.get('format') != PROOF_FORMAT or type(proof_depth) is not int or not 0 <= proof_depth < 4
            or payload.get('coordinate_complement',0) or payload.get('post_transforms')):
        raise ValueError('bounded untransformed streamed typed proof required')
    parent = copy.deepcopy(payload['parent'])
    if parent['modulus']*2 != leaf['modulus'] or parent['variables'] >= leaf['variables']:
        raise ValueError('streamed typed parent must strictly halve modulus and shrink width')
    expected = construct(parent,payload['forms'],payload['phase'])
    if inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(leaf):
        raise ValueError('streamed polynomial or both affine readouts changed')
    if 'certified_cell_program' in leaf and leaf['certified_cell_program'] != expected['certified_cell_program']:
        raise ValueError('streamed positive-atom program changed')
    verify_leaf_program(expected)
    proof = verify_shared_leaf_certificate(parent,deadline=deadline,_proof_depth=proof_depth+1)
    zeros = proof['all_zero_words']
    old, n, m = parent['variables'],leaf['variables'],parent['modulus']
    if (len(zeros) != m//2 or len(zeros) > 16384 or len(set(zeros)) != len(zeros)
            or any(type(w) is not int or not 0 <= w < 1 << old for w in zeros)):
        raise ValueError('bounded complete unique parent unit chart required')
    words = np.asarray(zeros,dtype=np.uint64)
    B = ((words[:,None] >> np.arange(old,dtype=np.uint64))&1).astype(np.int64)
    if np.any(_energy(parent['coefficients'],B)):
        raise ValueError('fresh parent chart failed independent sparse energy replay')
    for side in ('left','right'):
        if abs(parent[side+'_offset'])+sum(map(abs,parent[side+'_weights'])) >= 2**30:
            raise ValueError('bounded raw decoder arithmetic required')
    L,R = [parent[s+'_offset']+B@np.asarray(parent[s+'_weights'],dtype=np.int64) for s in ('left','right')]
    if np.any((L*R-1)%m) or len(set(map(int,L%m))) != m//2 or np.any((L&1) != 1):
        raise ValueError('parent affine arithmetic failed complete original-unit replay')
    A = np.column_stack((np.ones(len(B),dtype=np.int64),B))
    forms = np.asarray(payload['forms'],dtype=np.int64)
    totals = A@forms.T
    if np.any((totals < 0)|(totals > 3)):
        raise ValueError('streamed count is outside0..3 on complete original care')
    carry = ((L*R-1)//m)&1
    phase = A@np.asarray(payload['phase'],dtype=np.int64)
    if np.any((phase+(totals//2).sum(axis=1)-carry)&1):
        raise ValueError('streamed counts and affine phase fail original raw-decoder carry')
    high = (totals//2).astype(np.uint64)
    extension = words.copy()
    for j in range(len(forms)):
        extension |= high[:,j] << np.uint64(old+j)
    child_words = np.concatenate((extension,extension | (np.uint64(1) << np.uint64(n-1))))
    if len(set(map(int,child_words))) != len(child_words) or len(child_words) > 32768:
        raise ValueError('streamed child graph repeated an extension or exceeded row budget')
    C = ((child_words[:,None] >> np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    x,y = [(leaf[s+'_offset']+C@np.asarray(leaf[s+'_weights'],dtype=np.int64))%leaf['modulus']
           for s in ('left','right')]
    if np.any(_energy(leaf['coefficients'],C)) or np.any(x*y%leaf['modulus'] != 1) or len(set(map(int,x))) != m:
        raise ValueError('streamed complete child graph failed energy or inverse-unit coverage')
    # A quadratic polynomial is determined by its values on weights0,1,2.
    points = [0,*(1 << i for i in range(n)),*((1 << i)|(1 << j) for i,j in combinations(range(n),2))]
    P = ((np.asarray(points,dtype=np.uint64)[:,None] >> np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    original = P[:,:old]
    actual = _energy(parent['coefficients'],original)
    S = np.column_stack((np.ones(len(P),dtype=np.int64),original))@forms.T-2*P[:,old:n-1]
    actual += (S*(S-1)//2).sum(axis=1)
    if not np.array_equal(_energy(leaf['coefficients'],P),actual):
        raise ValueError('independent streamed quadratic-basis identity failed')
    return dict(status='exact_streamed_integer_count_dyadic_lift_verified',
        all_zero_words=sorted(map(int,child_words)), unit_pairs=m,
        parent_fingerprint=inverse_leaf_fingerprint(parent), proof_depth=proof_depth,
        complete_parent_count_ranges_replayed=True, exact_raw_decoder_carry_replayed=True,
        globally_nonnegative_integer_root_sum_reconstructed=True,
        complete_zero_chart_by_unique_new_count_digits=True,
        independent_quadratic_basis_identity_points=len(points), invalid_semantic_gap_lower_bound=1,
        independent_full_child_native_cube_enumerated=False, parent_modulus_halves_strictly=True,
        streamed_row_budget=32768, uniform_linear_recurrence_proved=False)
