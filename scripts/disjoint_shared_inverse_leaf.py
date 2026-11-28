"""Exact COPY bridge from a verified shared inverse leaf to disjoint radices.

This changes the interface, not the arithmetic family. Every duplicated decoder
port is tied to its home with (x-y)^2. No hidden auxiliary is introduced. The
finite wrapper additionally audits the entire source cube with sparse integers.
"""
from __future__ import annotations
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from scripts.wrap_affine_unit_leaf import compile_wrapped_affine_leaf
from scripts.wrap_affine_unit_leaf import wrapped_coefficients
from scripts.polish_streaming_fixed_leaf import score
from sat_qubo.modular_qubo import _covered_residues
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def disjoint_affine_record(leaf):
    """Verify a finite shared cube, then form its exact nonnegative COPY lift."""
    verification = verify_shared_leaf(leaf)
    if leaf['auxiliary_bits']:
        raise ValueError('hidden auxiliary source ports are not supported')
    n = leaf['variables']
    left_nodes = [i for i, w in enumerate(leaf['left_weights']) if w]
    right_nodes = [i for i, w in enumerate(leaf['right_weights']) if w]
    left_slots = dict(zip(left_nodes, range(len(left_nodes))))
    right_slots = dict(zip(right_nodes, range(len(left_nodes), len(left_nodes)+len(right_nodes))))
    home = [left_slots.get(i, right_slots.get(i)) for i in range(n)]
    if any(i is None for i in home):
        raise ValueError('a source variable is absent from both decoders')
    c, old_linear, old_pairs = _zero_auxiliary_terms(leaf['coefficients'], n)
    width = len(left_nodes)+len(right_nodes)
    linear = [0]*width
    pairs = {}
    for i, value in enumerate(old_linear):
        linear[home[i]] += value
    for (i, j), value in old_pairs.items():
        key = tuple(sorted((home[i], home[j])))
        pairs[key] = pairs.get(key, 0)+value
    copies = []
    for i in sorted(set(left_slots) & set(right_slots)):
        a, b = left_slots[i], right_slots[i]
        linear[a] += 1
        linear[b] += 1
        pairs[a, b] = pairs.get((a, b), 0)-2
        copies.append((a, b))
    return dict(mode='product', modulus=leaf['modulus'], target=1,
                auxiliary_bits=0, left_offset=leaf['left_offset'],
                right_offset=leaf['right_offset'],
                left_basis=tuple(leaf['left_weights'][i] for i in left_nodes),
                right_basis=tuple(leaf['right_weights'][i] for i in right_nodes),
                coefficients=tuple(_zero_auxiliary_vector(c, linear, pairs)),
                source_shared_variables=n, copy_pairs=copies,
                source_shared_verification=verification,
                source_shared_home_ports=home,
                compositional_nonnegative_copy_proof=True,
                uniform_linear_recurrence_proved=False)


def compile_finite_disjoint_leaf(leaf, *, independent_source_oracle=False):
    affine = disjoint_affine_record(leaf)
    result = compile_wrapped_affine_leaf(affine,
        independent_source_oracle=independent_source_oracle)
    result.update(source_shared_variables=leaf['variables'],
                  source_shared_verification=affine['source_shared_verification'],
                  copy_pairs=affine['copy_pairs'],
                  compositional_nonnegative_copy_proof=True)
    return result


def compile_copy_compositional_leaf(leaf):
    """Audit the smaller shared cube; prove the entire larger COPY cube exactly.

    This is a specific checked algebraic construction, NOT a trust flag for an
    unaudited flat formula. Every duplicated port is forced equal at zero.
    """
    affine=disjoint_affine_record(leaf)
    left,right=affine['left_basis'],affine['right_basis'];width=len(left)+len(right)
    if width>36 or max(len(left),len(right))>24:
        raise ValueError('finite COPY interface guard exceeded')
    aliases=[None]*width
    for i,home in enumerate(affine['source_shared_home_ports']):aliases[home]=(i,0,1)
    for a,b in affine['copy_pairs']:aliases[b]=aliases[a]
    if any(a is None for a in aliases):raise AssertionError('unaccounted COPY port')
    contracted=restrict_coefficients(affine['coefficients'],tuple(aliases),leaf['variables'])
    if contracted!=tuple(leaf['coefficients']):raise AssertionError('COPY contraction changed the source polynomial')
    # The builder's terms are literally E_source(home)+sum((a-b)^2).
    # Source nonnegativity and exact coefficient contraction prove every
    # larger-cube zero has equal copies and the audited source semantics.
    from sat_qubo.modular_qubo import qubo_energy
    source_zeros=affine['source_shared_verification']['all_zero_words'];zeros=[]
    for word in source_zeros:
        bits=[0]*width
        for i,home in enumerate(affine['source_shared_home_ports']):bits[home]=(word>>i)&1
        for a,b in affine['copy_pairs']:bits[b]=bits[a]
        if qubo_energy(affine['coefficients'],bits)!=0:raise AssertionError('COPY lift lost a zero')
        zeros.append(sum(bit<<i for i,bit in enumerate(bits)))
    zeros.sort()
    modulus=leaf['modulus'];lo,ro=affine['left_offset'],affine['right_offset']
    if not lo or not ro:raise ValueError('two nonzero affine offset ports required')
    wrapped_left=(lo,*left);wrapped_right=(ro,*right)
    # The 4096 chart has a24-digit wrapped left radix. Enumerating its entire
    # word-by-feature matrix would cost gigabytes merely to check coverage.
    # Exact subset-sum residue DP retains at most modulus residues instead.
    if (_covered_residues(modulus,wrapped_left)!=frozenset(range(modulus)) or
        _covered_residues(modulus,wrapped_right)!=frozenset(range(modulus))):
        raise ValueError('wrapped radix interface misses residues')
    q=wrapped_coefficients(affine);l=len(left)
    new_zeros=[1+((w&((1<<l)-1))<<1)+(1<<(l+1))+((w>>l)<<(l+2)) for w in zeros]
    values=score(q)
    return dict(status='sat',mode='product',modulus=modulus,target=1,
        left_basis=wrapped_left,right_basis=wrapped_right,auxiliary_bits=0,
        left_offset=0,right_offset=0,coefficients=q,existing_variables=width+2,
        max_abs_coefficient=values[0],nonzero_coefficients=values[1],coefficient_l1=values[2],
        verification=dict(status='verified',all_zero_words=new_zeros,
            covered_semantics=affine['source_shared_verification']['unit_pairs'],
            source_shared_cube=affine['source_shared_verification'],
            affine_assignments_proved=1<<width,assignments=1<<(width+2),
            copy_contraction_coefficientwise_verified=True,
            all_four_added_port_restrictions_coefficientwise_verified=True,
            full_residue_interfaces_independently_enumerated=True,
            full_residue_interface_method='exact_subset_sum_residue_dynamic_program',
            complete_side_feature_matrix_allocated=False,
            compositional_integer_proof=True),
        source_shared_variables=leaf['variables'],copy_pairs=affine['copy_pairs'],
        uniform_linear_recurrence_proved=False,legacy_disjoint_radix_entry=True)
