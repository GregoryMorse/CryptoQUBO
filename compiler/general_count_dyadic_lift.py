"""Portable dyadic lifts with certified general integer-affine counts.

Each supplied S(parent) must lie in0..3 on the COMPLETE verified parent
zero set. P(S-2z) then has exactly one Boolean output, z=floor(S/2),
and is globally nonnegative even off that set. No decomposition into
two/three Boolean input ports is required. This is a finite composition
certificate, not a theorem that such compact counts exist at every width.
"""
import copy
import itertools
from compiler.affine_count_circuit import expression
from compiler.butterfly_rewriter import program_for
from compiler.certified_cell_program import coefficients, verify_leaf_program
from compiler.zero_chart_dyadic_lift import chart, energy
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, residues

PROOF_FORMAT = 'cryptoqubo.general-integer-count-dyadic-lift-proof.v1'


def construct(parent, forms, phase):
    old, m = parent['variables'], parent['modulus']
    forms = tuple(tuple(f) for f in forms)
    if (type(old) is not int or not 1 <= old <= 40 or type(m) is not int
            or not 4 <= m <= 16384 or m & (m-1) or parent['target'] != 1
            or not 1 <= len(forms) <= 8 or old+len(forms)+1 > 48
            or any(len(f) != old+1 or any(type(v) is not int for v in f)
                   or sum(map(abs, f)) >= 2**20 for f in forms)
            or len(phase) != old+1 or any(type(v) is not int or v not in (0, 1) for v in phase)):
        raise ValueError('bounded exact general integer-count lift required')
    n = old+len(forms)+1
    program = copy.deepcopy(program_for(parent))
    program['variables'] = n
    fingerprint = inverse_leaf_fingerprint(parent)
    for j, form in enumerate(forms):
        incoming = [(i, v) for i, v in enumerate(form[1:]) if v]
        incoming.append((old+j, -2))
        program['atoms'].append(dict(id='general_count_lift:'+fingerprint[:24]+':'+str(j),
            kind='integer_root', form=expression(form[0], incoming)))
    point = dict(modulus=2*m, target=1, variables=n,
        coefficients=coefficients(program), certified_cell_program=program,
        left_offset=(parent['left_offset']+m*phase[0]) % (2*m),
        left_weights=[*(w+m*d for w, d in zip(parent['left_weights'], phase[1:])),
                      *([m]*len(forms)), m],
        right_offset=parent['right_offset'],
        right_weights=[*parent['right_weights'], *([0]*len(forms)), m],
        general_count_forms=[list(f) for f in forms], affine_high_lift_phase=list(phase),
        parent_fingerprint=fingerprint, construction='certified_general_integer_count_dyadic_lift',
        interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
        uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    point['auxiliary_bits'] = sum(not a and not b for a, b in zip(point['left_weights'], point['right_weights']))
    return point


def attach(parent, child):
    from compiler.affine_port_lift_certificate import MATERIAL, KINDS
    anchor = {k: copy.deepcopy(parent[k]) for k in (*MATERIAL, *KINDS, 'certified_cell_program') if k in parent}
    if not any(k in anchor for k in KINDS) and parent['variables'] > 24:
        raise ValueError('large general-count anchor needs a typed arithmetic proof')
    point = copy.deepcopy(child)
    point['affine_port_lift'] = dict(format=PROOF_FORMAT, parent=anchor,
        forms=copy.deepcopy(child['general_count_forms']), phase=copy.deepcopy(child['affine_high_lift_phase']))
    return point


def verify(parent, child):
    expected = construct(parent, child['general_count_forms'], child['affine_high_lift_phase'])
    if (child['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(child)
            or expected['certified_cell_program'] != child['certified_cell_program']):
        raise ValueError('general-count polynomial/readouts/program changed')
    verify_leaf_program(child)
    old, n = parent['variables'], child['variables']
    forms = child['general_count_forms']
    points = [0, *(1 << i for i in range(n)), *((1 << i) | (1 << j) for i, j in itertools.combinations(range(n), 2))]
    for word in points:
        original = word & ((1 << old)-1)
        actual = energy(parent['coefficients'], old, original)
        for j, form in enumerate(forms):
            total = form[0]+sum(v*(original >> i & 1) for i, v in enumerate(form[1:]))
            residual = total-2*(word >> (old+j) & 1)
            actual += residual*(residual-1)//2
        if energy(child['coefficients'], n, word) != actual:
            raise ValueError('independent general-count quadratic-basis identity failed')
    zeros, _, _ = chart(parent)
    words, covered = [], set()
    witness = None
    for word in zeros:
        extension = word
        totals = []
        for j, form in enumerate(forms):
            total = form[0]+sum(v*(word >> i & 1) for i, v in enumerate(form[1:]))
            if not 0 <= total <= 3:
                raise ValueError('general count is outside0..3 on the complete parent zero set')
            totals.append(total)
            extension |= (total//2) << (old+j)
        for orbit in (0, 1):
            full = extension | (orbit << (n-1))
            x, y = residues(child, [full >> i & 1 for i in range(n)])
            if energy(child['coefficients'], n, full) or x*y % child['modulus'] != 1:
                raise ValueError('general-count child zero violates energy or arithmetic')
            words.append(full)
            covered.add((x, y))
        if witness is None:
            for j, total in enumerate(totals):
                if total not in (1, 2):
                    continue
                bad = extension ^ (1 << (old+j))
                x, y = residues(child, [bad >> i & 1 for i in range(n)])
                if energy(child['coefficients'], n, bad) == 1 and x*y % child['modulus'] != 1:
                    witness = dict(zero_word=extension, flipped_axis=old+j, invalid_word=bad, energy=1)
                    break
    if len(set(words)) != len(words) or covered != {(x, pow(x, -1, child['modulus'])) for x in range(1, child['modulus'], 2)}:
        raise ValueError('general-count child misses an inverse pair or repeats a physical extension')
    return dict(status='exact_general_integer_count_dyadic_lift_verified', all_zero_words=sorted(words),
        unit_pairs=len(covered), complete_parent_count_ranges_replayed=True,
        globally_nonnegative_integer_root_sum_reconstructed=True,
        complete_zero_chart_by_unique_new_count_digits=True,
        independent_quadratic_basis_identity_points=len(points), invalid_semantic_gap_lower_bound=1,
        invalid_semantic_gap=1 if witness else None, exact_gap_witness=witness,
        independent_full_child_native_cube_enumerated=False, uniform_linear_recurrence_proved=False)
