"""Exact quadratic-geometry pricing of a small coefficient-mask subspace.

Enumerate all2^d-1 nonzero masks, not all masks of the physical chart.
Compress their potentially huge care signatures to dense GF2 coordinates
before minimum-weight meet-in-the-middle. Preserve every alias for later
integer-labelability tests. Geometry never implies integer range validity.
"""
from itertools import combinations
import numpy as np
from compiler.two_count_clique_linearization import pair_rows, clique, linear_family
from compiler.count_mask_orbit import rank
from compiler.bounded_syndrome_cover import minimum_cover
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from compiler.current_care_technology import pack


def _price(records, target):
    aliases = {}
    for row in records:
        aliases.setdefault(row['code'], []).append(row['mask'])
    generators = sorted(code for code in aliases if code)
    if target == 0:
        result = dict(status='exact_zero_count_geometry', minimum=0, word=0)
    elif not generators or BinarySpan(tuple(generators)).reduce(target)[0]:
        result = dict(status='target_outside_THIS_generator_span', minimum=None, word=None)
    else:
        result = minimum_cover(generators, target)
    result.update(generators=generators,
        aliases=[dict(code=code, masks=masks) for code, masks in sorted(aliases.items())],
        witness_mask_classes=[aliases[code] for i, code in enumerate(generators)
                              if result['word'] is not None and result['word'] >> i & 1])
    return result


def price(g, basis_masks):
    basis_masks = tuple(basis_masks)
    n, d = g['n'], len(basis_masks)
    if (not 1 <= d <= 6 or any(type(m) is not int or not 0 < m < 1 << n for m in basis_masks)
            or rank(basis_masks) != d):
        raise ValueError('one to six independent literal physical coefficient masks required')
    rows = pair_rows(g['q'], n)
    raw = []
    for word in range(1, 1 << d):
        mask = 0
        for i, value in enumerate(basis_masks):
            if word >> i & 1:
                mask ^= value
        raw.append(dict(combination=word, mask=mask, raw_signature=clique(rows, mask)))
    ambient = BinarySpan(tuple(r['raw_signature'] for r in raw))
    dimension = len(ambient.basis)
    if dimension > d*(d+1)//2:
        raise ValueError('mask-space quadratic refinement dimension bound failed')
    dense = BinarySpan(tuple(ambient.basis[p][0] for p in sorted(ambient.basis)))
    remaining, target = dense.reduce(g['wanted'])
    if remaining:
        return dict(status='target_outside_THIS_mask_subspace_NOT_global_exclusion',
                    mask_dimension=d, quadratic_image_rank=dimension)
    records = [dict(combination=r['combination'], mask=r['mask'], code=dense.reduce(r['raw_signature'])[1]) for r in raw]
    full = _price(records, target)
    odd = _price([r for r in records if r['mask'].bit_count()%2], target)
    # Independently expose the small Gram-completion family. Its rank is a
    # lower bound on the number of rank-one Boolean row contributions.
    diagonals = [clique(rows, m) for m in basis_masks]
    offdiag = [clique(rows, basis_masks[i]^basis_masks[j])^diagonals[i]^diagonals[j]
               for i, j in combinations(range(d), 2)]
    family = linear_family([*diagonals, *offdiag], g['wanted'])
    if family is None:
        raise ValueError('quadratic image and explicit Gram refinement disagree')
    particular, kernel = family
    gram_audit = dict(kernel_dimension=len(kernel), full_kernel_enumerated=False,
                      minimum_matrix_rank=None, count_lower_bound_scope='THISmasksubspaceONLY')
    if len(kernel) <= 12:
        words = [particular]
        for k in kernel:
            words.extend(w ^ k for w in tuple(words))
        ranks = []
        pairs = list(combinations(range(d), 2))
        for word in words:
            matrix = [((word >> i) & 1) << i for i in range(d)]
            for k, (i, j) in enumerate(pairs, start=d):
                if word >> k & 1:
                    matrix[i] ^= 1 << j
                    matrix[j] ^= 1 << i
            ranks.append(rank(matrix))
        gram_audit.update(full_kernel_enumerated=True, Gram_completions=len(words),
                          minimum_matrix_rank=min(ranks), matrix_rank_census={str(r):ranks.count(r) for r in set(ranks)})
        if full.get('minimum') is not None and min(ranks) > full['minimum']:
            raise ValueError('independent Gram-rank bound contradicts actual minimum-cover witness')
    return dict(status='exact_finite_mask_subspace_geometry_priced', mask_dimension=d,
        literal_masks=len(records), quadratic_image_rank=dimension, target_code=target,
        records=records, unrestricted=full, odd_only=odd, Gram_completion_rank_audit=gram_audit,
        integer_range_labelability_NOT_assumed=True,
        scope='ALLnonzero coefficient masks in THIS span,including even masks. NOT the full2**n physical mask space or arbitrary QUBOs.')


def price_with_bank(g, basis_masks):
    """Existing usable counts plus ALL odd masks in the small new span."""
    basis_masks = tuple(basis_masks)
    if (not 1 <= len(basis_masks) <= 6 or rank(basis_masks) != len(basis_masks)
            or any(type(m) is not int or not 0 < m < 1 << g['n'] for m in basis_masks)):
        raise ValueError('small independent literal mask basis required')
    rows = pair_rows(g['q'], g['n'])
    sources = []
    for i, (form, value) in enumerate(zip(g['forms'], g['old'])):
        mask = sum((a & 1) << j for j, a in enumerate(form[1:]))
        if clique(rows, mask) != value:
            raise ValueError('known integer-count parity mask does not match its actual care syndrome')
        sources.append(dict(mask=mask, bank_index=i, raw_signature=value))
    for word in range(1, 1 << len(basis_masks)):
        mask = 0
        for i, value in enumerate(basis_masks):
            if word >> i & 1:
                mask ^= value
        if mask.bit_count()%2:
            sources.append(dict(mask=mask, bank_index=None, raw_signature=clique(rows, mask)))
    space = BinarySpan(tuple(s['raw_signature'] for s in sources))
    dense = BinarySpan(tuple(space.basis[p][0] for p in sorted(space.basis)))
    rem, target = dense.reduce(g['wanted'])
    if rem:
        return dict(status='target_outside_THIS_bank_plus_mask_family')
    records = [dict(mask=s['mask'], bank_index=s['bank_index'], code=dense.reduce(s['raw_signature'])[1]) for s in sources]
    if len({r['code'] for r in records if r['code']}) > 64:
        raise ValueError('finite64-generator union budget reached;not infeasibility')
    result = _price(records, target)
    for entry in result['aliases']:
        entry['masks'] = sorted(set(entry['masks']))
        entry['bank_indices'] = sorted({r['bank_index'] for r in records if r['code'] == entry['code'] and r['bank_index'] is not None})
    result.update(status='exact_bank_plus_odd_mask_span_geometry_priced', image_rank=len(space.basis),
        target_code=target, source_records=records, mask_dimension=len(basis_masks),
        integer_labelability_of_NEW_masks_NOT_assumed=True,
        scope='SuppliedknowncountsplusallODDmasksinTHISspan;notallphysicalmasksornormmixturesoutsidebank.')
    return result


def verified_forms_cover(g, forms):
    """Exact minimum cover of a finite full-care-verified integer form pool."""
    canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
    fs = sorted({canonical(f) for f in forms})
    if (not 1 <= len(fs) <= 192 or any(len(f) != g['n']+1 or any(type(v) is not int for v in f)
                                     or sum(map(abs, f)) >= 2**20 for f in fs)):
        raise ValueError('bounded literal integer count pool required')
    S = g['A']@np.asarray(fs, dtype=np.int64).T
    if np.any((S < 0) | (S > 3)):
        raise ValueError('count pool contains a false original integer range')
    rows = pair_rows(g['q'], g['n'])
    values = [clique(rows, sum((v & 1) << i for i, v in enumerate(f[1:]))) for f in fs]
    space = BinarySpan(tuple(values))
    dense = BinarySpan(tuple(space.basis[p][0] for p in sorted(space.basis)))
    rem, target = dense.reduce(g['wanted'])
    if rem:
        return dict(status='target_outside_THIS_verified_form_pool', point=None)
    codes = [dense.reduce(v)[1] for v in values]
    generators = sorted(set(codes)-{0})
    if len(generators) > 64:
        raise ValueError('finite64-generator positive-form budget,not infeasibility')
    result = minimum_cover(generators, target) if target else dict(word=0, minimum=0)
    if result['word'] is None:
        return dict(status='no_verified_cover_with_at_most_eight_IN_THIS_pool', point=None)
    selected = []
    for i, code in enumerate(generators):
        if result['word'] >> i & 1:
            indices = [j for j, value in enumerate(codes) if value == code]
            selected.append(min(indices, key=lambda j:(max(map(abs, fs[j])), sum(map(abs, fs[j])), fs[j])))
    truth = 0
    for i in selected:
        truth ^= pack(S[:, i]//2)
    remainder, phase = g['affine'].reduce(g['target'] ^ truth)
    if remainder:
        raise ValueError('verified cover lost original complete carry identity')
    return dict(status='exact_minimum_THIS_verified_integer_form_pool', forms=len(fs), generators=len(generators),
        image_rank=len(space.basis), minimum=result['minimum'],
        point=dict(count_forms=[list(fs[i]) for i in selected],
                   phase=[phase >> i & 1 for i in range(g['n']+1)]),
        scope='CardinalityONLYinsideTHISpositivepool,notcoefficientoptimizationorallpossibleforms.')
