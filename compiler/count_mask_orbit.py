"""Small solver-free mask-frame transformations and signed-count compositions.

For EVEN u, T=I+u*u^T is orthogonal over GF2. It replaces each selected
row a_i by a_i XOR XOR(selected rows), preserving the complete Gram matrix.
This preserves quadratic geometry, NOT integer range labelability.
"""
from collections import deque
from itertools import combinations, product
import numpy as np


def rank(words):
    basis = {}
    for word in words:
        while word:
            p = word.bit_length()-1
            if p not in basis:
                basis[p] = word
                break
            word ^= basis[p]
    return len(basis)


def gram(masks):
    width = max(masks).bit_length()
    columns = []
    for j in range(width):
        column = 0
        for mask in masks:
            if mask >> j & 1:
                column ^= mask
        columns.append(column)
    return tuple(columns)


def orthogonal_mask_orbit(masks):
    masks = tuple(sorted(masks))
    k = len(masks)
    if (not 3 <= k <= 6 or any(type(x) is not int or not 0 < x < 1 << 48 or x.bit_count()%2 != 1 for x in masks)
            or rank(masks) != k):
        raise ValueError('three to six independent odd exact count masks required')
    original = gram(masks)
    pending = deque([masks])
    seen = {masks}
    transformations = [w for w in range(1 << k) if w.bit_count() >= 4 and not w.bit_count()%2]
    while pending:
        frame = pending.popleft()
        for selected in transformations:
            total = 0
            for i, word in enumerate(frame):
                if selected >> i & 1:
                    total ^= word
            changed = tuple(sorted(word ^ total if selected >> i & 1 else word for i, word in enumerate(frame)))
            if gram(changed) != original or rank(changed) != k or any(not x.bit_count()%2 for x in changed):
                raise ValueError('even transvection lost full coefficient Gram/norm/rank identity')
            if changed not in seen:
                if len(seen) >= 2048:
                    raise ValueError('finite orbit allocation guard,not an infeasibility result')
                seen.add(changed)
                pending.append(changed)
    return dict(frames=[list(f) for f in sorted(seen)], masks=sorted({x for f in seen for x in f}),
        complete_under_declared_even_subset_transvections=True,
        full_Gram_identity_verified=True, integer_labelability_NOT_assumed=True,
        scope='Solverfreefixed-count-frameorbit,notallQUBOsornext-widthrecurrence.')


def signed_count_compositions(A, forms):
    A = np.asarray(A, dtype=np.int64)
    forms = [tuple(f) for f in forms]
    if (A.ndim != 2 or not 1 <= len(A) <= 8192 or not 3 <= len(forms) <= 6
            or any(len(f) != A.shape[1] or any(type(v) is not int for v in f)
                   or sum(map(abs, f)) >= 2**20 or 2*f[0]+sum(f[1:]) != 3 for f in forms)):
        raise ValueError('bounded full-care centered integer counts required')
    S = A@np.asarray(forms, dtype=np.int64).T
    if np.any((S < 0) | (S > 3)):
        raise ValueError('source counts do not have the required complete integer range')
    canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
    seen = {canonical(f) for f in forms}
    records = []
    checked = 0
    for count in (3, 5):
        for indices in combinations(range(len(forms)), count):
            for tail in product((-1, 1), repeat=count-1):
                signs = (1, *tail)  # remaining signs are count-reflected duplicates.
                shift = (3-3*sum(signs))//2
                values = S[:, indices]@np.asarray(signs)+shift
                checked += 1
                if np.any((values < 0) | (values > 3)):
                    continue
                f = sum((sign*np.asarray(forms[i], dtype=np.int64) for i, sign in zip(indices, signs)),
                        np.zeros(A.shape[1], dtype=np.int64))
                f[0] += shift
                if not np.array_equal(A@f, values):
                    raise ValueError('signed count composition lost original integer coefficient identity')
                f = canonical(list(map(int, f)))
                if f not in seen:
                    seen.add(f)
                    records.append(dict(form=list(f), source_indices=list(indices), signs=list(signs), centering_constant=shift))
    return dict(records=records, signed_patterns_checked=checked,
                complete_in_declared_signed_3_or_5_sum_grammar_mod_reflection=True,
                scope='OnlysignedoddsubsetsofTHIScountbasis,notarbitrarycountformsorBooleanparentreadoutcorrections.')
