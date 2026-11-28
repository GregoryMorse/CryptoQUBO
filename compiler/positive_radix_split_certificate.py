"""Independent arithmetic replay of a parallel integer radix-split proof."""

from itertools import combinations

from sat_qubo.modular_cache import _zero_auxiliary_terms


def verify(leaf, *, deadline=None):
    from sat_qubo.shared_inverse_leaf import (
        inverse_leaf_fingerprint, residues, verify_shared_leaf,
    )

    proof = leaf["positive_radix_split"]
    parent = proof["parent"]
    p, n = leaf["modulus"], parent["variables"]
    axes = proof["axes"]
    width = leaf["variables"]
    gauge = proof["complement_word"]
    if (not 1 <= n <= 24 or not 1 <= len(axes) <= 9 or len(set(axes)) != len(axes)
            or any(type(i) is not int or not 0 <= i < n for i in axes)
            or width != n + len(axes) or not 0 <= gauge < 1 << n
            or parent["modulus"] != p or parent["target"] != leaf["target"] or leaf["target"] != 1
            or inverse_leaf_fingerprint(parent) != proof["parent_fingerprint"]):
        raise ValueError("invalid split certificate scope")
    duplicates = {i: n + k for k, i in enumerate(axes)}

    if any(type(v) is not int for v in leaf["coefficients"]):
        raise ValueError("split proof requires integer coefficients")
    c, h, q = _zero_auxiliary_terms(leaf["coefficients"], width)
    c0, h0, q0 = _zero_auxiliary_terms(parent["coefficients"], n)
    if any(type(v) is not int for v in parent["coefficients"]):
        raise ValueError("split parent requires integer coefficients")

    # Compare the entire gauged source polynomial by expanding each monomial.
    s = [1 - 2 * (gauge >> i & 1) for i in range(n)]
    t = [gauge >> i & 1 for i in range(n)]
    old_constant = c0 + sum(v * bit for v, bit in zip(h0, t))
    new_h = [v * sign for v, sign in zip(h0, s)]
    for (i, j), value in q0.items():
        old_constant += t[i] * t[j] * value
        new_h[i] += s[i] * t[j] * value
        new_h[j] += s[j] * t[i] * value
    if old_constant != c:
        raise ValueError("split changed the aligned energy offset")

    # Read out each rounding derivative from the submitted coefficients,
    # rather than rerunning the splitter's residual-sign heuristic.
    penalties, lo, hi = {}, {}, {}
    for i in range(n):
        if i not in duplicates:
            if h[i] != new_h[i]:
                raise ValueError("unsplit diagonal changed")
            continue
        dup = duplicates[i]
        eq = q.pop((i, dup))
        if eq >= 0 or eq % 2 or h[i] + h[dup] + eq != new_h[i]:
            raise ValueError("invalid equality penalty or split diagonal")
        penalties[i] = -eq // 2
        lo[i] = hi[i] = h[i] - h[dup]
        if abs(lo[i]) > 1:
            raise ValueError("unbalanced diagonal residual")
    for i, j in combinations(range(n), 2):
        first = q.pop((i, j))
        old = s[i] * s[j] * q0[i, j]
        if i not in duplicates and j not in duplicates:
            if first != old:
                raise ValueError("unsplit quadratic changed")
            continue
        second = q.pop(tuple(sorted((duplicates.get(i, i), duplicates.get(j, j)))))
        d = first - second
        if first + second != old or abs(d) > 1:
            raise ValueError("invalid two-view quadratic split")
        for v in (i, j):
            if v in duplicates:
                lo[v] += min(0, d)
                hi[v] += max(0, d)
    if any(q.values()) or any(2 * penalties[i] <= max(-lo[i], hi[i]) for i in axes):
        raise ValueError("unexpected cross term or insufficient equality penalty")

    for side in ("left", "right"):
        weights = leaf[side + "_weights"]
        old = parent[side + "_weights"]
        offset = (parent[side + "_offset"] + sum(a*b for a, b in zip(t, old))) % p
        if (len(weights) != width or any(type(w) is not int or not 0 <= w < p for w in weights)
                or leaf[side + "_offset"] != offset):
            raise ValueError("invalid affine decoder")
        for i in range(n):
            folded = weights[i] + (weights[duplicates[i]] if i in duplicates else 0)
            if folded % p != old[i] * s[i] % p:
                raise ValueError("split changed aligned residue weight")
    if leaf["auxiliary_bits"] != sum(not a and not b for a, b in zip(
            leaf["left_weights"], leaf["right_weights"])):
        raise ValueError("incorrect auxiliary accounting")

    old_audit = verify_shared_leaf(parent, deadline=deadline)
    zeros, witnesses = [], []
    for oldword in old_audit["all_zero_words"]:
        low = oldword ^ gauge
        zeros.append(low | sum(((low >> i) & 1) << j for i, j in duplicates.items()))
    for a, b, oldword in old_audit["witnesses"]:
        low = oldword ^ gauge
        word = low | sum(((low >> i) & 1) << j for i, j in duplicates.items())
        if residues(leaf, [(word >> i) & 1 for i in range(width)]) != (a, b):
            raise ValueError("arithmetic witness transport failed")
        witnesses.append((a, b, word))
    return dict(status="verified", unit_pairs=len(witnesses), witnesses=witnesses,
                all_zero_words=sorted(zeros), invalid_semantic_gap_lower_bound=1,
                full_child_cube_enumerated=False,
                complete_parent_cube_assignments=old_audit["complete_cube_assignments"],
                aligned_polynomial_identity=True, all_disagreements_strictly_positive=True,
                copy_count=len(axes))
