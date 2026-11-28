"""Bounded packed truth tables for a finite branch-carry recipe grammar.

No SAT or coefficient claims live here. Each table row is one literal
combination of branch recipes, normalized by one GLOBAL output NOT. A proven
quadratic-zero conflict removes exactly the rows matching its zero choices.
"""
import itertools
import math
import numpy as np


def pack_recipes(branches, rows, *, maximum_bytes=384 * 2**20):
    if not 1 <= rows <= 512 or not 1 <= maximum_bytes <= 768 * 2**20:
        raise ValueError('explicit bounded recipe-table budget required')
    covered = []; options = []; words = (rows + 63) // 64
    for branch in branches:
        ids = branch['full_parent_row_indices']; covered.extend(ids)
        if len(ids) != len(set(ids)) or any(type(i) is not int or not 0 <= i < rows for i in ids):
            raise ValueError('distinct bounded branch row indices required')
        allowed = []
        for option in branch['options']:
            if not option['allowed_for_global_join']:
                continue
            values = option['choices']
            if len(values) != len(ids) or any(v not in (0, 1) for v in values):
                raise ValueError('complete Boolean branch recipe required')
            if 0 in ids and values[ids.index(0)]:
                continue
            allowed.append(option)
        options.append(allowed)
    if sorted(covered) != list(range(rows)):
        raise ValueError('recipe branches must partition the full parent domain')
    count = math.prod(map(len, options))
    if not count:
        return dict(packed=np.zeros((0, words), dtype=np.uint64), count=0, options=options, strides=[])
    # Include index, live mask and conservative NumPy temporary headroom.
    if count > 2**31 or count * (16 * words + 4 + 1 + 16) > maximum_bytes:
        raise ValueError('packed recipe table exceeds its declared RAM budget')
    index = np.arange(count, dtype=np.uint32); packed = np.zeros((count, words), dtype=np.uint64)
    stride = 1; strides = []
    for branch, allowed in zip(branches, options):
        strides.append(stride); selected = (index // stride) % len(allowed)
        masks = np.zeros((len(allowed), words), dtype=np.uint64)
        for j, option in enumerate(allowed):
            for at, value in zip(branch['full_parent_row_indices'], option['choices']):
                if value:
                    masks[j, at // 64] |= np.uint64(1 << (at % 64))
        packed |= masks[selected]; stride *= len(allowed)
    return dict(packed=packed, count=count, options=options, strides=strides)


def carry_choices(table, index, rows):
    if not 0 <= index < table['count']:
        raise ValueError('recipe index out of range')
    return np.asarray([int(table['packed'][index, i // 64]) >> (i % 64) & 1 for i in range(rows)])


def reject_matching_choices(table, alive, zero_rows, labels):
    """Apply a separately verified exact conflict in conditional-row numbering."""
    rows = len(labels); masks = [0] * table['packed'].shape[1]; wanted = masks.copy()
    seen = {}
    for at in zero_rows:
        if type(at) is not int or not 0 <= at < 4 * rows:
            raise ValueError('bounded conditional feature-row index required')
        row, code = at % rows, at // rows
        if code % 2 != labels[row]:
            raise ValueError('conflict equality is not an arithmetic-valid response')
        value = code // 2
        if row in seen and seen[row] != value:
            return 0  # No single recipe can contain this contradictory section.
        seen[row] = value; masks[row // 64] |= 1 << (row % 64)
        if value:
            wanted[row // 64] |= 1 << (row % 64)
    if not seen:
        raise ValueError('nonempty response conflict required')
    matches = alive.copy()
    for j, mask in enumerate(masks):
        if mask:
            matches &= (table['packed'][:, j] & np.uint64(mask)) == np.uint64(wanted[j])
    removed = int(matches.sum()); alive[matches] = False
    return removed


def affine_phase_rules(table, branches):
    """All4096 affine three-bit phase rules on three low input bits.

    Phase(branch)=c XOR (b0*u) XOR(b1*v) XOR(b2*w). Every returned index
    is a literal member of the full finite recipe table, not an assumption.
    """
    if len(branches) != 8 or [b['branch'] for b in branches] != list(range(8)):
        raise ValueError('all eight ordered low-unit branches required')
    lookup = [{p: j for j, option in enumerate(allowed) for p in option['phases']} for allowed in table['options']]
    result = {}
    for c, u, v, w in itertools.product(range(8), repeat=4):
        index = 0
        for branch in range(8):
            phase = c ^ (u if branch & 1 else 0) ^ (v if branch & 2 else 0) ^ (w if branch & 4 else 0)
            if phase not in lookup[branch]:
                break
            index += lookup[branch][phase] * table['strides'][branch]
        else:
            result.setdefault(index, [c, u, v, w])
    return result
