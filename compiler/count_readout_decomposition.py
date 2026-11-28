"""Exact coefficient-space three-readout recognition in a verified finite bank."""
from itertools import combinations_with_replacement


def three_readout_decompositions(counts, readouts):
    readouts = tuple(tuple(f) for f in readouts)
    counts = tuple(tuple(f) for f in counts)
    if (not readouts or not counts or not 2 <= len(readouts[0]) <= 49
            or len(readouts) > 320 or len(counts) > 128
            or any(len(f) != len(readouts[0]) or any(type(v) is not int for v in f)
                   or sum(map(abs, f)) >= 2**20 for f in (*readouts, *counts))):
        raise ValueError('bounded literal count forms and caller-verified Boolean readouts required')
    d = len(readouts[0])
    pool = sorted({(0, *([0]*(d-1))), (1, *([0]*(d-1))), *readouts,
                   *((1-f[0], *[-v for v in f[1:]]) for f in readouts)})
    pairs = {}
    for i, j in combinations_with_replacement(range(len(pool)), 2):
        key = tuple(a+b for a, b in zip(pool[i], pool[j]))
        pairs.setdefault(key, (i, j))
    records = []
    for f in counts:
        witness = None
        for k, readout in enumerate(pool):
            key = tuple(a-b for a, b in zip(f, readout))
            if key in pairs:
                i, j = pairs[key]
                witness = [list(pool[i]), list(pool[j]), list(pool[k])]
                if tuple(map(sum, zip(*witness))) != f:
                    raise ValueError('coefficient-space readout decomposition lost exact identity')
                break
        records.append(dict(count_form=list(f), readouts=witness,
            status='exact_sum_of_three_supplied_Boolean_readouts' if witness else
                   'no_three_readout_sum_IN_THIS_finite_bank_NOT_general_exclusion'))
    return dict(records=records, oriented_readouts_including_constants=len(pool), pair_sums=len(pairs),
                scope='Coefficientidentity,notGF2surrogate. SuppliedreadoutbankONLY;repetitionsandcomplementsallowed.')
