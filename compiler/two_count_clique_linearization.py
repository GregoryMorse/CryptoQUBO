"""Solver-free conditional geometry for two affine bit1 count outputs.

Write their odd coefficient masks as a,b and fix c=a XOR b. Then
Q(a) XOR Q(b) = Q(c) XOR cross(a,c), modulo linear terms. For fixed c,
cross(a,c) is LINEAR in a. Retired-state selectors are linear too.
Thus an entire conditional family is an exact GF2 linear system, rather
than two unconstrained quadratic SAT masks. This fixes c, not all c.
"""
from itertools import combinations


def pair_rows(quadratic, width):
    if not 1 <= width <= 48 or len(quadratic) != width*(width-1)//2:
        raise ValueError('aligned bounded quadratic quotient required')
    rows = [[0]*width for _ in range(width)]
    for (i, j), value in zip(combinations(range(width), 2), quadratic):
        if type(value) is not int or value < 0:
            raise ValueError('exact nonnegative GF2 column integers required')
        rows[i][j] = rows[j][i] = value
    return rows


def clique(rows, mask):
    n = len(rows)
    if type(mask) is not int or not 0 <= mask < 1 << n:
        raise ValueError('bounded exact coefficient parity mask required')
    support = [i for i in range(n) if mask >> i & 1]
    result = 0
    for i, j in combinations(support, 2):
        result ^= rows[i][j]
    return result


def cross_columns(rows, mask):
    support = [i for i in range(len(rows)) if mask >> i & 1]
    values = []
    for row in rows:
        value = 0
        for j in support:
            value ^= row[j]
        values.append(value)
    return values


def linear_family(columns, target):
    """A particular coefficient word and a complete independent null basis."""
    basis = {}
    kernel = []
    for index, column in enumerate(columns):
        value, word = column, 1 << index
        while value:
            pivot = value.bit_length()-1
            if pivot not in basis:
                basis[pivot] = (value, word)
                break
            old, provenance = basis[pivot]
            value ^= old
            word ^= provenance
        if not value:
            kernel.append(word)
    value, particular = target, 0
    while value:
        pivot = value.bit_length()-1
        if pivot not in basis:
            return None
        old, provenance = basis[pivot]
        value ^= old
        particular ^= provenance
    return particular, tuple(kernel)


def selected_representatives(particular, kernel, width, *, maximum_projection_rank=8):
    """One solution per attainable selector word, default at most2**8.

Zero-selector null directions can alter count labelability; these returned
representatives alone do not exhaust integer range possibilities.
"""
    basis = {}
    for original in kernel:
        selected, word = original >> width, original
        while selected:
            pivot = selected.bit_length()-1
            if pivot not in basis:
                basis[pivot] = (selected, word)
                break
            old, provenance = basis[pivot]
            selected ^= old
            word ^= provenance
    if not 1 <= maximum_projection_rank <= 13 or len(basis) > maximum_projection_rank:
        raise ValueError('bounded projected selector rank required')
    result = [particular]
    for _, word in basis.values():
        result.extend(v ^ word for v in tuple(result))
    return tuple(result)


def fixed_difference_geometry(rows, old, difference):
    columns = [*cross_columns(rows, difference), *old]
    result = linear_family(columns, clique(rows, difference))
    if result is None:
        return None
    particular, kernel = result
    return dict(particular=particular, kernel=kernel,
                representatives=selected_representatives(particular, kernel, len(rows)))
