"""Exact bit-sliced Z/8Z geometry for a simultaneous three-bit dyadic lift."""

from collections import defaultdict

import numpy as np

from compiler.current_care_technology import pack
from compiler.dyadic_tangent_lift import kernel_mod_power_two


ZERO8 = (0, 0, 0)


def add8(a, b):
    carry = a[0] & b[0]
    return (a[0] ^ b[0], a[1] ^ b[1] ^ carry,
            a[2] ^ b[2] ^ ((a[1] & b[1]) | ((a[1] ^ b[1]) & carry)))


def neg8(a):
    return a[0], a[1] ^ a[0], a[2] ^ (a[0] | a[1])


def planes8(v):
    return tuple(pack(v >> i & 1) for i in range(3))


def digit8(w, j):
    return sum((d >> j & 1) << i for i, d in enumerate(w))


class Mod8Basis:
    """Echelon over Z/8Z, with higher valuations closed under doubling."""

    _width = 3
    _add = staticmethod(add8)
    _neg = staticmethod(neg8)

    def __init__(self, *, keep_relations=False):
        self.rows = tuple({} for _ in range(self._width))
        self._zero = (0,)*self._width
        self.count = 0
        self.relations = [] if keep_relations else None

    def _insert(self, v, w):
        for d, table in enumerate(self.rows):
            while v[d]:
                j = v[d].bit_length() - 1
                if j not in table:
                    table[j] = v, w
                    self._insert((0, *v[:-1]), (0, *w[:-1]))
                    return True
                pivot, witness = table[j]
                v = self._add(v, self._neg(pivot))
                w = self._add(w, self._neg(witness))
        if self.relations is not None and w != self._zero:
            self.relations.append(w)
        return False

    def insert(self, v):
        j = self.count
        self.count += 1
        return self._insert(v, (1 << j, *self._zero[1:]))

    def solve(self, v):
        w = self._zero
        for d, table in enumerate(self.rows):
            while v[d]:
                j = v[d].bit_length() - 1
                if j not in table:
                    return v, None
                pivot, witness = table[j]
                v = self._add(v, self._neg(pivot))
                w = self._add(w, witness)
        return self._zero, w

    def ranks(self):
        return tuple(map(len, self.rows))

    def quotient(self):
        """Freeze the basis for exact canonical reduction of arbitrary vectors."""
        rows = tuple(tuple((1 << j, self._neg(v)) for j, (v, _) in sorted(table.items(), reverse=True))
                     for table in self.rows)

        def reduce(v):
            for d, table in enumerate(rows):
                for mask, row in table:
                    if v[d] & mask:
                        v = self._add(v, row)
            return v
        return reduce


def projected_kernel(free, columns, *, max_log_size=14):
    """All coefficient words whose linear combination lies in the free span.

    Track the relation when each added generator's additive order closes.
    The quotient image size certifies completeness of the projected relations.
    """
    A = Mod8Basis(keep_relations=True)
    for v in free:
        A.insert(v)
    off = A.count
    free_rank = sum(A.ranks())
    for v in columns:
        A.insert(v)
    log_size = 3 * (A.count-off) - sum(A.ranks()) + free_rank
    if log_size > max_log_size:
        return None, log_size
    K = Mod8Basis()
    for rel in A.relations:
        K.insert(tuple(v >> off for v in rel))
    if sum(K.ranks()) != log_size:
        raise AssertionError('tracked coefficient relation kernel is incomplete')
    words = [ZERO8]
    for table in K.rows:
        for v, _ in table.values():
            words += [add8(w, v) for w in words]
    if len(set(words)) != (1 << log_size):
        raise AssertionError('duplicate words in exact projected coefficient kernel')
    return words, log_size


def even_residual(free, odd, target):
    """Divide the remaining correction by two after fixing the odd states.

    Odd support is fixed, but each chosen state's coefficient can still
    change by 2,4,6 at no additional state cost. The return value includes
    all such shifts and all free shifts that preserve the low correction bit.
    """
    F = Mod8Basis()
    for v in free:
        F.insert(v)
    r = target
    for v in odd:
        r = add8(r, neg8(v))
    first = ZERO8
    while r[0]:
        j = r[0].bit_length()-1
        if j not in F.rows[0]:
            return None
        v, w = F.rows[0][j]
        r = add8(r, neg8(v))
        first = add8(first, w)
    shifts = [(v[1:], w) for table in F.rows[1:] for v, w in table.values()]
    return r[1:], first, shifts, [v[:2] for v in odd]


def tangent8(context, D):
    """Exact affine translations whose cross-terms vanish at distinct scales.

    If D^2=4M, the remaining self-term is 4*f*g = 4*f (mod 8),
    since the parent-preservation kernel enforces f=g (mod 2).
    """
    return tangent_word(context,D,bits=3)


def tangent_word(context,D,*,bits):
    if bits not in (3,4,5):raise ValueError('unsupported translation block size')
    factor=1<<bits
    M, L, R, B = (context[k] for k in ('modulus', 'L', 'R', 'B'))
    if (D <= 0 or D & (D - 1) or D*D < (factor//2)*M or M % D or D%factor
            or not 2 <= M//D <= 128):
        raise ValueError('reviewed high-block translation scale required')
    T = M // D
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    d = A.shape[1]
    groups = defaultdict(list)
    for i, x in enumerate(L % D):
        groups[int(x)].append(i)
    later, first = [], []
    for ids in groups.values():
        later.extend(ids[1:])
        first.extend([ids[0]] * (len(ids) - 1))
    rows = np.zeros((len(B) + len(later), 2*d), dtype=np.int32)
    rows[:len(B), :d] = R[:, None]*A % T
    rows[:len(B), d:] = L[:, None]*A % T
    rows[len(B):, :d] = A[later] - A[first]
    K, pivots = kernel_mod_power_two(rows, T, output_multiplier=factor)
    f, g = A @ K[:d], A @ K[d:]
    diff = R[:, None]*f + L[:, None]*g
    if np.any(diff % T) or np.any((f-g) & 1) or np.any((f[later]-f[first]) % T):
        raise AssertionError('three-bit congruence generators did not replay')
    shifted = diff//T + ((factor//2)*(f & 1) if D*D == (factor//2)*M else 0)
    lookup=np.asarray([pow(a,-1,factor) if a&1 else 0 for a in range(factor)],dtype=np.int64)
    delta = -lookup[L%factor,None]*shifted % factor
    # Check the actual product on the care set, independent of the expansion.
    products = ((L[:, None] + D*f)*(R[:, None] + D*g + M*delta) - L[:, None]*R[:, None])
    if np.any(products % (factor*M)):
        raise AssertionError('high-block translation changed the corrected product')
    return [tuple(pack(v>>i&1) for i in range(bits)) for v in delta.T], K,dict(
        scale=D,T=T,columns=K.shape[1],pivots=len(pivots))
