"""Finite solver-free trace-sector inverse certificates at 128, 512 and 1024.

An eight-state, four-input relation cell replaces independent product penalties.
The common-XOR lift keeps its degree quadratic. COPY and two offset ports
then give 22 *disjoint* radix variables with every coefficient in [-2,2].
This is a checked finite construction, not an all-width linear-size theorem.
"""
from functools import lru_cache
from itertools import product

from .modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector


MASKS = (1, 2, 4, 8, 3, 5, 6, 9)
# Inputs a,b,c,d followed by ab,ac,bc,ad; constant is last.
RELATION_CELL = (
    0, 0, 0, 0, 3, 3, 3, 3,
    1, 1, 1, -2, -2, 1, -2, 1, 0, -2, 1, -2, 0,
    0, 1, -2, -2, 0, 0, 0, 0, -2, -1, -1, 0, -1, 0, 0, 0,
)
GAUGE = 119
# Inputs a,b and output z=a OR b; constant is last.
OR_CELL = (1, 1, 1, 1, -2, -2, 0)
# Inputs a,b,c,d,e, then ab,ac,bc,ad,bd,ae and a second exposed ab.
# The extra ab receives radix weight64, split from the old weight960.
# This is a collectively synthesized relation, not seven isolated AND cells.
MASKS_1024 = (1, 2, 4, 8, 16, 3, 5, 6, 9, 10, 17, 3)
RELATION_CELL_1024 = (
    0, 0, 0, 0, 0, 2, 3, 3, 3, 3, 3, 2,
    1, 1, 1, 1, -1, -2, 1, -2, 1, -2, -1, 1, 1, 0,
    -1, 1, -2, 1, -2, 0, -1, 0, 0, 0, -2, -2, 0, 0, 0,
    1, 0, 1, 0, 0, -2, -2, 0, 0, 0, 0, 0, 0, 0, -2,
    0, 0, 0, -1, -1, 0, -1, -1, 0, 0, 0, -1, 0, 0, 0,
    -1, -1, 0, 0, 0, 0, 0, 0,
)
GAUGE_1024 = 3055


def _energy(coefficients, bits):
    constant, linear, pairs = _zero_auxiliary_terms(coefficients, len(bits))
    return constant + sum(c*b for c, b in zip(linear, bits)) + sum(
        c*bits[i]*bits[j] for (i, j), c in pairs.items()
    )


def _complement(coefficients, gauge, n=8):
    constant, old_linear, old_pairs = _zero_auxiliary_terms(coefficients, n)
    base = [(gauge >> i) & 1 for i in range(n)]
    signs = [1-2*b for b in base]
    linear = [c*s for c, s in zip(old_linear, signs)]
    constant += sum(c*b for c, b in zip(old_linear, base))
    pairs = {}
    for (i, j), c in old_pairs.items():
        constant += c*base[i]*base[j]
        linear[i] += c*signs[i]*base[j]
        linear[j] += c*signs[j]*base[i]
        pairs[i, j] = c*signs[i]*signs[j]
    return tuple(_zero_auxiliary_vector(constant, linear, pairs))


@lru_cache(maxsize=1)
def sector_trace_128_shared():
    """Seven ports from an OR cell, with an exact 128-assignment audit.

    For v=a+2b, u=1+4v, the four cases satisfy
    u+inverse(u)=2+16a+64(a OR b) modulo128. The common-XOR sign
    lift remains quadratic. Three free high bits add16,32,64 to u
    and subtract the same amounts from its inverse: every odd square
    is1 modulo8, and the second-order high-digit term vanishes.
    """
    for a, b, z in product((0, 1), repeat=3):
        value = _energy(OR_CELL, (a, b, z))
        if value < 0 or (value == 0) != (z == (a | b)):
            raise AssertionError('OR cell failed its full cube')
        if z == (a | b):
            u = 1+4*a+8*b
            if (u+pow(u, -1, 128)-2-16*a-64*z) % 128:
                raise AssertionError('finite OR trace identity failed')
    # Ports a,b,z, common sign, then the three free high-unit bits.
    pairs = {(0, 1): 1, (0, 2): -2, (1, 2): -2,
             (0, 3): -1, (1, 3): -1, (2, 3): 2}
    q = tuple(_zero_auxiliary_vector(0, [1, 1, 1, 0, 0, 0, 0], pairs))
    left = (12, 120, 64, 58, 112, 96, 64)
    right = (4, 8, 0, 114, 16, 32, 64)
    zeros = []; covered = set()
    for bits in product((0, 1), repeat=7):
        value = _energy(q, bits)
        x = (1+sum(w*b for w, b in zip(left, bits))) % 128
        y = (1+sum(w*b for w, b in zip(right, bits))) % 128
        if value < 0 or (value == 0 and x*y % 128 != 1):
            raise AssertionError('finite OR-sector source has an invalid energy')
        if value == 0:
            zeros.append(bits); covered.add((x, y))
    if len(zeros) != 64 or covered != {(u, pow(u, -1, 128)) for u in range(1, 128, 2)}:
        raise AssertionError('finite OR-sector source misses inverse pairs')
    return q, left, right, 1, 1, tuple(zeros)


@lru_cache(maxsize=1)
def sector_trace_512_shared():
    """Construct and exhaustively check the entire 12-variable source cube."""
    m, k, g = 512, 4, 8
    coeff = [(1+4*v+pow(1+4*v, -1, m)-2) % m//16 for v in range(1 << k)]
    for j in range(k):
        for word in range(1 << k):
            if word >> j & 1:
                coeff[word] = (coeff[word]-coeff[word ^ (1 << j)]) % 32
    # A singleton can have zero *trace* weight while remaining an active
    # right-decoder input. Only nonlinear support creates new state ports.
    if set(i for i, c in enumerate(coeff) if c and i.bit_count() >= 2) != set(MASKS[4:]):
        raise AssertionError('unexpected finite trace support')
    for bits in product((0, 1), repeat=g):
        valid = all(bits[out] == bits[a]*bits[b] for a, b, out in (
            (0, 1, 4), (0, 2, 5), (1, 2, 6), (0, 3, 7)))
        energy = _energy(RELATION_CELL, bits)
        if energy < 0 or (energy == 0) != valid:
            raise AssertionError('eight-state relation cell failed its full cube')
    gauged = _complement(RELATION_CELL, GAUGE)
    constant, linear, pairs = _zero_auxiliary_terms(gauged, g)
    # Q(s xor x): (s xor a)(s xor b) = ab+s-sa-sb.
    shared_linear = linear + [sum(linear)+sum(pairs.values())] + [0]*3
    shared_pairs = dict(pairs)
    for i in range(g):
        shared_pairs[i, g] = -2*linear[i]-sum(
            c for (a, b), c in pairs.items() if i in (a, b))
    q = tuple(_zero_auxiliary_vector(constant, shared_linear, shared_pairs))
    a = [4*mask if mask.bit_count() == 1 else 0 for mask in MASKS]
    b = [16*coeff[mask] % m for mask in MASKS]
    signs = [1-2*((GAUGE >> i) & 1) for i in range(g)]
    ro = (1+sum(a[i] for i in range(g) if GAUGE >> i & 1)) % m
    to = (2+sum(b[i] for i in range(g) if GAUGE >> i & 1)) % m
    right = [a[i]*signs[i] % m for i in range(g)]
    trace = [b[i]*signs[i] % m for i in range(g)]
    right += [-(2*ro+sum(right)) % m, 64, 128, 256]
    trace += [-(2*to+sum(trace)) % m, 0, 0, 0]
    left = tuple((t-r) % m for t, r in zip(trace, right))
    zeros, covered = [], set()
    for bits in product((0, 1), repeat=12):
        energy = _energy(q, bits)
        x = (to-ro+sum(w*v for w, v in zip(left, bits))) % m
        y = (ro+sum(w*v for w, v in zip(right, bits))) % m
        if energy < 0 or (energy == 0 and x*y % m != 1):
            raise AssertionError('finite shared source has an invalid energy')
        if energy == 0:
            zeros.append(bits)
            covered.add((x, y))
    expected = {(x, pow(x, -1, m)) for x in range(1, m, 2)}
    if covered != expected or len(zeros) != 256:
        raise AssertionError('finite shared source misses inverse pairs')
    return q, left, tuple(right), (to-ro) % m, ro, tuple(zeros)


@lru_cache(maxsize=1)
def sector_trace_1024_shared():
    """16 overlapping ports, independently audited; no solver or catalog.

    Splitting ab's trace weight960 into896+64 exposes one more radix digit.
    The twelve-state relation cell and its common-XOR sign lift give a
    27-port disjoint maxQ2 leaf after all COPY and offset costs are counted.
    This finite improvement does not assert an all-width recurrence.
    """
    m, g = 1024, 12
    trace_weights = (208, 576, 256, 0, 0, 896, 384, 256, 768, 512, 512, 64)
    right_weights = (4, 8, 16, 32, 64, 0, 0, 0, 0, 0, 0, 0)
    for bits in product((0, 1), repeat=g):
        word = sum(bits[i] << i for i in range(5))
        valid = all(bits[i] == int(word & mask == mask)
                    for i, mask in enumerate(MASKS_1024))
        value = _energy(RELATION_CELL_1024, bits)
        if value < 0 or (value == 0) != valid:
            raise AssertionError('twelve-state multi-output cell failed its full cube')
        if valid:
            u = 1+sum(w*b for w, b in zip(right_weights, bits))
            if (u+pow(u, -1, m)-2-sum(w*b for w, b in zip(trace_weights, bits))) % m:
                raise AssertionError('finite split-product trace identity failed')
    gauged = _complement(RELATION_CELL_1024, GAUGE_1024, g)
    constant, linear, pairs = _zero_auxiliary_terms(gauged, g)
    shared_linear = linear+[sum(linear)+sum(pairs.values())]+[0]*3
    shared_pairs = dict(pairs)
    for i in range(g):
        shared_pairs[i, g] = -2*linear[i]-sum(
            c for (a, b), c in pairs.items() if i in (a, b))
    q = tuple(_zero_auxiliary_vector(constant, shared_linear, shared_pairs))
    signs = [1-2*((GAUGE_1024 >> i) & 1) for i in range(g)]
    ro = (1+sum(right_weights[i] for i in range(g) if GAUGE_1024 >> i & 1)) % m
    to = (2+sum(trace_weights[i] for i in range(g) if GAUGE_1024 >> i & 1)) % m
    right = [w*s % m for w, s in zip(right_weights, signs)]
    trace = [w*s % m for w, s in zip(trace_weights, signs)]
    right += [-(2*ro+sum(right)) % m, 128, 256, 512]
    trace += [-(2*to+sum(trace)) % m, 0, 0, 0]
    left = tuple((t-r) % m for t, r in zip(trace, right))
    zeros, covered = [], set()
    for bits in product((0, 1), repeat=16):
        value = _energy(q, bits)
        x = (to-ro+sum(w*b for w, b in zip(left, bits))) % m
        y = (ro+sum(w*b for w, b in zip(right, bits))) % m
        if value < 0 or (value == 0 and x*y % m != 1):
            raise AssertionError('finite1024 shared source has an invalid energy')
        if value == 0:
            zeros.append(bits); covered.add((x, y))
    if len(zeros) != 512 or covered != {(x, pow(x, -1, m)) for x in range(1, m, 2)}:
        raise AssertionError('finite1024 source misses unit inverse pairs')
    return q, left, tuple(right), (to-ro) % m, ro, tuple(zeros)


def _disjoint_source(source, modulus, expected_width):
    """Exact COPY lift plus 1-AB offset penalty for an audited finite source."""
    q, source_left, source_right, lo, ro, zeros = source
    n = len(source_left)
    left_nodes = [i for i, w in enumerate(source_left) if w]
    right_nodes = [i for i, w in enumerate(source_right) if w]
    left_basis = (lo, *(source_left[i] for i in left_nodes))
    right_basis = (ro, *(source_right[i] for i in right_nodes))
    split = len(left_basis)
    left_ports = {node: slot+1 for slot, node in enumerate(left_nodes)}
    right_ports = {node: split+slot+1 for slot, node in enumerate(right_nodes)}
    home = [left_ports.get(i, right_ports.get(i)) for i in range(n)]
    constant, old_linear, old_pairs = _zero_auxiliary_terms(q, n)
    linear = [0]*(len(left_basis)+len(right_basis))
    pairs = {}
    for i, c in enumerate(old_linear):
        linear[home[i]] += c
    for (i, j), c in old_pairs.items():
        pairs[tuple(sorted((home[i], home[j])))] = c
    for node in set(left_ports) & set(right_ports):
        i, j = left_ports[node], right_ports[node]
        linear[i] += 1
        linear[j] += 1
        pairs[i, j] = -2
    pairs[0, split] = -1
    coefficients = tuple(_zero_auxiliary_vector(constant+1, linear, pairs))
    witnesses = []
    for bits in zeros:
        row = (1, *(bits[i] for i in left_nodes), 1, *(bits[i] for i in right_nodes))
        if _energy(coefficients, row) != 0:
            raise AssertionError('COPY/offset lift changed a source zero')
        witnesses.append(row)
    for basis in (left_basis, right_basis):
        residues = {0}
        for w in basis:
            residues |= {(v+w) % modulus for v in tuple(residues)}
        if residues != set(range(modulus)):
            raise AssertionError('finite wrapped radix misses residues')
    if len(linear) != expected_width or max(map(abs, coefficients)) != 2:
        raise AssertionError('finite disjoint count/coefficient contract changed')
    # Match the legacy full-cube audit's ascending little-endian raw words.
    witnesses.sort(key=lambda row: sum(bit << i for i, bit in enumerate(row)))
    return left_basis, right_basis, coefficients, tuple(witnesses)


@lru_cache(maxsize=1)
def sector_trace_128_disjoint():
    """15 explicit radix ports, maxQ2, 27 nonzeros and L1=38; no solver/cache."""
    return _disjoint_source(sector_trace_128_shared(), 128, 15)


@lru_cache(maxsize=1)
def sector_trace_512_disjoint():
    """22 explicit radix ports; no solver or catalog dependency."""
    return _disjoint_source(sector_trace_512_shared(), 512, 22)


@lru_cache(maxsize=1)
def sector_trace_1024_disjoint():
    """27 explicit radix ports, maxQ2, 79 nonzeros and L1=112."""
    return _disjoint_source(sector_trace_1024_shared(), 1024, 27)
