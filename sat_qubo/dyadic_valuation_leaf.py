"""Sparse on-demand valuation routing for NON-UNIT dyadic product targets.

Given an exact unit leaf modulo 2**q, construct ab=2**t*c modulo 2**(q+t)
for any odd c. A domain wall chooses v2(a); complementary high digits supply
the remaining freedom. Every product state appears in a residue decoder:
there are no hidden auxiliary coordinates. The two ports OVERLAP.

For fixed q this is a solver-free linear-size family, NOT a uniform linear
unit-inverse construction. In particular t=0 only returns the parent; it
does not solve the main open unit-leaf problem. No dense QUBO is allocated.
"""
from __future__ import annotations

from copy import deepcopy
import hashlib
import json
from math import gcd
from pathlib import Path
from .modular_cache import _zero_auxiliary_terms
from .shared_inverse_leaf import verify_shared_leaf
from .dyadic_routed_valuation import ROUTED_FORMATS

VALUATION_CATALOG = Path(__file__).with_name('data') / 'qubo_mod_n_eq_k_valuation_recipes.json'


def free_unit_leaf(q):
    """Exact affine Boolean inverse cube, only for 1 <= q <= 6.

    Exhaustively check the <=32 source assignments on every construction;
    the affine identity fails at q=7, so do not extend this formula silently.
    """
    if type(q) is not int or not 1 <= q <= 6:
        raise ValueError('the affine free unit cube is valid only for q=1..6')
    modulus = 1 << q
    left = [1 << j for j in range(1, q)]
    right = [(pow(1 + w, -1, modulus) - 1) % modulus for w in left]
    for word in range(1 << len(left)):
        a = 1 + sum(w * (word >> i & 1) for i, w in enumerate(left))
        b = 1 + sum(w * (word >> i & 1) for i, w in enumerate(right))
        if a * b % modulus != 1:
            raise ValueError('free unit cube identity failed')
    n = len(left)
    return dict(modulus=modulus, target=1, variables=n, auxiliary_bits=0,
                left_offset=1, right_offset=1, left_weights=left, right_weights=right,
                coefficients=[0] * (n * (n + 1) // 2 + 1))


def compile_valuation_leaf(parent, valuation, *, target_unit=1, bounded_fanout=False):
    """Independently audit the parent, then compile a sparse shared-decoder leaf.

    Native variables: n+(n+3)t, or nm+(n+3)t with bounded fanout, where m is
    the smallest positive odd integer >=t. Parent coordinates are replicated
    along COPY chains in the latter form; all copies remain decoder-visible.
    Runtime/storage are proportional to the returned sparse representation.
    """
    p = parent['modulus']
    if (type(p) is not int or p < 2 or p & (p - 1)
            or type(valuation) is not int or not 0 <= valuation <= 8192
            or type(target_unit) is not int or not target_unit & 1):
        raise ValueError('dyadic parent, nonnegative bounded valuation, odd target required')
    q = p.bit_length() - 1
    if q > 24 or q + valuation > 8192:
        raise ValueError('explicit decoder bit-size guard exceeded')
    if (parent['target'] != 1 or parent['auxiliary_bits']
            or any(parent[side + '_offset'] % 2 != 1 for side in ('left', 'right'))
            or any(w % 2 for side in ('left', 'right') for w in parent[side + '_weights'])):
        raise ValueError('aux-free odd-offset/even-weight unit parent required')
    audit = verify_shared_leaf(parent)
    n = parent['variables']
    t = valuation
    m = max(1, t if t % 2 else t + 1) if bounded_fanout else 1
    total = n * m + (n + 3) * t
    if total > 250000:
        raise ValueError('explicit sparse-output size guard exceeded')
    modulus = p << t
    copies = [list(range(i * m, (i + 1) * m)) for i in range(n)]
    cursor = n * m
    selectors = list(range(cursor, cursor + t)); cursor += t
    highs = list(range(cursor, cursor + t)); cursor += t
    products = []
    for j in range(t):
        products.append(list(range(cursor, cursor + n))); cursor += n
    high_products = list(range(cursor, cursor + t)); cursor += t
    assert cursor == total
    linear = [0] * total
    pairs = {}
    left = [0] * total
    right = [0] * total
    constant, source_linear, source_pairs = _zero_auxiliary_terms(parent['coefficients'], n)

    def pair(a, b, value):
        if a == b:
            linear[a] += value
        else:
            key = (min(a, b), max(a, b))
            pairs[key] = pairs.get(key, 0) + value

    def neg_and(s, x, z):
        # s - sx - 2sz + 2xz + z >= 0; zero iff z=s(1-x).
        linear[s] += 1
        linear[z] += 1
        pair(s, x, -1); pair(s, z, -2); pair(x, z, 2)

    A, B = parent['left_weights'], parent['right_weights']
    alpha, beta = parent['left_offset'], parent['right_offset']
    for i in range(n):
        linear[copies[i][0]] += source_linear[i]
        for j, port in enumerate(copies[i]):
            sign = 1 if j < (m + 1) // 2 else -1
            left[port] += sign * A[i]
            right[port] += sign * (1 << t) * B[i]
        for a, b in zip(copies[i], copies[i][1:]):
            linear[a] += 1; linear[b] += 1; pair(a, b, -2)
    for (i, j), value in source_pairs.items():
        if value:
            pair(copies[i][0], copies[j][0], value)
    for j, s in enumerate(selectors):
        left[s] += (1 << j) * (alpha + sum(A) - p)
        right[s] += (1 << (t - 1 - j)) * (-beta - sum(B) + p)
        for i, z in enumerate(products[j]):
            x = copies[i][j if bounded_fanout else 0]
            neg_and(s, x, z)
            left[z] -= (1 << j) * A[i]
            right[z] += (1 << (t - 1 - j)) * B[i]
        h, z = highs[j], high_products[j]
        neg_and(s, h, z)
        left[h] += p << j
        left[z] += p << j
        right[z] -= p << (t - 1 - j)
        if j:
            # Forbid 0 -> 1 in the selector word: prefix ones select i.
            linear[s] += 1; pair(selectors[j - 1], s, -1)
    left = [w % modulus for w in left]
    right = [target_unit * w % modulus for w in right]
    if any(not a and not b for a, b in zip(left, right)):
        raise ValueError('unexpected hidden auxiliary coordinate')
    return dict(format='cryptoqubo.sparse-dyadic-valuation-leaf.v1',
                modulus=modulus, target=((1 << t) * target_unit) % modulus,
                variables=total, auxiliary_bits=0,
                interface='two_overlapping_linear_residue_decoders',
                legacy_disjoint_radix_entry=False,
                left_offset=alpha % modulus, right_offset=((1 << t) * beta * target_unit) % modulus,
                left_weights=left, right_weights=right,
                constant=constant, linear=linear,
                quadratic=[[i, j, v] for (i, j), v in sorted(pairs.items()) if v],
                unit_parent=deepcopy(parent), parent_verification=audit,
                residual_width=q, valuation=t, target_unit=target_unit % modulus,
                bounded_fanout=bool(bounded_fanout), replicas=m,
                layout=dict(copies=copies, selectors=selectors, highs=highs,
                            products=products, high_products=high_products),
                uniform_linear_unit_inverse_compiler_proved=False)


def decode(leaf, bits):
    if len(bits) != leaf['variables'] or any(b not in (0, 1) for b in bits):
        raise ValueError('complete Boolean word required')
    return tuple((leaf[side + '_offset'] + sum(w * b for w, b in zip(leaf[side + '_weights'], bits)))
                 % leaf['modulus'] for side in ('left', 'right'))


def energy(leaf, bits):
    if len(bits) != leaf['variables'] or any(b not in (0, 1) for b in bits):
        raise ValueError('complete Boolean word required')
    return (leaf['constant'] + sum(w * b for w, b in zip(leaf['linear'], bits))
            + sum(v * bits[i] * bits[j] for i, j, v in leaf['quadratic']))


def witness(leaf, a, b, *, parent_index=None):
    """Construct a zero word for ANY matching semantic pair, without a solver.

    The parent audit supplies its finite witness table. Account for wrapped
    affine parent sums when assigning high digits; dropping that wrap is wrong.
    """
    if leaf['format'] in ROUTED_FORMATS:
        from .dyadic_routed_valuation import routed_witness
        return routed_witness(leaf, a, b, parent_index=parent_index)
    modulus, t, q = leaf['modulus'], leaf['valuation'], leaf['residual_width']
    if (type(a) is not int or type(b) is not int or not 0 <= a < modulus
            or not 0 <= b < modulus or a * b % modulus != leaf['target']):
        raise ValueError('matching canonical semantic pair required')
    i = (a & -a).bit_length() - 1
    if not 0 <= i <= t:
        raise ValueError('unexpected product valuation')
    b0 = b * pow(leaf['target_unit'], -1, modulus) % modulus
    u, v = (a >> i) % (1 << q), (b0 >> (t - i)) % (1 << q)
    rows = leaf['parent_verification']['witnesses']
    word = (next(w for x, y, w in rows if (x, y) == (u, v)) if parent_index is None
            else parent_index[u, v])
    parent = leaf['unit_parent']
    x = [(word >> j) & 1 for j in range(parent['variables'])]
    U = parent['left_offset'] + sum(w * z for w, z in zip(parent['left_weights'], x))
    V = parent['right_offset'] + sum(w * z for w, z in zip(parent['right_weights'], x))
    ahigh = ((a - (U << i)) % modulus) >> (q + i)
    bhigh = ((b0 - (V << (t - i))) % modulus) >> (q + t - i)
    bits = [0] * leaf['variables']
    layout = leaf['layout']
    for value, ports in zip(x, layout['copies']):
        for port in ports:
            bits[port] = value
    for j, port in enumerate(layout['selectors']):
        s = int(j < i); bits[port] = s
        h = (bhigh >> (i - 1 - j) & 1) if j < i else (ahigh >> (j - i) & 1)
        bits[layout['highs'][j]] = h
        bits[layout['high_products'][j]] = s * (1 - h)
        for z, value in zip(layout['products'][j], x):
            bits[z] = s * (1 - value)
    if decode(leaf, bits) != (a, b) or energy(leaf, bits) != 0:
        raise ValueError('constructed semantic witness failed exact replay')
    return tuple(bits)


def modular_product_pairs(modulus, target):
    """Enumerate all semantic solutions in O(modulus + solution count) calls.

    For fixed a, divide the congruence by gcd(a,modulus). The reduced
    multiplier is a unit, and its single solution lifts by an arithmetic
    progression. This does not rely on any QUBO or witness chart.
    """
    if type(modulus) is not int or modulus<2 or type(target) is not int:
        raise ValueError('integer modulus and target required')
    target%=modulus
    for a in range(modulus):
        d=gcd(a,modulus)
        if target%d:continue
        reduced=modulus//d
        first=0 if reduced==1 else (target//d)*pow(a//d,-1,reduced)%reduced
        for b in range(first,modulus,reduced):yield a,b


def verify_all_valuation_witnesses(leaf):
    """Construct and replay every pair without a quadratic grid scan."""
    index={(a,b):w for a,b,w in leaf['parent_verification']['witnesses']}
    count=0
    for a,b in modular_product_pairs(leaf['modulus'],leaf['target']):
        witness(leaf,a,b,parent_index=index);count+=1
    return count


def metrics(leaf):
    """Integer-only sparse physical metrics (Ising values in quarter units)."""
    degree = [0] * leaf['variables']
    fields4 = [2 * v for v in leaf['linear']]
    couplers = []
    for i, j, v in leaf['quadratic']:
        degree[i] += 1; degree[j] += 1
        fields4[i] += v; fields4[j] += v; couplers.append(abs(v))
    return dict(variables=leaf['variables'], auxiliary_bits=leaf['auxiliary_bits'],
                maxQ=max([abs(v) for v in leaf['linear']] + couplers + [0]),
                max_raw_including_constant=max([abs(leaf['constant'])] +
                                              [abs(v) for v in leaf['linear']] + couplers + [0]),
                quadratic_terms=len(couplers), max_degree=max(degree, default=0),
                max_abs_h_times4=max(map(abs, fields4), default=0),
                max_abs_J_times4=max(couplers, default=0),
                dense_matrix_allocated=False)


def verify_valuation_components(leaf):
    """Exact compositional certificate, including symbolic decoder identities.

    Re-audit the parent cube, independently reconstruct local penalties from
    their eight-/four-row truth tables, and compare the complete polynomial.
    Prove both decoders on every domain-wall position by initial affine
    coefficients plus each adjacent-position difference. There is no random
    testing, sampled positivity assumption, or full child-cube allocation.
    """
    if leaf['format'] in ROUTED_FORMATS:
        from .dyadic_routed_valuation import verify_routed_valuation
        return verify_routed_valuation(leaf)
    parent = leaf['unit_parent']
    audit = verify_shared_leaf(parent)
    q, t, n = leaf['residual_width'], leaf['valuation'], parent['variables']
    p, modulus = parent['modulus'], leaf['modulus']
    if (type(q) is not int or not 1 <= q <= 24 or p != 1 << q
            or type(t) is not int or not 0 <= t <= 8192 or q + t > 8192
            or modulus != p << t or parent['target'] != 1 or parent['auxiliary_bits']
            or any(parent[s + '_offset'] % 2 != 1 for s in ('left', 'right'))
            or any(w % 2 for s in ('left', 'right') for w in parent[s + '_weights'])):
        raise ValueError('invalid source relation or dyadic parameters')
    nvars = leaf['variables']
    bounded = leaf['bounded_fanout']
    m = max(1, t if t % 2 else t + 1) if bounded else 1
    c = leaf['target_unit']
    if (type(c) is not int or not 0 < c < modulus or not c & 1
            or leaf['target'] != ((1 << t) * c) % modulus
            or leaf['replicas'] != m or nvars != n * m + (n + 3) * t):
        raise ValueError('incorrect target or native coordinate count')
    layout = leaf['layout']
    X, S, H, W, Z = [layout[k] for k in ('copies', 'selectors', 'highs', 'products', 'high_products')]
    if (len(X) != n or any(len(a) != m for a in X) or len(W) != t
            or any(len(a) != n for a in W) or any(len(a) != t for a in (S, H, Z))):
        raise ValueError('inconsistent component layout')
    ports = [v for a in X for v in a] + S + H + [v for a in W for v in a] + Z
    if any(type(v) is not int for v in ports) or sorted(ports) != list(range(nvars)):
        raise ValueError('components must partition all physical coordinates')
    if (len(leaf['linear']) != nvars or any(type(v) is not int for v in leaf['linear'])
            or type(leaf['constant']) is not int):
        raise ValueError('complete exact integer sparse polynomial required')
    actual = {}
    for triple in leaf['quadratic']:
        if (len(triple) != 3 or any(type(v) is not int for v in triple)
                or not 0 <= triple[0] < triple[1] < nvars or not triple[2]
                or (triple[0], triple[1]) in actual):
            raise ValueError('canonical distinct nonzero couplers required')
        actual[triple[0], triple[1]] = triple[2]
    coefficients = {(): leaf['constant']}
    for i, value in enumerate(leaf['linear']):
        coefficients[i,] = value
    coefficients.update(actual)
    expected = {}

    def add(indices, value):
        key = tuple(sorted(indices))
        expected[key] = expected.get(key, 0) + value

    source_q = parent['coefficients']
    for i in range(n):
        add((X[i][0],), source_q[i])
    at = n
    for i in range(n):
        for j in range(i + 1, n):
            add((X[i][0], X[j][0]), source_q[at]); at += 1
    add((), source_q[-1])

    def add_truth_cell(cell_ports, values):
        # Independent multilinear interpolation of a nonnegative truth table.
        if any(type(v) is not int or v < 0 for v in values):
            raise ValueError('nonnegative exact local table required')
        coefs = list(values)
        for i in range(len(cell_ports)):
            for word in range(len(values)):
                if word >> i & 1:
                    coefs[word] -= coefs[word ^ (1 << i)]
        for mask, value in enumerate(coefs):
            support = [cell_ports[i] for i in range(len(cell_ports)) if mask >> i & 1]
            if len(support) > 2 and value:
                raise ValueError('component is not quadratic')
            add(support, value)

    neg_table = []
    for word in range(8):
        s, x, z = [(word >> i) & 1 for i in range(3)]
        neg_table.append(0 if z == s * (1 - x) else (3 if (s, x, z) == (0, 1, 1) else 1))
    for chain in X:
        for a, b in zip(chain, chain[1:]):
            add_truth_cell((a, b), [0, 1, 1, 0])
    for j in range(t):
        for i in range(n):
            add_truth_cell((S[j], X[i][j if bounded else 0], W[j][i]), neg_table)
        add_truth_cell((S[j], H[j], Z[j]), neg_table)
        if j:
            add_truth_cell((S[j - 1], S[j]), [0, 0, 1, 0])
    if {k: v for k, v in coefficients.items() if v} != {k: v for k, v in expected.items() if v}:
        raise ValueError('child energy is not exactly the sum of certified components')
    for side in ('left', 'right'):
        weights = leaf[side + '_weights']
        offset = leaf[side + '_offset']
        if (len(weights) != nvars or type(offset) is not int or not 0 <= offset < modulus
                or any(type(v) is not int or not 0 <= v < modulus for v in weights)):
            raise ValueError('noncanonical affine decoder')
        scale = 1 if side == 'left' else c
        multiplier = 1 if side == 'left' else 1 << t
        a = parent[side + '_offset']
        basis = parent[side + '_weights']
        if (offset - scale * multiplier * a) % modulus:
            raise ValueError('incorrect initial affine decoder offset')
        for i in range(n):
            if (sum(weights[v] for v in X[i]) - scale * multiplier * basis[i]) % modulus:
                raise ValueError('COPY-restricted initial decoder coefficient mismatch')
        for j in range(t):
            initial_high = (p << j) if side == 'left' else 0
            if (weights[H[j]] - initial_high) % modulus:
                raise ValueError('initial high digit mismatch')
            delta = (1 << j) if side == 'left' else -(1 << (t - 1 - j)) * c
            delta_high = -(p << j) if side == 'left' else (p << (t - 1 - j)) * c
            delta_constant = weights[S[j]] + sum(weights[v] for v in W[j]) + weights[Z[j]]
            if (delta_constant - delta * a) % modulus:
                raise ValueError('domain-wall decoder offset difference mismatch')
            if (-weights[Z[j]] - delta_high) % modulus:
                raise ValueError('domain-wall high digit difference mismatch')
            for i in range(n):
                if (-weights[W[j][i]] - delta * basis[i]) % modulus:
                    raise ValueError('domain-wall decoder coefficient difference mismatch')
    if (leaf['auxiliary_bits'] != 0 or any(not a and not b for a, b in
            zip(leaf['left_weights'], leaf['right_weights']))):
        raise ValueError('unexpected hidden auxiliary coordinate')
    return dict(status='exact_compositional_soundness_and_completeness_verified',
                parent_cube_assignments=audit['complete_cube_assignments'],
                parent_unit_pairs=audit['unit_pairs'],
                valid_semantic_pairs=(t + 1) * (1 << (q + t - 1)),
                local_product_cells=t * (n + 1), local_COPY_cells=n * (m - 1),
                domain_wall_cells=max(0, t - 1),
                all_domain_wall_decoder_positions_proved=True,
                complete_polynomial_identity=True,
                child_full_cube_enumerated=False, integer_arithmetic=True,
                scope='non-unit targets when t>0; unit case t=0 simply returns its parent')


def compile_catalog_valuation_leaf(modulus, target, *, path=VALUATION_CATALOG,
                                    shared_path=None, bounded_fanout=False):
    """Compile a published recipe on demand, including arbitrary odd retargeting.

    The parent file hash is checked before loading a finite shared parent.
    Both the parent cube and complete component identities are reverified.
    The legacy disjoint-radix catalog and its callers remain unchanged.
    """
    if (type(modulus) is not int or modulus < 2 or modulus & (modulus - 1)
            or type(target) is not int or target % modulus == 0):
        raise ValueError('dyadic modulus and nonzero target required')
    target %= modulus
    t = (target & -target).bit_length() - 1
    data = json.loads(Path(path).read_text(encoding='utf-8'))
    if data.get('format') != 'cryptoqubo.dyadic-valuation-constructor-catalog.v1':
        raise ValueError('not a valuation recipe catalog')
    choices = [r for r in data['entries'] if (r['modulus'], r['target']) == (modulus, 1 << t)]
    if len(choices) != 1:
        raise ValueError('no unique non-unit recipe for the requested target class')
    recipe = choices[0]
    if (recipe['valuation'] != t or recipe['residual_width'] + t != modulus.bit_length() - 1
            or recipe['bounded_fanout'] is not False):
        raise ValueError('inconsistent published constructor parameters')
    if recipe['parent_kind'] == 'free_affine_unit_cube':
        parent = free_unit_leaf(recipe['residual_width'])
    elif recipe['parent_kind'] == 'shared_unit_catalog':
        if shared_path is None:
            from .shared_inverse_leaf import SHARED_CATALOG
            shared_path = SHARED_CATALOG
        raw = Path(shared_path).read_bytes()
        if ('parent_leaf_sha256' not in recipe
                and hashlib.sha256(raw).hexdigest()!=recipe['parent_catalog_sha256']):
            raise ValueError('unit parent catalog changed; re-audit this recipe')
        source = json.loads(raw)
        if source.get('format') != 'cryptoqubo.shared-inverse-leaf-catalog.v1':
            raise ValueError('incorrect shared parent format')
        candidates = [e for e in source['entries'] if e['modulus'] == 1 << recipe['residual_width']]
        if len(candidates) != 1:
            raise ValueError('no unique exact unit parent')
        parent = candidates[0]
        if 'parent_leaf_sha256' in recipe:
            from .shared_inverse_leaf import inverse_leaf_fingerprint
            if inverse_leaf_fingerprint(parent)!=recipe['parent_leaf_sha256']:
                raise ValueError('unit parent certificate changed; re-audit this recipe')
        elif hashlib.sha256(raw).hexdigest() != recipe['parent_catalog_sha256']:
            raise ValueError('unit parent catalog changed; re-audit this recipe')
    else:
        raise ValueError('unknown constructor parent kind')
    if 'affine_branch_route' in recipe:
        from .dyadic_routed_valuation import compile_routed_valuation_leaf
        leaf = compile_routed_valuation_leaf(parent, t, target_unit=target >> t,
                    route=recipe['affine_branch_route'], bounded_fanout=bounded_fanout,
                    preserve_maxq2=recipe.get('preserve_maxq2',False))
    else:
        leaf = compile_valuation_leaf(parent, t, target_unit=target >> t,
                                      bounded_fanout=bounded_fanout)
    leaf['verification'] = verify_valuation_components(leaf)
    return leaf
