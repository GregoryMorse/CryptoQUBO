"""Solver-free shared-decoder unit inverse leaves modulo small odd prime cubes."""

from collections import defaultdict
from itertools import combinations, product
import time

from sat_qubo.modular_cache import _zero_auxiliary_vector


def _program(p):
    # Keep publication/full verification explicit and bounded. The arithmetic
    # identity is general, but this is not a practical large-p construction.
    if type(p) is not int or p not in (3, 5, 7):
        raise ValueError("small prime-cube compiler supports 3, 5, and 7")
    m, d = p**3, (p-1)//2
    n = 0
    q = defaultdict(int)
    linear = defaultdict(int)
    gates, and_ports = [], {}
    constant = 0

    def wire():
        nonlocal n
        v, n = n, n+1
        return v

    def add(i, j, value):
        if i == j:
            linear[i] += value
        else:
            q[tuple(sorted((i, j)))] += value

    def at_most_one(ports):
        for i, j in combinations(ports, 2):
            add(i, j, 1)

    def and_port(a, b):
        if a == b:
            return a
        key = tuple(sorted((a, b)))
        if key not in and_ports:
            z = and_ports[key] = wire()
            add(a, b, 1)
            add(a, z, -2)
            add(b, z, -2)
            linear[z] += 3
            gates.append(("and", a, b, z))
        return and_ports[key]

    def square(terms):
        for i, a in terms.items():
            linear[i] += a*a
        for (i, a), (j, b) in combinations(terms.items(), 2):
            add(i, j, 2*a*b)

    root_sign = wire()
    root_mags = {j: wire() for j in range(2, d+1)}
    low_mags = {j: wire() for j in range(1, d+1)}
    low_signs = {j: wire() for j in low_mags}
    high = {}
    remaining = p-1
    while remaining:
        w = min(remaining, sum(high.values())+1)
        high[wire()] = w
        remaining -= w
    raw = n

    at_most_one(root_mags.values())
    at_most_one(low_mags.values())
    for j, v in low_signs.items():
        linear[v] += 1
        add(v, low_mags[j], -1)  # sign implies its magnitude bit
    root_products = {j: and_port(root_sign, v) for j, v in root_mags.items()}

    def signed_root(power_labels):
        out = {root_sign: -2}
        for j, weight in power_labels.items():
            out[root_mags[j]] = weight-1
            out[root_products[j]] = -2*(weight-1)
        return 1, out

    alpha = signed_root({j: j for j in root_mags})
    beta = signed_root({j: pow(j, -1, m) for j in root_mags})
    beta2 = 1, {v: pow(j, -2, p*p)-1 for j, v in root_mags.items()}
    beta3 = signed_root({j: pow(j, -3, p) for j in root_mags})
    u = 0, {**{v: j for j, v in low_mags.items()}, **{v: -2*j for j, v in low_signs.items()}}
    u2 = 0, {v: j*j for j, v in low_mags.items()}
    v = -d, high
    recoding = {}
    if p == 7:
        # The inverse cube is a sign: j=2 maps to +1 and j=3 to -1.
        # Reuse the existing AND carry to enforce r=s XOR h_3.
        h3, c3 = root_mags[3], root_products[3]
        r = wire()
        recoding = {r: 1, root_sign: -1, h3: -1, c3: 2}
        square(recoding)
        gates.append(("xor", root_sign, h3, r))
        beta3 = 1, {r: -2}

    def accum(dest, terms, multiplier):
        offset, weights = terms
        dest[None] += multiplier*offset
        for i, w in weights.items():
            dest[i] += multiplier*w

    def times(dest, a, b, multiplier):
        ac, aa = a
        bc, bb = b
        dest[None] += multiplier*ac*bc
        for x, w in aa.items():
            dest[x] += multiplier*w*bc
        for y, w in bb.items():
            dest[y] += multiplier*w*ac
        # Combine with existing shares if the same product is reused.
        for x, a1 in aa.items():
            for y, b1 in bb.items():
                w = multiplier*a1*b1 % m
                if w:
                    dest[and_port(x, y)] += w

    left, right = defaultdict(int), defaultdict(int)
    accum(left, alpha, 1)
    accum(left, u, p)
    accum(left, v, p*p)
    # Expose the compressed sign as an actual decoder coordinate by an
    # exact high-digit relabeling along its homogeneous zero relation.
    accum(left, (0, recoding), p*p)
    accum(right, beta, 1)
    times(right, beta2, u, -p)
    times(right, beta2, v, -p*p)
    times(right, beta3, u2, p*p)

    l, rr = (tuple(row[i] % m for i in range(n)) for row in (left, right))
    if any(not a and not b for a, b in zip(l, rr)):
        raise AssertionError("prime cube unexpectedly has a hidden coordinate")
    coefficients = _zero_auxiliary_vector(constant, tuple(linear[i] for i in range(n)), q)
    leaf = dict(modulus=m, target=1, variables=n, auxiliary_bits=0,
                left_offset=left[None] % m, left_weights=l,
                right_offset=right[None] % m, right_weights=rr,
                coefficients=coefficients, source_variables=n,
                construction_type="constructive_signed_digit_prime_cube",
                interface="two_overlapping_linear_residue_decoders",
                uniform_linear_recurrence_proved=False, legacy_disjoint_radix_entry=False,
                odd_prime_cube={"prime": p, "version": 1})
    return leaf, (raw, root_sign, root_mags, low_mags, low_signs, tuple(high.items()), gates)


def construct(prime):
    """Return the canonical k=1 polynomial with a replayable typed proof."""
    return _program(prime)[0]


def verify(leaf, *, deadline=None):
    """Rebuild every nonnegative atom; replay the exact complete zero graph."""
    from sat_qubo.shared_inverse_leaf import residues
    from sat_qubo.modular_cache import _zero_auxiliary_terms

    proof = leaf["odd_prime_cube"]
    if proof.get("version")==2:
        from compiler.prime_square_cube_lift import verify as verify_cross_digit
        return verify_cross_digit(leaf,deadline=deadline)
    if proof.get("version") != 1 or set(proof) != {"version", "prime"}:
        raise ValueError("invalid prime cube proof format")
    reference, program = _program(proof["prime"])
    for k in ("modulus", "target", "variables", "auxiliary_bits", "left_offset", "right_offset",
              "left_weights", "right_weights", "coefficients"):
        value = leaf[k]
        if isinstance(value, (tuple, list)):
            if any(type(x) is not int for x in value) or tuple(value) != tuple(reference[k]):
                raise ValueError(f"prime cube certificate changed {k}")
        elif type(value) is not int or value != reference[k]:
            raise ValueError(f"prime cube certificate changed {k}")
    raw, _sign, mag, low, signs, _high, gates = program
    p, m, n = proof["prime"], leaf["modulus"], leaf["variables"]
    offset, linear, q = _zero_auxiliary_terms(leaf["coefficients"], n)
    edges = [(i, j, w) for (i, j), w in q.items() if w]
    covered, zeros, rows = {}, [], 0
    # The implication/AMO atoms reject exactly the raw rows skipped below.
    # AND and XOR atoms give a unique extension to every retained raw row.
    for bits in product((0, 1), repeat=raw):
        if deadline is not None and time.monotonic() >= deadline:
            raise TimeoutError("prime cube complete zero graph not verified")
        rows += 1
        if sum(bits[i] for i in mag.values()) > 1 or sum(bits[i] for i in low.values()) > 1:
            continue
        if any(bits[signs[j]] > bits[i] for j, i in low.items()):
            continue
        state = list(bits) + [0]*(n-raw)
        for op, a, b, z in gates:
            state[z] = state[a] & state[b] if op == "and" else state[a] ^ state[b]
        word = sum(v << i for i, v in enumerate(state))
        x, y = residues(leaf, state)
        energy = offset + sum(a*b for a, b in zip(linear, state))
        energy += sum(w*state[i]*state[j] for i, j, w in edges)
        if energy != 0 or x*y % m != 1:
            raise ValueError("prime cube false zero or invalid program witness")
        covered.setdefault((x, y), word)
        zeros.append(word)
    expected = {(x, pow(x, -1, m)) for x in range(m) if x % p}
    if set(covered) != expected:
        raise ValueError("prime cube omitted exact unit pairs")
    return dict(status="verified", proof_method="integer_truncated_prime_cube_inverse",
                base_cube_assignments=rows, all_zero_words=sorted(zeros), unit_pairs=len(covered),
                witnesses=sorted((a, b, w) for (a, b), w in covered.items()),
                invalid_semantic_gap_lower_bound=1, integer_arithmetic=True,
                complete_feature_matrix_allocated=False)
