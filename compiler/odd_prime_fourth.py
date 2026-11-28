"""Construct inverse leaves modulo 3**4, 5**4, and 5**5 without coefficient solving.

In x=alpha+p*alpha**3*U+p**2*V+p**3*W the scaling of U cancels
beta**3 from the inverse's mixed term. Its last digit only needs
2*U*V modulo p, which is read from three signed digit squares.
At 5**5, the shifted V coordinate removes the new cubic mixed
term by completing a square, and the first sum needs precision 25.
"""

from collections import defaultdict
from itertools import combinations, product
import time

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector


def _program(p, layout, exponent=4):
    if type(p) is not int or p not in (3, 5) or layout not in ("direct", "carry", "reverse"):
        raise ValueError("bounded prime-fourth program required")
    if layout != "direct" and p != 5:
        raise ValueError("the one-bit balanced carry is specific to p=5")
    if type(exponent) is not int or exponent not in (4, 5) or (exponent == 5 and p != 5):
        raise ValueError("the fifth-power completion requires p=5")
    fifth = exponent == 5
    m, d = p**exponent, (p-1)//2
    n, const = 0, 0
    linear, quad, atoms, products = defaultdict(int), defaultdict(int), [], {}

    def alloc():
        nonlocal n
        i, n = n, n+1
        return i

    def edge(i, j, w):
        quad[tuple(sorted((i, j)))] += w

    def amo(indices):
        for a, b in combinations(indices, 2):
            edge(a, b, 1)
            atoms.append(("mutex", (a, b), None))

    def and_bit(a, b):
        key = tuple(sorted((a, b)))
        if a == b:
            return a
        if key not in products:
            t = products[key] = alloc()
            edge(a, b, 1)
            edge(a, t, -2)
            edge(b, t, -2)
            linear[t] += 3
            atoms.append(("and", (a, b, t), None))
        return products[key]

    def square(offset, weights):
        nonlocal const
        const += offset**2
        for i, w in weights.items():
            linear[i] += w*w+2*offset*w
        for (i, a), (j, b) in combinations(weights.items(), 2):
            edge(i, j, 2*a*b)
        atoms.append(("square", tuple(weights), (offset, tuple(weights.values()))))

    def digit():
        magnitude = {i: alloc() for i in range(1, d+1)}
        sign = {i: alloc() for i in magnitude}
        amo(magnitude.values())
        for j, i in sign.items():
            linear[i] += 1
            edge(i, magnitude[j], -1)
            atoms.append(("implies", (i, magnitude[j]), None))
        return magnitude, sign

    def read(coords, degree):
        magnitude, sign = coords
        weights = {i: j**degree for j, i in magnitude.items()}
        if degree % 2:
            weights.update({i: -2*j**degree for j, i in sign.items()})
        return weights

    s = alloc()
    root = {j: alloc() for j in range(2, d+1)}
    amo(root.values())
    u_coords, v_coords = digit(), digit()
    w_coords = digit() if fifth else None
    high = {}
    remaining = p-1
    while remaining:
        w = min(remaining, sum(high.values())+1)
        high[alloc()] = w
        remaining -= w
    raw = n
    def window(a, b):
        z_coords, q = digit(), alloc()
        carry = alloc() if layout != "direct" else None
        u, v, z = (read(c, 1) for c in (a, b, z_coords))
        residual = {**u, **v, **{i: -w for i, w in z.items()}, q: -p}
        lower, scale = {}, 0
        if layout == "direct":
            square(d, residual)
        else:
            # Choose +a_Z rather than -a_Z at radix two, keeping 0 and 2
            # as the only even values of the low slice.
            reverse = layout == "reverse"
            scale = 2 if reverse else -2
            lower = {a[0][1]: 1, b[0][1]: -1 if reverse else 1,
                     z_coords[0][1]: -1 if reverse else 1, q: -1}
            high_row = {}
            for i, w in residual.items():
                quotient, remainder = divmod(w-lower.get(i, 0), 2)
                if remainder:
                    raise AssertionError("carry split changed a coefficient")
                if quotient:
                    high_row[i] = quotient
            square(0, {**lower, carry: scale})
            square(d//2, {**high_row, carry: -scale//2})
        return dict(A=a, B=b, Z=z_coords, q=q, carry=carry, lower=lower,
                    scale=scale, residual=residual, digits=(u, v), z=z)

    win = (window(u_coords, v_coords),)
    if fifth:
        win += (window(u_coords, w_coords),)
    u, v = win[0]["digits"]
    root_and = {j: and_bit(s, v) for j, v in root.items()}

    def signed_root(labels):
        return 1, {s: -2, **{v: labels[j]-1 for j, v in root.items()},
                   **{v: -2*(labels[j]-1) for j, v in root_and.items()}}

    def accum(out, offset, weights, multiplier):
        out[None] += multiplier*offset
        for i, w in weights.items():
            out[i] += multiplier*w

    def times(out, a, b, multiplier):
        a0, aa = a
        b0, bb = b
        out[None] += multiplier*a0*b0
        accum(out, 0, aa, multiplier*b0)
        accum(out, 0, bb, multiplier*a0)
        for i, w in aa.items():
            for j, w2 in bb.items():
                aij = (multiplier*w*w2) % m
                if aij:
                    out[and_bit(i, j)] += aij

    # For the fifth-power chart use the unique fourth-root lift of the
    # nontrivial root magnitude, so alpha^2 is literally a sign mod m.
    labels = {j: (next(a for a in range(j, m, p) if (a*a+1) % m == 0)
                  if fifth else j) for j in root}
    alpha = signed_root(labels)
    alpha3 = signed_root({j: pow(a, 3, m) for j, a in labels.items()})
    alpha5 = signed_root({j: pow(a, 5, m) for j, a in labels.items()})
    beta = signed_root({j: pow(a, -1, m) for j, a in labels.items()})
    beta2 = 1, {v: pow(labels[j], -2, m//p)-1 for j, v in root.items()}
    left, right = defaultdict(int), defaultdict(int)
    accum(left, *alpha, 1)
    times(left, alpha3, (0, u), p)
    accum(left, 0, v, p**2)
    if fifth:
        times(left, alpha, (0, read(u_coords, 2)), -p**2)
        accum(left, 0, read(w_coords, 1), p**3)
    accum(left, -d, high, m//p)
    left_before_zero_rows = dict(left)
    # Expose the signed sum and its carry as explicitly counted decoder
    # ports. These rows vanish on the certified zero graph.
    for k, item in enumerate(win):
        # For the two windows use different vanishing rows. Z and q
        # remain labelled, without changing the arithmetic chart.
        accum(left, d, item["residual"], p**(2+k))
        if item["carry"] is not None:
            accum(left, 0, {**item["lower"], item["carry"]: item["scale"]}, p**3)

    accum(right, *beta, 1)
    times(right, alpha, (0, u), -p)
    times(right, beta2, (0, v), -p**2)
    times(right, beta2, (-d, high), -(m//p))
    times(right, alpha3, (0, read(u_coords, 2)), p**2*(2 if fifth else 1))
    times(right, alpha5, (0, read(u_coords, 3)), -p**3*(3 if fifth else 1))
    if fifth:
        times(right, beta2, (0, read(w_coords, 1)), -p**3)
        times(right, alpha, (0, read(v_coords, 2)), p**4)
    for k, item in enumerate(win):
        place = p**(3+k)
        # Each centered square exposes one mixed product.
        accum(right, d*d, read(item["Z"], 2), place)
        accum(right, 0, item["z"], -2*d*place)
        for coords in (item["A"], item["B"]):
            accum(right, 0, read(coords, 2), -place)
        if fifth and k == 0:
            # Need the first product modulo 25. When q=1, z cannot be
            # +2, so q*sign_2 = q*mag_2. Three ANDs suffice for q*Z.
            mag, sign = item["Z"]
            q = item["q"]
            right[q] -= 2*p*place*d
            for i, w in ((mag[1], 1), (sign[1], -2), (mag[2], -2)):
                right[and_bit(q, i)] += 2*p*place*w
    lw, rw = (tuple(row[i] % m for i in range(n)) for row in (left, right))
    if any(not a and not b for a, b in zip(lw, rw)):
        raise AssertionError("fourth-power recipe allocated an unlabelled state")
    leaf = dict(modulus=m, target=1, variables=n, auxiliary_bits=0, source_variables=n,
                left_offset=left[None] % m, right_offset=right[None] % m,
                left_weights=lw, right_weights=rw,
                coefficients=tuple(_zero_auxiliary_vector(const, tuple(linear[i] for i in range(n)), quad)),
                construction_type=("constructive_signed_digit_prime_fifth" if fifth else
                                   "constructive_signed_digit_prime_fourth"),
                interface="two_overlapping_linear_residue_decoders",
                legacy_disjoint_radix_entry=False, uniform_linear_recurrence_proved=False)
    leaf["odd_prime_fifth" if fifth else "odd_prime_fourth"] = dict(prime=p, layout=layout, version=1)
    groups = (u_coords, v_coords, w_coords) if fifth else (u_coords, v_coords)
    return leaf, dict(raw=raw, root=root, sign=s, U=u_coords, V=v_coords, root_labels=labels,
                      high=high, atoms=atoms, groups=groups, windows=win,
                      left_adapter=(left_before_zero_rows[None] % m,
                                    tuple(left_before_zero_rows.get(i, 0) % m for i in range(n))))


def construct(prime=5, layout="direct"):
    return _program(prime, layout)[0]


def construct_fifth(layout="direct"):
    return _program(5, layout, 5)[0]


def _proof(leaf):
    if "odd_prime_fifth" in leaf:
        return leaf["odd_prime_fifth"], 5
    return leaf["odd_prime_fourth"], 4


def projected_left_decoder(leaf):
    """Remove certified vanishing rows for the CRT adapter, not the catalog."""
    proof, exponent = _proof(leaf)
    if exponent==4 and proof.get("version") in (2,3,4,5,6,7,8,9,10,11,12):
        from compiler.prime_seven_fourth import projected_left_decoder as projected_shifted
        return projected_shifted(leaf)
    ref, prog = _program(proof["prime"], proof["layout"], exponent)
    if (leaf["modulus"] != ref["modulus"] or leaf["variables"] != ref["variables"]
            or leaf["left_offset"] != ref["left_offset"]
            or tuple(leaf["left_weights"]) != ref["left_weights"]
            or tuple(leaf["coefficients"]) != ref["coefficients"]
            or leaf.get("verification", {}).get("proof_method") !=
            f"integer_truncated_prime_{'fifth' if exponent == 5 else 'fourth'}_inverse"):
        raise ValueError("adapter projection requires the canonical verified left decoder")
    return prog["left_adapter"]


def _balanced(x, p):
    d = (p-1)//2
    return (x+d) % p-d


def _decode(leaf, bits, program):
    state = list(bits) + [0]*(leaf["variables"]-len(bits))
    p = _proof(leaf)[0]["prime"]
    d = (p-1)//2
    for cell in program["windows"]:
        u, v = (sum(w*state[i] for i, w in term.items()) for term in cell["digits"])
        q, z = divmod(u+v+2*d, p)
        z -= d
        state[cell["q"]] = q
        if z:
            mag, sign = cell["Z"]
            state[mag[abs(z)]] = 1
            state[sign[abs(z)]] = int(z < 0)
        if (carry := cell["carry"]) is not None:
            value = sum(w*state[i] for i, w in cell["lower"].items())
            if value not in (0, -cell["scale"]):
                raise ValueError("prime-power carry parity is not exact")
            state[carry] = value//(-cell["scale"])
    for op, ports, _ in program["atoms"]:
        if op == "and":
            a, b, t = ports
            state[t] = state[a] & state[b]
    return state


def _check_witness(leaf, state, q_terms):
    from sat_qubo.shared_inverse_leaf import residues

    c, linear, quad = q_terms
    energy = c + sum(w*b for w, b in zip(linear, state))
    energy += sum(w*state[i]*state[j] for i, j, w in quad)
    xy = residues(leaf, state)
    if energy != 0 or xy[0]*xy[1] % leaf["modulus"] != 1:
        raise ValueError("invalid exact prime-fourth witness")
    return xy


def _sparse_terms(leaf):
    c, linear, quad = _zero_auxiliary_terms(leaf["coefficients"], leaf["variables"])
    return c, linear, [(i, j, w) for (i, j), w in quad.items() if w]


def verify(leaf, *, deadline=None):
    """Rebuild the entire energy and enumerate its exactly characterized zeros."""
    proof, exponent = _proof(leaf)
    if exponent==4 and proof.get("version") in (2,3,4,5,6,7,8,9,10,11,12):
        from compiler.prime_seven_fourth import verify as verify_shifted
        return verify_shifted(leaf,deadline=deadline)
    if set(proof) != {"prime", "layout", "version"} or proof["version"] != 1:
        raise ValueError("invalid prime-fourth proof")
    ref, prog = _program(proof["prime"], proof["layout"], exponent)
    for k in ("modulus", "target", "variables", "auxiliary_bits", "left_offset", "right_offset",
              "left_weights", "right_weights", "coefficients"):
        a = leaf[k]
        if isinstance(ref[k], tuple):
            match = isinstance(a, (tuple, list)) and all(type(x) is int for x in a) and tuple(a) == ref[k]
        else:
            match = type(a) is int and a == ref[k]
        if not match:
            raise ValueError(f"prime-fourth certificate changed {k}")
    p, m, raw = proof["prime"], leaf["modulus"], prog["raw"]
    terms, zeros, covered = _sparse_terms(leaf), [], {}
    for bits in product((0, 1), repeat=raw):
        if deadline is not None and time.monotonic() >= deadline:
            raise TimeoutError("prime-fourth zero chart audit incomplete")
        if sum(bits[i] for i in prog["root"].values()) > 1:
            continue
        groups = prog["groups"]
        if any(sum(bits[i] for i in mag.values()) > 1 or
               any(bits[sign[j]] > bits[i] for j, i in mag.items()) for mag, sign in groups):
            continue
        state = _decode(leaf, bits, prog)
        xy = _check_witness(leaf, state, terms)
        word = sum(b << i for i, b in enumerate(state))
        zeros.append(word)
        covered.setdefault(xy, word)
    if set(covered) != {(x, pow(x, -1, m)) for x in range(m) if x % p}:
        raise ValueError("prime-fourth certificate is missing unit pairs")
    return dict(status="verified",
                proof_method=f"integer_truncated_prime_{'fifth' if exponent == 5 else 'fourth'}_inverse",
                base_cube_assignments=1 << raw, all_zero_words=sorted(zeros),
                unit_pairs=len(covered), witnesses=sorted((x, y, w) for (x, y), w in covered.items()),
                invalid_semantic_gap_lower_bound=1, integer_arithmetic=True,
                complete_feature_matrix_allocated=False)


def _atom_energy(op, bits, params):
    if op == "mutex":
        return int(bits == (1, 1))
    if op == "implies":
        return int(bits == (1, 0))
    if op == "and":
        a, b, z = bits
        return 0 if a*b == z else 3 if sum(bits) == 1 and z else 1
    offset, weights = params
    return (offset+sum(w*b for w, b in zip(weights, bits)))**2


def audit_mixed_cell(leaf, index=0):
    """Exhaust a full signed addition cell, including all invalid flags."""
    proof, exponent = _proof(leaf)
    p = proof["prime"]
    _, prog = _program(p, proof["layout"], exponent)
    cell = prog["windows"][index]
    coords = (cell["A"], cell["B"], cell["Z"])
    axes = {i for pair in coords for group in pair for i in group.values()} | {cell["q"]}
    if cell["carry"] is not None:
        axes.add(cell["carry"])
    cells = [(op, scope, params) for op, scope, params in prog["atoms"] if set(scope) <= axes]
    axes = sorted(axes)
    zeros = set()
    for row in product((0, 1), repeat=len(axes)):
        s = dict(zip(axes, row))
        got = sum(_atom_energy(op, tuple(s[i] for i in scope), args) for op, scope, args in cells)
        proper = all(sum(s[i] for i in mag.values()) <= 1 and
                     all(s[sign[j]] <= s[i] for j, i in mag.items()) for mag, sign in coords)
        u, v, z = (sum(j*(s[i]-2*s[sign[j]]) for j, i in mag.items()) for mag, sign in coords)
        a, b = divmod(u+v+p-1, p)
        expected = proper and (s[cell["q"]], z) == (a, b-(p-1)//2)
        if (k := cell["carry"]) is not None:
            expected = expected and (-cell["scale"])*s[k] == sum(w*s[i] for i, w in cell["lower"].items())
        if got < 0 or (got == 0) != expected:
            raise ValueError("mixed digit cell did not match its exactly reduced sum")
        if expected:
            if (z-(p-1)//2)**2 % p != (u+v)**2 % p or (u, v) in zeros:
                raise ValueError("mixed digit cell assigned a wrong or duplicate extension")
            zeros.add((u, v))
    if len(zeros) != p*p:
        raise ValueError("mixed digit cell lost an operand pair")
    return dict(status="verified", assignments=1 << len(axes), zero_assignments=len(zeros),
                unique_extension_per_signed_digit_pair=True)


def audit_local_tables(leaf):
    """Independently reconstruct the energy from bounded local truth tables."""
    proof, exponent = _proof(leaf)
    p = proof["prime"]
    _, prog = _program(p, proof["layout"], exponent)
    reconstructed, raw_rows = defaultdict(int), 0
    for op, scope, params in prog["atoms"]:
        count = 1 << len(scope)
        raw_rows += count
        table = [_atom_energy(op, tuple(v >> i & 1 for i in range(len(scope))), params)
                 for v in range(count)]
        if min(table) < 0:
            raise ValueError("negative prime-fourth atom")
        for bit in range(len(scope)):
            for mask in range(count):
                if mask >> bit & 1:
                    table[mask] -= table[mask ^ (1 << bit)]
        for mask, w in enumerate(table):
            if w:
                term = tuple(sorted(v for i, v in enumerate(scope) if mask >> i & 1))
                if len(term) > 2:
                    raise ValueError("unexpected higher-degree term in local energy")
                reconstructed[term] += w
    c, linear, quad = _sparse_terms(leaf)
    literal = {(): c, **{(i,): w for i, w in enumerate(linear)}, **{(i, j): w for i, j, w in quad}}
    if {k: v for k, v in reconstructed.items() if v} != {k: v for k, v in literal.items() if v}:
        raise ValueError("typed local truth tables disagree with the stored coefficients")

    # Independent inverse-indexed coverage: recover the unusual alpha**3 U
    # digit by division of x before evaluating any quadratic state outputs.
    d = (p-1)//2
    high = {}
    for bits in product((0, 1), repeat=len(prog["high"])):
        signed_value = sum(w*b for w, b in zip(prog["high"].values(), bits))-d
        high.setdefault(signed_value, tuple(zip(prog["high"], bits)))
    checked = 0
    for x in range(1, leaf["modulus"]):
        if x % p == 0:
            continue
        base = _balanced(x, p)
        alpha = (1 if base > 0 else -1)*prog["root_labels"].get(abs(base), 1)
        t = (x-alpha)//p
        u = _balanced(t*pow(alpha, -3, p), p)
        t = (t-alpha**3*u)//p
        if exponent == 5:
            t += alpha*u*u
        v = _balanced(t, p)
        t = (t-v)//p
        digits = [u, v]
        if exponent == 5:
            w = _balanced(t, p)
            digits.append(w)
            t = (t-w)//p
        high_digit = _balanced(t, p)
        bits = [0]*prog["raw"]
        bits[prog["sign"]] = int(base < 0)
        if abs(base) > 1:
            bits[prog["root"][abs(base)]] = 1
        for digit, (mag, sign) in zip(digits, prog["groups"]):
            if digit:
                bits[mag[abs(digit)]] = 1
                bits[sign[abs(digit)]] = int(digit < 0)
        for i, b in high[high_digit]:
            bits[i] = b
        state = _decode(leaf, bits, prog)
        if _check_witness(leaf, state, (c, linear, quad)) != (x, pow(x, -1, leaf["modulus"])):
            raise ValueError("inverse-indexed fourth-power witness disagreed with exact arithmetic")
        checked += 1
    return dict(status="verified", polynomial_matches=True, local_truth_table_rows=raw_rows,
                inverse_indexed_witnesses=checked)
