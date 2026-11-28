"""Compact affine unit-inverse leaves for 5**2, 7**2, 11**2, 13**2 and 17**2."""

from collections import defaultdict
from itertools import combinations, product
import time

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector


def _triangle_program():
    """The signed cube-root triangle covers the six nonzero roots of F_7."""
    p, m = 7, 49
    w = next(i for i in range(2,m) if (i*i+i+1)%m == 0 and i%p == 2)
    v = pow(w,-1,m)
    # Coordinates (a,b) choose 1,w,1+w. On these three fibers the
    # (e,f) domain is respectively f=0, e=0, and e=f. Both +/- roots
    # are decoded affinely because inv(1+w) = 1 + inv(w) mod 49.
    a,b,e,f = range(4)
    root_states = (0,4,1,9,2,14)
    linear = [0,0,0,3]
    quadratic = {(e,f):-2,(a,e):3,(a,f):-3,(b,e):1,(b,f):-2,(a,b):3}
    slope = (pow(w,-2,p)-1,pow(1+w,-2,p)-1)
    left = [1-w,-w,2,2*w]
    right = [1-v+p*3*slope[0],-v+p*3*slope[1],2,2*v]
    high, gates = [], []
    for weight in (1,2,3):
        t = len(linear)
        high.append((t,weight))
        linear.append(0)
        left.append(p*weight)
        right.append(-p*weight)
        for i,s in zip((a,b),slope):
            u = len(linear)
            gates.append((i,t,u))
            linear.append(3)
            quadratic[i,t],quadratic[i,u],quadratic[t,u] = 1,-2,-2
            left.append(0)
            right.append(-p*weight*s)
    lw,rw = (tuple(v%m for v in raw) for raw in (left,right))
    if any(not l and not r for l,r in zip(lw,rw)):
        raise AssertionError("unlabelled triangle coordinates")
    leaf = dict(modulus=m,target=1,variables=len(linear),source_variables=len(linear),
                auxiliary_bits=0,left_offset=(-1-p*3)%m,right_offset=(-1+p*3)%m,
                left_weights=lw,right_weights=rw,
                coefficients=tuple(_zero_auxiliary_vector(0,linear,quadratic)),
                odd_prime_square=dict(prime=p,version=3),
                construction_type="integer_affine_signed_cube_root_triangle",
                interface="two_overlapping_linear_residue_decoders",
                legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False)
    # This check also covers the ten invalid signed-root words.
    def energy(z):
        s = tuple(z>>i&1 for i in range(4))
        return 3*s[f]+sum(q*s[i]*s[j] for (i,j),q in quadratic.items() if j<4)
    if any(energy(z)<0 or (energy(z)==0)!=(z in root_states) for z in range(16)):
        raise AssertionError("invalid signed-root domain penalty")
    return leaf,dict(root_states=root_states,high=high,gates=gates)


def _program(prime):
    if type(prime) is not int or prime not in (5, 7, 11, 13, 17):
        raise ValueError("no certified compact square chart for this prime")
    if prime == 7:
        return _triangle_program()
    m, d = prime**2, (prime-1)//2
    linear, quadratic, gates = defaultdict(int), defaultdict(int), []
    if prime == 5:
        a,sign = range(2)
        slope_bits = (a,)
    else:
        a,b,c,sign = range(4)
        slope_bits = (a,b,c)
    n,constant = sign+1,0

    def allocate():
        nonlocal n
        w, n = n, n+1
        return w

    def pair(a0, b0, coefficient):
        quadratic[tuple(sorted((a0, b0)))] += coefficient

    def and_bit(a0, b0):
        z = allocate()
        pair(a0, b0, 1)
        pair(a0, z, -2)
        pair(b0, z, -2)
        linear[z] += 3
        gates.append((a0, b0, z))
        return z

    left_slope_constant, left_slope = 1, (0,)*len(slope_bits)
    if prime == 5:
        selector = None
        core, labels, feature_gate_count = (a,), {0:1,1:2}, 0
        slope_constant, slope = 1, (3,)

        def row(values):
            return values[0], (values[1]-values[0],)
    elif prime == 11:
        # The allowed 3-bit words are 000,100,010,001,111. Their
        # inverse squares are 1,3,5,9,4 = 1+2a+4b+8c mod 11.
        selector = allocate()
        linear[selector] += 6
        for i, j in combinations((a, b, c), 2):
            pair(i, j, 1)
        for i in (a, b, c):
            pair(i, selector, -3)
        core = (a, b, c, selector)
        slope_constant, slope = 1, (2, 4, 8)
        labels = {0: 1, 1: 2, 2: 3, 4: 4, 7: 5}
        feature_gate_count = 0

        def row(values):
            off = values[0]
            xyz = tuple(values[i]-off for i in (1, 2, 4))
            return off, (*xyz, values[7]-off-sum(xyz))
    elif prime == 13:
        # Inputs of weights 1 or 2 are valid. The inverse square is
        # a+3b+9c mod 13; two pair features complete the affine basis.
        selector = None
        constant = 1
        for i in (a, b, c):
            linear[i] -= 1
        for i, j in combinations((a, b, c), 2):
            pair(i, j, 1)
        core = (a, b, c, and_bit(a, b), and_bit(a, c))
        feature_gate_count = 2
        slope_constant, slope = 0, (1, 3, 9)
        labels = {1: 1, 2: 3, 3: 6, 4: 4, 5: 2, 6: 5}

        def row(values):
            off = values[2]+values[4]-values[6]
            x, y, z = (values[i]-off for i in (1, 2, 4))
            return off, (x, y, z, values[3]-off-x-y, values[5]-off-x-z)
    else:
        # Ratio B/A runs through the eight nonzero squares in F_17 using
        # only three slope controls. In particular B/A itself does not
        # need to be affine. All eight input words occur.
        selector = None
        left_slope_constant, left_slope = 1, (0, 3, 12)
        slope_constant, slope = 1, (1, 0, 0)
        ab, ac, bc = and_bit(a, b), and_bit(a, c), and_bit(b, c)
        core = (a, b, c, ab, ac, bc, and_bit(ab, c))
        feature_gate_count = 4
        labels = {}
        for word in range(8):
            bv = 1 + (word & 1)
            av = 1 + 3*(word >> 1 & 1) + 12*(word >> 2 & 1)
            labels[word] = next(r for r in range(1, d+1)
                                if bv*r*r % prime == av)
        if len(set(labels.values())) != d:
            raise AssertionError("split chart did not cover every signed-root class")

        def row(values):
            mobius = [values[word] for word in range(8)]
            for mask in (1,2,4):
                for word in range(8):
                    if word & mask:
                        mobius[word] -= mobius[word ^ mask]
            return mobius[0], tuple(mobius[i] for i in (1, 2, 4, 3, 5, 6, 7))

    high, remaining = [], prime-1
    while remaining:
        w = min(remaining, sum(v for _, v in high)+1)
        high.append((allocate(), w))
        remaining -= w
    sign_gates = tuple(and_bit(sign, wire) for wire in core)
    left, right = defaultdict(int), defaultdict(int)
    alpha, ai = row(labels)
    beta, bi = row({word: pow(v, -1, m) for word, v in labels.items()})
    for out, off, weights in ((left, alpha, ai), (right, beta, bi)):
        out[None] = off
        out[sign] -= 2*off
        for i, j, w in zip(core, sign_gates, weights):
            out[i] += w
            out[j] -= 2*w
    # X=alpha+p*A*U, Y=beta-p*B*U, with B/A=beta**2 in F_p.
    # The ratio is independent of sign; A and B share the same products.
    left[None] -= prime*left_slope_constant*d
    right[None] += prime*slope_constant*d
    for i, u, v in zip(slope_bits, left_slope, slope):
        left[i] -= prime*u*d
        right[i] += prime*v*d
    for j, w in high:
        left[j] += prime*left_slope_constant*w
        right[j] -= prime*slope_constant*w
        for i, u, v in zip(slope_bits, left_slope, slope):
            z = and_bit(i, j)
            left[z] += prime*u*w
            right[z] -= prime*v*w
    lw, rw = (tuple(out[i] % m for i in range(n)) for out in (left, right))
    if any(not l and not r for l, r in zip(lw, rw)):
        raise AssertionError("compact square program has an unlabelled wire")
    return (dict(modulus=m, target=1, variables=n, source_variables=n, auxiliary_bits=0,
                 left_offset=left[None] % m, left_weights=lw, right_offset=right[None] % m,
                 right_weights=rw, coefficients=tuple(_zero_auxiliary_vector(
                     constant, tuple(linear[i] for i in range(n)), quadratic)),
                 odd_prime_square=dict(prime=prime, version=2 if prime == 17 else 1),
                 construction_type=("integer_affine_inverse_square_ratio" if prime == 17
                                    else "integer_affine_inverse_square_slope"),
                 interface="two_overlapping_linear_residue_decoders",
                 legacy_disjoint_radix_entry=False, uniform_linear_recurrence_proved=False),
            dict(root_states=tuple(word+(neg<<sign)+((int(word==7)<<selector) if selector is not None else 0)
                                   for word,neg in product(labels,(0,1))), high=high, gates=gates,
                 feature_gate_count=feature_gate_count, core=core))


def construct(prime):
    return _program(prime)[0]


def verify(leaf, *, deadline=None):
    """Rebuild the QUBO and replay every zero; each output gate is unique."""
    from sat_qubo.shared_inverse_leaf import residues

    proof = leaf["odd_prime_square"]
    if set(proof) != {"prime", "version"}:
        raise ValueError("unknown prime-square certificate")
    ref, program = _program(p := proof["prime"])
    if proof != ref["odd_prime_square"] or type(proof["version"]) is not int:
        raise ValueError("unknown prime-square certificate")
    for name in ("modulus", "target", "variables", "auxiliary_bits", "left_offset", "right_offset",
                 "left_weights", "right_weights", "coefficients"):
        value = leaf[name]
        if isinstance(ref[name], tuple):
            same = isinstance(value, (tuple, list)) and all(type(v) is int for v in value) and tuple(value) == ref[name]
        else:
            same = type(value) is int and value == ref[name]
        if not same:
            raise ValueError(f"prime-square proof changed {name}")
    n, m = leaf["variables"], leaf["modulus"]
    off, h, q = _zero_auxiliary_terms(leaf["coefficients"], n)
    edges = [(i, j, v) for (i, j), v in q.items() if v]
    zeros, seen = [], {}
    for word, high in product(program["root_states"], product((0, 1), repeat=len(program["high"]))):
        if deadline is not None and time.monotonic() >= deadline:
            raise TimeoutError("prime-square replay unfinished")
        bits = [word>>i&1 for i in range(n)]
        for (i, _), value in zip(program["high"], high):
            bits[i] = value
        for a, b, z in program["gates"]:
            bits[z] = bits[a] & bits[b]
        x, y = residues(leaf, bits)
        energy = off + sum(v*b for v, b in zip(h, bits)) + sum(v*bits[i]*bits[j] for i, j, v in edges)
        if energy or x*y % m != 1:
            raise ValueError("invalid exact prime-square zero assignment")
        code = sum(b << i for i, b in enumerate(bits))
        zeros.append(code)
        seen.setdefault((x, y), code)
    expected = {(x, pow(x, -1, m)) for x in range(m) if x % p}
    if set(seen) != expected:
        raise ValueError("prime-square zero graph misses a unit")
    return dict(status="verified", proof_method=ref["construction_type"],
                unit_pairs=len(seen), all_zero_words=sorted(zeros),
                witnesses=sorted((x,y,w) for (x,y),w in seen.items()),
                integer_arithmetic=True, invalid_semantic_gap_lower_bound=1)
