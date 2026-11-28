"""Exact integer elimination of a determined signed-digit magnitude bit."""

from collections import defaultdict
from itertools import combinations, product

from compiler.odd_prime_fourth import _atom_energy, _program, verify as verify_parent
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector


def _pullback(exponent, recipe="low-carry"):
    if recipe not in ("low-carry", "direct", "direct-last") or (recipe == "direct-last" and exponent != 5):
        raise ValueError("unknown affine digit elimination recipe")
    parent, program = _program(5, "reverse" if recipe == "low-carry" else "direct", exponent)
    pivots, penalties = {}, {}
    windows = program["windows"][-1:] if recipe == "direct-last" else program["windows"]
    for window in windows:
        pivot = window["Z"][0][1]
        if recipe == "low-carry":
            # a_U - a_V - a_Z - q + 2c = 0
            if window["lower"][pivot] != -1 or window["scale"] != 2:
                raise AssertionError("wrong low carry pivot")
            pivots[pivot] = {**{i: w for i, w in window["lower"].items() if i != pivot},
                             window["carry"]: 2}
        else:
            if window["residual"][pivot] != -1:
                raise AssertionError("wrong full row pivot")
            pivots[pivot] = {None: 2, **{i: w for i, w in window["residual"].items() if i != pivot}}
    intervals = {v: [0, 0] for v in pivots}
    square_extensions = dict.fromkeys(pivots, 0)
    for op, scope, arguments in program["atoms"]:
        if op == "square":
            # The parent QUBO already used x*x=x. Undo it on every
            # eliminated column before evaluating at a non-Boolean lift.
            # The restored literal square is nonnegative on all integers.
            _, coefficients = arguments
            for j, a in zip(scope, coefficients):
                if j in pivots:
                    square_extensions[j] += a*a
            continue
        common = [v for v in scope if v in pivots]
        if not common:
            continue
        if len(common) != 1:
            raise ValueError("non-square atom has two eliminated inputs")
        pivot = common[0]
        pos = scope.index(pivot)
        changes = []
        for row in product((0, 1), repeat=len(scope)-1):
            a = row[:pos] + (0,) + row[pos:]
            b = row[:pos] + (1,) + row[pos:]
            changes.append(_atom_energy(op, b, arguments)-_atom_energy(op, a, arguments))
        intervals[pivot][0] += min(changes)
        intervals[pivot][1] += max(changes)
    for v, (a, b) in intervals.items():
        penalties[v] = square_extensions[v] + max(-a, b)//2 + 1

    retained = tuple(i for i in range(parent["variables"]) if i not in pivots)
    ren = {i: k for k, i in enumerate(retained)}
    form = {i: {ren[i]: 1} for i in retained}
    form.update({i: {None if j is None else ren[j]: w for j, w in row.items()}
                 for i, row in pivots.items()})
    c, linear, pairs = _zero_auxiliary_terms(parent["coefficients"], parent["variables"])
    h, q = defaultdict(int), defaultdict(int)

    def add_form(row, scale):
        nonlocal c
        for i, w in row.items():
            if i is None:
                c += w*scale
            else:
                h[i] += w*scale

    def add_product(a, b, scale):
        nonlocal c
        for i, wi in a.items():
            for j, wj in b.items():
                if i is None and j is None:
                    c += wi*wj*scale
                elif i is None or j is None:
                    h[i if j is None else j] += wi*wj*scale
                elif i == j:
                    h[i] += wi*wj*scale
                else:
                    q[tuple(sorted((i, j)))] += wi*wj*scale

    for i, v in enumerate(linear):
        if v:
            add_form(form[i], v)
    for (i, j), v in pairs.items():
        if v:
            add_product(form[i], form[j], v)
    for j, strength in penalties.items():
        row = form[j]
        # This both restores the original non-multilinear squares
        # and strictly guards L outside [0,1]: L(L-1) is at least
        # twice its integer distance to {0,1}.
        add_product(row, row, strength)
        add_form(row, -strength)

    m, width = parent["modulus"], len(retained)

    def decoder(offset, row):
        out = [0]*width
        for i, w in enumerate(row):
            for j, a in form[i].items():
                if j is None:
                    offset += a*w
                else:
                    out[j] += a*w
        return offset % m, tuple(w % m for w in out)

    fields = dict(parent)
    fields.pop("odd_prime_fifth" if exponent == 5 else "odd_prime_fourth")
    lo, lw = decoder(parent["left_offset"], parent["left_weights"])
    ro, rw = decoder(parent["right_offset"], parent["right_weights"])
    fields.update(variables=width, source_variables=parent["variables"],
                  left_offset=lo, left_weights=lw, right_offset=ro, right_weights=rw,
                  auxiliary_bits=sum(not a and not b for a, b in zip(lw, rw)),
                  coefficients=tuple(_zero_auxiliary_vector(c, tuple(h[i] for i in range(width)), q)),
                  construction_type="prime_digit_integer_affine_elimination",
                  odd_prime_affine_elimination={"exponent": exponent, "recipe": recipe, "version": 1})
    return fields, parent, program, retained, pivots, penalties, decoder


def _gauge(leaf, word):
    if not word:
        return leaf
    from sat_qubo.shared_inverse_leaf import complement_shared_leaf

    result = complement_shared_leaf(leaf, word)
    result["odd_prime_affine_elimination"] = {
        **leaf["odd_prime_affine_elimination"], "version": 2, "complement_word": word,
    }
    return result


def _parameters(metadata):
    keys = {"exponent", "recipe", "version"}
    if isinstance(metadata, dict) and set(metadata) == keys and metadata["version"] == 1:
        return metadata["exponent"], metadata["recipe"], 0
    if (isinstance(metadata, dict) and set(metadata) == keys | {"complement_word"}
            and metadata["version"] == 2 and type(metadata["complement_word"]) is int
            and metadata["complement_word"] > 0):
        return metadata["exponent"], metadata["recipe"], metadata["complement_word"]
    raise ValueError("invalid signed-digit elimination proof")


def construct(exponent=4, recipe="low-carry", *, complement_word=0):
    return _gauge(_pullback(exponent, recipe)[0], complement_word)


def verify(leaf, *, deadline=None):
    """Replay the exact substitution certificate and the complete zero graph."""
    from sat_qubo.shared_inverse_leaf import residues

    metadata = leaf["odd_prime_affine_elimination"]
    exponent, recipe, gauge = _parameters(metadata)
    ref, parent, _, retained, pivots, penalties, _ = _pullback(exponent, recipe)
    ref = _gauge(ref, gauge)
    for key in ("variables", "modulus", "target", "auxiliary_bits", "left_offset", "right_offset",
                "left_weights", "right_weights", "coefficients"):
        value = leaf[key]
        if isinstance(ref[key], tuple):
            valid = isinstance(value, (tuple, list)) and all(type(x) is int for x in value) and tuple(value) == ref[key]
        else:
            valid = type(value) is int and value == ref[key]
        if not valid:
            raise ValueError(f"elimination proof changed {key}")
    old_proof = verify_parent(parent, deadline=deadline)
    def reduce_word(word):
        for j, row in pivots.items():
            if (word >> j & 1) != sum(w*(1 if i is None else word >> i & 1) for i, w in row.items()):
                raise ValueError("pivot not determined on the parent zero graph")
        return sum((word >> i & 1) << k for k, i in enumerate(retained)) ^ gauge

    zeros = sorted(reduce_word(w) for w in old_proof["all_zero_words"])
    if len(zeros) != len(set(zeros)):
        raise ValueError("elimination was not one-to-one on the valid graph")
    c, h, quad = _zero_auxiliary_terms(leaf["coefficients"], leaf["variables"])
    edges = [(i, j, w) for (i, j), w in quad.items() if w]
    cover = {}
    for word in zeros:
        s = tuple(word >> i & 1 for i in range(leaf["variables"]))
        xy = residues(leaf, s)
        if xy[0]*xy[1] % leaf["modulus"] != 1 or (
                c+sum(w*x for w, x in zip(h, s))+sum(w*s[i]*s[j] for i, j, w in edges)):
            raise ValueError("reduced witness does not satisfy the typed polynomial")
        cover.setdefault(xy, word)
    if len(cover) != old_proof["unit_pairs"]:
        raise ValueError("elimination changed the decoded coverage")
    return dict(status="verified", proof_method="integer_affine_elimination_with_boolean_domain",
                eliminated_ports=len(pivots), domain_penalties=penalties,
                base_cube_assignments=old_proof["base_cube_assignments"], all_zero_words=zeros,
                unit_pairs=len(cover), witnesses=sorted((x, y, w) for (x, y), w in cover.items()),
                invalid_semantic_gap_lower_bound=1, integer_arithmetic=True)


def audit_substitution(leaf):
    """Check the polynomial on a unisolvent set and exhaust each reduced cell."""
    meta = leaf["odd_prime_affine_elimination"]
    exponent, recipe, gauge = _parameters(meta)
    _, parent, prog, retained, pivots, penalties, _ = _pullback(exponent, recipe)
    margin = dict(penalties)
    for op, scope, arguments in prog["atoms"]:
        if op == "square":
            for i, w in zip(scope, arguments[1]):
                if i in margin:
                    margin[i] -= w*w

    def literal(op, bits, args):
        if op == "mutex":
            return bits[0]*bits[1]
        if op == "implies":
            return bits[0]*(1-bits[1])
        if op == "and":
            a, b, q = bits
            return a*b-2*a*q-2*b*q+3*q
        return (args[0]+sum(a*b for a, b in zip(args[1], bits)))**2

    def lift(state, chosen):
        for i in chosen:
            state[i] = sum(w*(1 if j is None else state[j]) for j, w in pivots[i].items())

    def energy(state, atoms, chosen):
        return (sum(literal(op, tuple(state[i] for i in scope), args) for op, scope, args in atoms)
                + sum(margin[i]*state[i]*(state[i]-1) for i in chosen))

    width = leaf["variables"]
    c, h, q = _zero_auxiliary_terms(leaf["coefficients"], width)
    basis_rows = 0
    # The origin, basis vectors, and weight-two vectors determine the
    # complete polynomial, not merely selected witnesses.
    for size in range(3):
        for ids in combinations(range(width), size):
            s = [0]*parent["variables"]
            for i, j in enumerate(retained):
                s[j] = gauge >> i & 1
            for j in ids:
                s[retained[j]] ^= 1
            lift(s, pivots)
            expected = energy(s, prog["atoms"], pivots)
            actual = c + sum(h[i] for i in ids) + sum(q[i, j] for i, j in combinations(ids, 2))
            if actual != expected:
                raise ValueError("inverse leaf fails its independently evaluated polynomial pullback")
            for side in ("left", "right"):
                key, off = f"{side}_weights", f"{side}_offset"
                raw = parent[off]+sum(w*b for w, b in zip(parent[key], s))
                new = leaf[off]+sum(leaf[key][i] for i in ids)
                if (raw-new) % leaf["modulus"]:
                    raise ValueError("affine decoder projection changed its offset or weights")
            basis_rows += 1

    audited = []
    for window in prog["windows"]:
        coords = (window["A"], window["B"], window["Z"])
        axes = {i for pair in coords for row in pair for i in row.values()} | {window["q"]}
        if window["carry"] is not None:
            axes.add(window["carry"])
        for op, scope, _ in prog["atoms"]:
            if op == "and" and set(scope[:2]) <= axes:
                axes.add(scope[2])
        cells = [(op, scope, args) for op, scope, args in prog["atoms"] if set(scope) <= axes]
        chosen = set(pivots) & axes
        exposed = sorted(axes-chosen)
        zeros = set()
        for bits in product((0, 1), repeat=len(exposed)):
            s = dict(zip(exposed, bits))
            lift(s, chosen)
            v = energy(s, cells, chosen)
            proper = all(s[i] in (0, 1) for i in chosen)
            proper = proper and all(
                sum(s[i] for i in mag.values()) <= 1 and
                all(s[sign[j]] <= s[i] for j, i in mag.items()) for mag, sign in coords)
            a, b, z = (sum(j*(s[i]-2*s[sign[j]]) for j, i in mag.items())
                       for mag, sign in coords)
            wrap, center = divmod(a+b+4, 5)
            proper = proper and (s[window["q"]], z) == (wrap, center-2)
            if (k := window["carry"]) is not None:
                proper = proper and -window["scale"]*s[k] == sum(
                    w*s[i] for i, w in window["lower"].items())
            proper = proper and all(s[scope[2]] == s[scope[0]]*s[scope[1]]
                                    for op, scope, _ in cells if op == "and")
            if v < 0 or (v == 0) != proper:
                raise ValueError("off-domain degree-two cell audit failed")
            if proper:
                if (a, b) in zeros:
                    raise ValueError("nonunique signed-digit extension")
                zeros.add((a, b))
        if len(zeros) != 25:
            raise ValueError("reduced signed-digit cell lost operand pairs")
        audited.append(dict(assignments=1 << len(exposed), valid_pairs=len(zeros),
                            eliminated=len(chosen)))
    return dict(status="verified", coefficient_basis_rows=basis_rows, reduced_cells=audited,
                off_domain_boolean_guards_checked=True)


def projected_left_decoder(leaf):
    """Conserve the affine adapter representative after integer substitution."""
    meta = leaf["odd_prime_affine_elimination"]
    exponent, recipe, gauge = _parameters(meta)
    ref, _, program, _, _, _, decoder = _pullback(exponent, recipe)
    ref = _gauge(ref, gauge)
    if (tuple(leaf["left_weights"]) != ref["left_weights"]
            or leaf["left_offset"] != ref["left_offset"] or tuple(leaf["coefficients"]) != ref["coefficients"]
            or leaf.get("verification", {}).get("proof_method") != "integer_affine_elimination_with_boolean_domain"):
        raise ValueError("adapter projection requires the canonical verified elimination")
    offset, weights = decoder(*program["left_adapter"])
    if gauge:
        bit = tuple(gauge >> i & 1 for i in range(len(weights)))
        m = ref["modulus"]
        offset = (offset+sum(w*v for w, v in zip(weights, bit))) % m
        weights = tuple(w*(1-2*v) % m for w, v in zip(weights, bit))
    return offset, weights
