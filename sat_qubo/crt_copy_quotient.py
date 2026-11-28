"""Exact low-degree elimination of certified CRT arithmetic identities."""

from collections import Counter


def _explicit_edges(metadata):
    yield from (("factor", a, b) for a, b in metadata["factor_copy_edges"])
    for names, part in metadata["parts"]:
        for op, *args in part["operations"]:
            if op == "copy":
                yield "internal", names[args[0]], names[args[1]]
        yield from (("internal", names[a], names[b]) for a, b in part.get("prefix_copy_edges", ()))


def derived_adder_identities(metadata):
    """Prove conditional bit equalities from exact zero-energy adder atoms.

    Low bits use affine GF(2) signatures, so associations of XOR need not
    agree. High bits use the same *integer* count (not just the same parity).
    Unknown wires remain independent symbols; there is no witness mining.
    """
    aliases, bit_indices, parity, registry = {}, {}, {}, {}

    def root(wire):
        path = []
        while wire in aliases:
            path.append(wire)
            wire = aliases[wire]
        for node in path:
            aliases[node] = wire
        return wire

    for _, a, b in _explicit_edges(metadata):
        a, b = root(a), root(b)
        if a != b:
            aliases[b] = a
    for names, part in metadata["parts"]:
        for op, *args in part["operations"]:
            if op == "neutral_copy":
                a, b = root(names[args[0]]), root(names[args[1]])
                if a != b:
                    aliases[b] = a

    def xor_signature(wire):
        if wire not in parity:
            bit = bit_indices.setdefault(wire, len(bit_indices) + 1)
            parity[wire] = 1 << bit
        return parity[wire]

    def register(output, signature):
        incumbent = registry.setdefault(signature, output)
        a, b = root(incumbent), root(output)
        if a == b:
            return None
        aliases[b] = a
        return a, b

    for names, part in metadata["parts"]:
        for op, *args in part["operations"]:
            if op not in ("adder", "literal_adder"):
                continue
            inputs, low, high = args
            literals = inputs if op == "literal_adder" else ((v, 0) for v in inputs)
            constant, counts = 0, Counter()
            for wire, flip in literals:
                if isinstance(wire, int):
                    constant += wire ^ flip
                else:
                    constant += flip
                    counts[root(names[wire])] += 1 - 2*flip
            signature = constant & 1
            for wire, multiplicity in counts.items():
                if multiplicity % 2:
                    signature ^= xor_signature(wire)
            low, high = names[low], names[high]
            parity[root(low)] = signature
            if pair := register(low, ("xor", signature)):
                yield pair
            count = (constant, frozenset((w, n) for w, n in counts.items() if n))
            if pair := register(high, ("carry", count)):
                yield pair


def carry_parity_identities(metadata, variables):
    """Infer additional equalities by reducing exact carry equations modulo 2."""
    aliases = {}

    def root(wire):
        while wire in aliases:
            wire = aliases[wire]
        return wire

    for pair in (*((a, b) for _, a, b in _explicit_edges(metadata)), *derived_adder_identities(metadata)):
        a, b = map(root, pair)
        if a != b:
            aliases[b] = a
    alphabet = {v: 1 << (i + 1) for i, v in enumerate(dict.fromkeys(map(root, variables)))}
    # The least significant bit stores the affine constant. Elimination on
    # higher bits never removes or accidentally pivots on this constant.
    basis = {}

    def value(names, wire):
        return wire if isinstance(wire, int) else alphabet[root(names[wire])]

    def add(row):
        while row > 1:
            p = row.bit_length() - 1
            if p not in basis:
                basis[p] = row
                return
            row ^= basis[p]
        if row:
            raise ValueError("arithmetic certificate has inconsistent parity equations")

    for names, part in metadata["parts"]:
        for op, *args in part["operations"]:
            if op == "neutral_copy":
                source, destination, mediator = (value(names, v) for v in args)
                add(source ^ destination)
                add(1 ^ destination ^ mediator)
            elif op in ("adder", "literal_adder"):
                inputs, low, _ = args
                literals = inputs if op == "literal_adder" else ((v, 0) for v in inputs)
                row = value(names, low)
                for wire, flip in literals:
                    row ^= value(names, wire) ^ flip
                add(row)
            elif op == "signed_block_carry":
                row, c, base, incoming, wi, origin, out, wo, out_origin = args
                terms = (*row, *zip(incoming, wi), *((v, -base*w) for v, w in zip(out, wo)))
                equation = (c + origin - base*out_origin) & 1
                for v, w in terms:
                    if w & 1:
                        equation ^= value(names, v)
                add(equation)

    # Express each pivot in the remaining free bits and affine constant.
    signatures = {}
    for i, variable in enumerate(alphabet, 1):
        residual = basis.get(i, 0) ^ alphabet[variable] if i in basis else 0
        key = residual & 1
        residual >>= 1
        while residual:
            bit = residual & -residual
            key ^= signatures[bit.bit_length()]
            residual ^= bit
        signatures[i] = key if i in basis else alphabet[variable]

    seen = {}
    for v, sig in zip(alphabet, signatures.values()):
        other = seen.setdefault(sig, v)
        if other != v:
            yield other, v


def _edge_price(model, u, v):
    """Price imposing x[u] == x[v] directly, including signed cancellations."""
    internal = model.get_quadratic(u, v, default=0)
    diagonal = model.linear[u] + model.linear[v] + internal
    a, b = model.adj[u], model.adj[v]
    links = [a.get(w, 0) + b.get(w, 0) for w in a.keys() | b.keys() if w not in (u, v)]
    degree = sum(bool(j) for j in links)
    h = diagonal / 2 + sum(links) / 4
    return degree, abs(h), max(map(abs, links), default=0), abs(diagonal)


def quotient_crt_copies(model, metadata, *, coefficient_cap, degree_cap,
                        field_cap=None, selection="small-first", kinds=("factor", "internal")):
    """Restrict a CRT model to its known zero-set equalities, not new guesses.

    The metadata is issued by JointCatalogCompiler. Every admitted equality
    follows from copies or exact arithmetic at energy zero. Contracting it
    restricts to a known zero-set equality, preserving nonnegativity, zero
    states (up to duplication), and the gap on the retained subspace.

    Degree and field budgets apply to newly contracted variables. Unaffected
    variables retain their previous fields and cannot increase in degree.
    """
    if model.vartype.name != "BINARY" or not 1 <= degree_cap or coefficient_cap <= 0:
        raise ValueError("positive budgets and a binary model required")
    if "copy_representatives" in metadata:
        raise ValueError("start from the uncontracted compiler certificate")
    if selection not in ("small-first", "factor-first", "internal-first"):
        raise ValueError("unknown copy quotient ordering")
    if subset := set(kinds) - {"factor", "internal", "derived", "parity"}:
        raise ValueError(f"unsupported copy edge provenance: {sorted(subset)}")
    original_peak = max(max(map(abs, model.linear.values()), default=0),
                        max(map(abs, model.quadratic.values()), default=0))
    if original_peak > coefficient_cap:
        raise ValueError("input already exceeds the requested QUBO cap")

    edges = list(_explicit_edges(metadata))
    if "derived" in kinds:
        edges.extend(("derived", a, b) for a, b in derived_adder_identities(metadata))
    if "parity" in kinds:
        edges.extend(("parity", a, b) for a, b in carry_parity_identities(metadata, model.variables))
    edges = list(dict.fromkeys(edge for edge in edges if edge[0] in kinds))
    result = model.copy()
    aliases = {}
    removed = Counter()

    def root(v):
        previous = v
        while v in aliases:
            v = aliases[v]
        while previous != v:
            aliases[previous], previous = v, aliases[previous]
        return v

    def priority(edge):
        kind, u, v = edge
        u, v = root(u), root(v)
        if u == v:
            return 0, 0, 0, 0
        degree, h, j, diagonal = _edge_price(result, u, v)
        preferred = {"factor-first": "factor", "internal-first": "internal"}.get(selection)
        return int(preferred is not None and preferred != kind), degree, max(j, diagonal), h

    pending = edges
    # Local cancellations after another merge can make a previously
    # unprofitable edge fit. Revisit the frontier with a bounded budget.
    for _ in range(3):
        deferred = []
        for kind, old_u, old_v in sorted(pending, key=priority):
            u, v = root(old_u), root(old_v)
            if u == v:
                continue
            degree, h, j, diagonal = _edge_price(result, u, v)
            if (degree > degree_cap or max(j, diagonal) > coefficient_cap
                    or (field_cap is not None and h > field_cap)):
                deferred.append((kind, old_u, old_v))
                continue
            neighbors = (result.adj[u].keys() | result.adj[v].keys()) - {u, v}
            result.contract_variables(u, v)
            # BQM contraction can leave structural zero edges after a
            # cancellation. Remove those edges before pricing further merges.
            for w in neighbors:
                if w in result.adj[u] and not result.adj[u][w]:
                    result.remove_interaction(u, w)
            if result.degree(u) != degree:
                raise AssertionError("local copy quotient mispriced the resulting degree")
            aliases[v] = u
            removed[kind] += 1
        if len(deferred) == len(pending) or not deferred:
            break
        pending = deferred

    flattened = {v: root(v) for v in aliases}
    reduced_meta = dict(metadata, copy_representatives=flattened, copy_contractions=dict(removed),
                        factor_ports={v: root(w) for v, w in metadata["factor_ports"].items()})
    if len(result.variables) + len(flattened) != len(model.variables):
        raise AssertionError("CRT copy quotient has inconsistent codimension")
    return result, reduced_meta
