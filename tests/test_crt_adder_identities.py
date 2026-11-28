from itertools import product

import dimod

from sat_qubo.block_multiplication_qubo import _PortedArithmeticBuilder
from sat_qubo.crt_copy_quotient import carry_parity_identities, derived_adder_identities, quotient_crt_copies
from sat_qubo.crt_literal_fold import _literal_adder


def _zeros(model):
    variables = tuple(model.variables)
    for row in product((0, 1), repeat=len(variables)):
        bits = dict(zip(variables, row))
        e = model.energy(bits)
        assert e >= 0
        if not e:
            yield bits


def test_exhaustive_factor_copies_and_duplicate_adders_preserve_zero_set():
    model = dimod.BinaryQuadraticModel(dimod.BINARY)
    parts, outputs = [], []
    for prefix, order in (("a:", "xyz"), ("b:", "zyx")):
        builder = _PortedArithmeticBuilder()
        low, high = builder.full_adder(tuple(order))
        part = builder.builder.bqm()
        names = {v: prefix + v for v in part.variables}
        model.update(part.relabel_variables(names, inplace=False))
        parts.append((names, {"operations": builder.builder.operations}))
        outputs.append((names[low], names[high]))
    stitch = [(f"a:{w}", f"b:{w}") for w in "xyz"]
    for a, b in stitch:
        model.add_linear(a, 1)
        model.add_linear(b, 1)
        model.add_quadratic(a, b, -2)
    meta = {"parts": parts, "factor_copy_edges": stitch, "factor_ports": dict(zip("xyz", (a for a, _ in stitch)))}
    assert set(derived_adder_identities(meta)) == set(zip(*outputs))
    reduced, proof = quotient_crt_copies(model, meta, coefficient_cap=32, degree_cap=8,
                                        kinds=("factor", "internal", "derived"))
    assert proof["copy_contractions"] == {"factor": 3, "derived": 2}
    aliases = proof["copy_representatives"]
    original_zeros = {tuple(row[v] for v in model.variables) for row in _zeros(model)}
    replay = {tuple(row[aliases.get(v, v)] for v in model.variables) for row in _zeros(reduced)}
    assert len(replay) == 8
    assert replay == original_zeros


def test_parity_association_and_literal_polarity_do_not_conflate_carries():
    builder = _PortedArithmeticBuilder()
    prefix_sum, _ = builder.full_adder(tuple("xy"))
    computed, _ = builder.full_adder((prefix_sum, "z"))
    (direct, _), (literal_carry, _) = _literal_adder(builder, (("x", 1), ("z", 0), ("y", 1)))
    ordinary, ordinary_carry = builder.full_adder(tuple("xyz"))
    model = builder.builder.bqm()
    meta = {"parts": [({v: v for v in model.variables}, {"operations": builder.builder.operations})],
            "factor_copy_edges": []}
    inferred = set(derived_adder_identities(meta))
    assert {(computed, direct), (computed, ordinary)} <= inferred
    assert (literal_carry, ordinary_carry) not in inferred
    for x, y, z in product((0, 1), repeat=3):
        assert ((x ^ y) ^ z) == (((1-x) + z + (1-y)) % 2) == ((x+y+z) % 2)


def test_signed_block_parity_eliminates_two_bits_and_preserves_exact_zeros():
    builder = _PortedArithmeticBuilder().builder
    for v, out in (("x", "u"), ("y", "v")):
        row = ((v, 1), ("p", 1))
        builder.operations.append(("signed_block_carry", row, 0, 2, (), (), 0, (out,), (1,), 0))
        builder.square((*row, (out, -2)))
    model = builder.bqm()
    meta = {"parts": [({v: v for v in model.variables}, {"operations": builder.operations})],
            "factor_copy_edges": [], "factor_ports": {}}
    edges = list(carry_parity_identities(meta, model.variables))
    assert len(edges) == 2
    assert {v for edge in edges for v in edge} == {"x", "y", "p"}
    reduced, proof = quotient_crt_copies(model, meta, coefficient_cap=32, degree_cap=8, kinds=("parity",))
    assert proof["copy_contractions"] == {"parity": 2}
    aliases = proof["copy_representatives"]
    expected = {tuple(row[v] for v in model.variables) for row in _zeros(model)}
    assert len(expected) == 2
    assert expected == {tuple(row[aliases.get(v, v)] for v in model.variables) for row in _zeros(reduced)}
