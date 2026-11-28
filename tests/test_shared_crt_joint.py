from dataclasses import replace
from itertools import combinations
from itertools import product
import json
import math

import dimod
import pytest

from sat_qubo.block_multiplication_qubo import _bounded_unsigned_weights, _encode_bounded_value
from sat_qubo.block_multiplication_qubo import _PortedArithmeticBuilder
from sat_qubo.crt_literal_fold import literal_fold_word
from sat_qubo.crt_copy_quotient import quotient_crt_copies
from sat_qubo.shared_crt import (
    MIXED_LAYOUTS, _dyadic_prefix, _mixed_factor_packet, _power_remainders, _prefix_residual,
    _valid_cyclotomic,
)

from sat_qubo.shared_crt_joint import (
    Choice, JointCatalogCompiler, _price, choose_joint_cover, joint_crt_witness,
    packet_candidates, root_packet_candidates, viable_cover_inventory,
)
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf, inverse_leaf_fingerprint, metrics, shared_inverse_portfolio,
)


def test_joint_cover_matches_exhaustive_peak_and_additive_ties():
    inventory = {3: 3, 9: 3, 5: 5, 25: 5, 7: 7, 11: 11}
    menu = (
        Choice((3,), 0, 1, 2, 3, 1, 1, 3),
        Choice((9,), 0, 1, 4, 3, 1, 4, 3),
        Choice((5,), 0, 1, 3, 1, 1, 1, 3),
        Choice((25,), 0, 1, 6, 7, 1, 5, 3),
        Choice((7,), 0, 1, 5, 4, 1, 1, 3),
        Choice((11,), 0, 1, 3, 8, 1, 1, 3),
        Choice((9, 25), 6, 1, 8, 7, 2, 5, 8),
        Choice((3, 7), 4, 1, 5, 6, 2, 2, 5),
        Choice((9, 5), 7, 1, 6, 5, 2, 2, 2),
    )

    def rank(options):
        return (sum(c.variables for c in options), max((c.cap for c in options), default=0),
                sum(c.unshared for c in options), sum(c.coupling_price for c in options),
                sum(c.l1_price for c in options))

    feasible = []
    for count in range(len(menu) + 1):
        for selection in combinations(menu, count):
            flat = [m for c in selection for m in c.moduli]
            if len(set(inventory[m] for m in flat)) == len(flat):
                feasible.append((math.prod(flat), rank(selection)))
    for need in range(2, 7*9*25*11, 31):
        result, _ = choose_joint_cover(menu, inventory, need)
        assert rank(result) == min(w for capacity, w in feasible if capacity >= need)


def test_packet_menu_uses_valid_signs_and_independent_prime_powers():
    inventory = {5: 5, 13: 13, 25: 5, 17: 17, 41: 41}
    items = packet_candidates(inventory, 15, max_stride=12)
    assert (6, -1, (5, 13)) in items
    assert (10, -1, (25, 41)) in items
    for stride, sign, moduli in items:
        assert len({inventory[m] for m in moduli}) == len(moduli)
        assert all(pow(2, stride, m) == sign % m for m in moduli)


def test_cover_focus_keeps_every_modulus_with_a_possible_completion():
    inventory = {3: 3, 9: 3, 5: 5, 25: 5, 125: 5, 7: 7, 49: 7}
    for needed in (1, 100, 1000, 55125, 55126):
        actual = set(viable_cover_inventory(inventory, needed))
        possible = set()
        for pick in product((None, 3, 9), (None, 5, 25, 125), (None, 7, 49)):
            options = [m for m in pick if m is not None]
            if math.prod(options) >= needed:
                possible.update(options)
        assert actual == possible


def test_root_menu_uses_certified_periods_and_no_duplicate_prime_bases():
    inventory = {3: 3, 9: 3, 5: 5, 7: 7, 13: 13, 17: 17}
    options = root_packet_candidates(inventory, 24, max_stride=16)
    assert (4, 3, (5, 7, 9, 13)) in options
    for stride, order, moduli in options:
        assert stride * order < 24
        assert all(pow(2, stride*order, m) == 1 for m in moduli)
        assert any(pow(2, 2*stride, m) != 1 for m in moduli)
        assert len({inventory[m] for m in moduli}) == len(moduli)


def test_cyclotomic_shortcuts_prove_values_not_just_orders():
    assert pow(4, 3, 9) == 1
    assert _valid_cyclotomic(4, 9, 3) is None
    assert _valid_cyclotomic(2, 7, 3) == (1, 1, 1)
    for modulus, root, order in ((7, 2, 3), (5, 2, 4), (13, 4, 6)):
        poly = _valid_cyclotomic(root, modulus, order)
        for exponent, remainder in enumerate(_power_remainders(poly, order)):
            assert sum(x*root**i for i, x in enumerate(remainder)) % modulus == pow(root, exponent, modulus)


def test_signed_packet_and_singleton_stitch_exact_size_and_factor_witness():
    runner = JointCatalogCompiler(49, 3, 3)
    packet = (6, -1, (5, 13))
    block, meta = runner.build_block(packet[2], (packet,))
    fold = _price(block, meta, 6, -1)
    block, meta = runner.build_block((8,))
    lone = _price(block, meta, 0, 1)
    model, code = runner.assemble((fold, lone))
    sample = joint_crt_witness(code, 7, 7)
    assert model.energy(sample) == 0
    assert set(sample) == set(model.variables)
    assert len(model.variables) == fold.variables + lone.variables
    assert max(map(abs, (*model.linear.values(), *model.quadratic.values()))) <= max(fold.cap, lone.cap)
    assert any(a.startswith("j0:") and b.startswith("j1:")
               or a.startswith("j1:") and b.startswith("j0:") for a, b in model.quadratic)


def test_joint_cover_replays_block_specific_coefficient_budgets():
    runner = JointCatalogCompiler(49, 3, 3, coefficient_cap=64)
    packet = (6, -1, (5, 13))
    block, meta = runner.build_block(packet[2], (packet,), block_cap=32)
    fold = replace(_price(block, meta, 6, -1), build_cap=32)
    block, meta = runner.build_block((8,), block_cap=16)
    lone = replace(_price(block, meta, 0, 1), build_cap=16)
    model, code = runner.assemble((fold, lone))
    sample = joint_crt_witness(code, 7, 7)
    assert set(sample) == set(model.variables)
    assert model.energy(sample) == 0
    assert max(map(abs, (*model.linear.values(), *model.quadratic.values()))) <= max(fold.cap, lone.cap)
    with pytest.raises(ValueError, match="compiler budget"):
        runner.assemble((replace(fold, build_cap=96), lone))


def test_adapter_only_history_replays_a_pinned_decoder_without_changing_default():
    p = 49
    plain = shared_inverse_portfolio()[p]
    portfolio = shared_inverse_portfolio(include_adapter_variants=True)[p]
    archive, = [k for k in set(portfolio)-set(plain) if metrics(portfolio[k])["maxQ"]==58]
    native = compile_shared_inverse_leaf(p)
    native_id = inverse_leaf_fingerprint(native)
    assert metrics(native)["maxQ"]<58 and archive!=native_id
    assert metrics(portfolio[archive])["maxQ"]==58
    runner = JointCatalogCompiler(15,2,3,coefficient_cap=64,fold_backend="literal-sum")
    base = _price(*runner.build_block((p,)),0,1)
    old = _price(*runner.build_block((p,),leaf_variants=((p,archive),)),0,1)
    assert base.leaf_variants==()
    # Replay a JSON round trip without relying on list/tuple equality.
    text = json.dumps(old.__dict__)
    incoming = json.loads(text)
    incoming["moduli"]=tuple(incoming["moduli"])
    piece = Choice(**incoming)
    assert piece==old
    bqm,meta = JointCatalogCompiler(15,2,3,fold_backend="literal-sum").assemble((piece,))
    sample = joint_crt_witness(meta,3,5)
    assert set(sample)==set(bqm.variables) and bqm.energy(sample)==0
    assert meta["parts"][0][1]["leaf_variants"]==((p,archive),)
    assert inverse_leaf_fingerprint(compile_shared_inverse_leaf(p))==native_id
    with pytest.raises(ValueError,match="pinned leaf fingerprint"):
        runner.assemble((replace(piece,leaf_variants=((p,"0"*64),)),))
    with pytest.raises(ValueError,match="coefficient cap"):
        runner.assemble((replace(piece,build_cap=16),))


def test_variant_prices_respect_finite_menu_and_global_cover_cap():
    p=49
    runner=JointCatalogCompiler(15,2,3,coefficient_cap=64)
    # The inventory restriction isolates the candidate's controlled block.
    runner.inventory={p:7}
    priced,packets,ledger=runner.price(packet_limit=0,leaf_variant_limit=2)
    assert len(priced)==3 and not packets
    assert len(ledger["singleton_trials"])==3
    assert sum(bool(p.leaf_variants) for p in priced)==2
    choice,_=choose_joint_cover(priced,runner.inventory,runner.needed)
    assert rank_of(choice[0])==min(map(rank_of,priced))


def rank_of(c):
    return (c.variables,c.cap,c.unshared,c.coupling_price,c.l1_price)


def test_copy_quotient_is_exact_on_entire_identified_subcube():
    # Synthetic nonnegative factors; the two equation penalties provide the
    # same copy provenance as production factor and arithmetic ports.
    model = dimod.BinaryQuadraticModel({"a": 1, "b": 2, "c": 1, "z": 1},
                                       {("a", "b"): -2, ("b", "c"): -2, ("c", "z"): 2},
                                       0, dimod.BINARY)
    cert = dict(factor_copy_edges=(("a", "b"),), factor_ports={"a": "b"},
                parts=(({"v1": "b", "v2": "c"}, {"operations": [("copy", "v1", "v2")]}),))
    tight, _ = quotient_crt_copies(model, cert, coefficient_cap=2, degree_cap=1, field_cap=.25)
    assert len(tight.variables) > 2
    quotient, recovered = quotient_crt_copies(model, cert, coefficient_cap=2, degree_cap=2)
    assert recovered["copy_contractions"] == {"factor": 1, "internal": 1}
    aliases = recovered["copy_representatives"]
    assert len(aliases) == 2
    left, zeros = [], []
    for bits in product((0, 1), repeat=4):
        s = dict(zip(model.variables, bits))
        assert model.energy(s) >= 0
        if model.energy(s) == 0:
            assert all(s[v] == s[w] for v, w in aliases.items())
            left.append(tuple(s[v] for v in quotient.variables))
    for bits in product((0, 1), repeat=2):
        s = dict(zip(quotient.variables, bits))
        lifted = {v: s[aliases.get(v, v)] for v in model.variables}
        assert model.energy(lifted) == quotient.energy(s)
        if quotient.energy(s) == 0:
            zeros.append(bits)
    assert sorted(left) == sorted(zeros)


def test_copy_quotient_preserves_factor_witness():
    packets = ((6, -1, (5, 13)),)
    runner = JointCatalogCompiler(121, 4, 4)
    folded, info = runner.build_block((5, 13), packets)
    separate, other = runner.build_block((8,))
    model, cert = runner.assemble((_price(folded, info, 6, -1),
                                   _price(separate, other, 0, 1)))
    model2, cert2 = quotient_crt_copies(model, cert, coefficient_cap=64, degree_cap=12)
    state = joint_crt_witness(cert2, 11, 11)
    assert len(model2.variables) < len(model.variables)
    assert set(model2.variables) == set(state)
    assert model2.energy(state) == 0


@pytest.mark.parametrize("left,right,m,others,side", [
    (11, 11, 16, (5, 7), "left"),
    (11, 13, 256, (), "right"),
    (131, 137, 128, (3, 17, 19), "right"),
])
def test_full_dyadic_prefix_bypasses_a_row_with_either_target_scaling(left, right, m, others, side):
    runner = JointCatalogCompiler(left*right, left.bit_length(), right.bit_length(), direct_dyadic=True)
    choices = [_price(*runner.build_block((p,)), 0, 1) for p in (m, *others)]
    model, cert = runner.assemble(choices)
    leaf = cert["parts"][0][1]["leaves"][0]
    assert leaf["dyadic_prefix"][:2] == (m, side)
    assert side not in leaf["bindings"]
    model, cert = quotient_crt_copies(model, cert, coefficient_cap=64, degree_cap=12)
    witness = joint_crt_witness(cert, left, right)
    assert set(witness) == set(model.variables)
    assert model.energy(witness) == 0


def test_dyadic_prefix_can_be_strictly_shorter_than_the_leaf():
    offset, weights = 5, (2, 28, 8, 8)
    prefix = _dyadic_prefix(dict(modulus=32, left_offset=offset, left_weights=weights,
                                 right_offset=0, right_weights=(1, 2, 4, 8)))
    assert prefix == (8, "left", ((1, 0, False), (2, 1, True)))
    for width in range(2, 7):
        word = tuple(f"p{i}" for i in range(1, width-1))
        code = ("z0", "z1", "z2", "z3")
        circuit = _PortedArithmeticBuilder()
        high, (constant, powers), new_offset, new_weights, _ = _prefix_residual(
            circuit, prefix, width, word, code, offset, weights)
        model = circuit.builder.bqm()
        for f in range((1 << (width-1))+1, (1 << width), 2):
            for bits in product((0, 1), repeat=len(code)):
                sample = {**dict(zip(code, bits)), **{v: f >> i & 1 for i, v in enumerate(word, 1)}}
                delta = f-offset-sum(w*b for w, b in zip(weights, bits))
                assert (model.energy(sample) == 0) == (delta % 8 == 0)
                if delta % 8 == 0:
                    residual = constant + sum(sample[v]*w for v, w in zip(high, powers))
                    residual -= new_offset + sum(w*b for w, b in zip(new_weights, bits))
                    assert residual == delta // 8


def test_wide_clipped_binary_witness_does_not_enumerate_subset_sums():
    maximum = (1 << 56) + 12_345_678
    weights = _bounded_unsigned_weights(maximum)
    for value in (0, 17, (1 << 56) - 1, 1 << 56, maximum):
        bits = _encode_bounded_value(value, weights)
        assert sum(a*b for a, b in zip(bits, weights)) == value
        assert bits[-1] == int(value >= 1 << 56)


def test_literal_adder_fold_has_exact_output_on_every_input():
    wire, amp = ("a", "b", "c", "d"), (1, -1, 2, -4)
    circuit = _PortedArithmeticBuilder()
    terminal = literal_fold_word(circuit, wire, amp)
    bqm = circuit.builder.bqm()
    for v in wire:
        if v not in bqm.variables:
            bqm.add_variable(v, 0)
    for bits in product((0, 1), repeat=len(wire)):
        sample = dict(zip(wire, bits))
        model = bqm.copy()
        model.fix_variables(sample)
        answers = dimod.ExactSolver().sample(model)
        values = set()
        for row in answers.data(["sample", "energy"]):
            if row.energy != 0:
                continue
            all_bits = sample | dict(row.sample)
            values.add(sum(((v if isinstance(v, int) else all_bits[v]) ^ f) << i
                           for i, (v, f) in enumerate(terminal)))
        assert values == {sum(abs(w) * (b ^ int(w < 0)) for b, w in zip(bits, amp))}


@pytest.mark.parametrize("layout", MIXED_LAYOUTS)
def test_mixed_fold_children_exact_for_every_assignment(layout):
    wires = ("x1", "x2", "x3", "x4")
    circuit = _PortedArithmeticBuilder()
    folds = _mixed_factor_packet(circuit, wires, 6, 2, layout)
    bqm = circuit.builder.bqm()
    for wire in set(wires) | {v for fold in folds.values() for v in fold["word"]}:
        if wire not in bqm.variables:
            bqm.add_variable(wire, 0)
    for bits in product((0, 1), repeat=len(wires)):
        fixed = dict(zip(wires, bits))
        reduced = bqm.copy()
        reduced.fix_variables(fixed)
        answers = (({}, reduced.offset),) if not reduced.num_variables else (
            dimod.ExactSolver().sample(reduced).data(["sample", "energy"]))
        values = set()
        for assignment, energy in answers:
            if energy:
                continue
            sample = fixed | dict(assignment)
            values.add(tuple(folds[sign]["origin"] + sum(sample[v]*w for v, w in
                             zip(folds[sign]["word"], folds[sign]["weights"])) for sign in (1, -1)))
        n = 33 + sum(value << i for i, value in enumerate(bits, 1))
        digits = tuple((n >> i) & 3 for i in range(0, 6, 2))
        assert values == {(sum(digits), digits[0] - digits[1] + digits[2])}
