from itertools import product

import dimod
import pytest

from sat_qubo.block_multiplication_qubo import _PortedArithmeticBuilder
from sat_qubo.shared_crt import (
    ROOT_LAYOUTS, _neutral_tap, _row_plan, _weighted_power_cover, carry_save_shared_crt_factoring_bqm,
    carry_save_shared_crt_witness, possible_residue_packets,
)


@pytest.mark.parametrize("project,row_search", ((False, False), (True, False), (True, True)))
def test_affine_signed_binding_equivalence(project, row_search):
    modulus, width, offset, weights = 7, 5, 6, (3, 5, 0, 6)
    row = _row_plan(modulus, width, offset, weights, project_factors=project, row_search=row_search)
    for fb in product((0, 1), repeat=width - 2):
        factor = (1 << (width - 1)) + 1 + sum(v << i for i, v in enumerate(fb, 1))
        for word in product((0, 1), repeat=len(weights)):
            code = offset + sum(a*b for a, b in zip(weights, word))
            signed = row["shifted_constant"] + sum(a*b for a, b in zip(fb, row["factor_weights"]))
            signed -= sum(a*b for a, b in zip(word, row["code_weights"]))
            q, r = divmod(signed, modulus)
            accepted = r == 0 and 0 <= q <= sum(row["quotient_weights"])
            assert accepted == ((factor - code) % modulus == 0)


def test_source_neutral_tap_preserves_both_programmed_field_and_diagonal():
    builder = _PortedArithmeticBuilder()
    variable = _neutral_tap(builder, "source")
    cell = builder.builder.bqm()
    exact = dimod.ExactSolver().sample(cell)
    zeros = [dict(s) for s, energy in exact.data(["sample", "energy"]) if energy == 0]
    assert len(zeros) == 2 and all(s["source"] == s[variable] for s in zeros)
    assert cell.linear["source"] == 0
    assert not any(cell.spin.linear.values())


def test_shared_crt_59_and_67_with_affine_offsets_and_folded_ties():
    factors = (257, 263)
    target = factors[0] * factors[1]
    moduli = (59, 67, 81)
    dense, expanded = carry_save_shared_crt_factoring_bqm(target, 9, 9, moduli, fold_copies=False)
    folded, compact = carry_save_shared_crt_factoring_bqm(target, 9, 9, moduli)
    for bqm, metadata in ((dense, expanded), (folded, compact)):
        witness = carry_save_shared_crt_witness(metadata, *factors)
        assert set(witness) == set(bqm.variables)
        assert bqm.energy(witness) == 0
        assert max(max(map(abs, bqm.linear.values())), max(map(abs, bqm.quadratic.values()))) <= 64
    assert len(folded.variables) < len(dense.variables)
    for rec in compact["leaves"]:
        code = set(rec["code"])
        for _, alias in rec["folded_pairs"]:
            assert alias not in rec["adapter_port_indices"]
            assert set(folded.adj[rec["code"][alias]]) <= code


def test_shared_crt_rejects_nonunits_and_insufficient_moduli():
    with pytest.raises(ValueError, match="covering"):
        carry_save_shared_crt_factoring_bqm(257 * 263, 9, 9, (59, 67))
    with pytest.raises(ValueError, match="unit target"):
        carry_save_shared_crt_factoring_bqm(59 * 61, 6, 6, (59, 67, 81))


@pytest.mark.parametrize("target,valid", ((15, 5), (17, None), (21, 7)))
def test_shared_crt_exact_small_factor_projection(target, valid):
    model, _ = carry_save_shared_crt_factoring_bqm(target, 2, 3, (32,))
    assert len(model.variables) <= 20
    observed = set()
    for bit in (0, 1):
        fixed = model.copy()
        fixed.fix_variable("q1", bit)
        energy = dimod.ExactSolver().sample(fixed).first.energy
        assert energy >= 0
        if energy == 0:
            observed.add(5 + 2 * bit)
    assert observed == (set() if valid is None else {valid})


def test_exact_integer_cover_optimizer_against_exhaustive_tiny_portfolio():
    from math import prod

    groups = (((2, 4), (4, 8), (8, 9)), ((3, 3), (9, 7)), ((7, 5), (49, 17)))
    for needed in range(2, 301):
        ranks = []
        for selection in product(*(((1, 0), *group) for group in groups)):
            if prod(m for m, _ in selection) >= needed:
                moduli = tuple(m for m, _ in selection if m > 1)
                ranks.append((sum(c for _, c in selection), len(moduli), moduli))
        assert _weighted_power_cover(groups, needed) == min(ranks)


@pytest.mark.parametrize("fold_backend", ("equality", "literal-sum"))
def test_negative_sign_shared_factor_packet_reuses_one_exact_lift(fold_backend):
    a, b = 257, 263
    moduli = (5, 13, 59, 67, 81)
    assert (6, -1, (5, 13)) in possible_residue_packets(moduli, 6)
    model, meta = carry_save_shared_crt_factoring_bqm(
        a*b, 9, 9, moduli, residue_packets=((6, -1, (5, 13)),),
        binding="hybrid-carry", fold_backend=fold_backend,
    )
    assert meta["leaves"][0]["factor_words"] == meta["leaves"][1]["factor_words"]
    assert meta["leaves"][2]["factor_words"] == meta["words"]
    assert model.energy(carry_save_shared_crt_witness(meta, a, b)) == 0
    with pytest.raises(ValueError, match="incongruent"):
        carry_save_shared_crt_factoring_bqm(a*b, 9, 9, moduli,
                                           residue_packets=((6, 1, (5, 13)),))


def test_mixed_packet_exposes_both_residues_from_shared_phase_operations():
    a, b = 257, 263
    group = (5, 7, 9, 13)
    model, meta = carry_save_shared_crt_factoring_bqm(
        a*b, 9, 9, (*group, 59, 67), residue_packets=((6, 0, group),),
        binding="hybrid-carry", fold_backend="literal-sum",
    )
    sample = carry_save_shared_crt_witness(meta, a, b)
    assert model.energy(sample) == 0
    assert set(sample) == set(model.variables)
    folds = meta["residue_packets"][0]["folds"]
    for side, factor in (("left", a), ("right", b)):
        for sign, compatible in ((1, (7, 9)), (-1, (5, 13))):
            fold = folds[side][sign]
            v = fold["origin"] + sum(sample[w]*d for w, d in zip(fold["word"], fold["weights"]))
            assert all(v % m == factor % m for m in compatible)
    with pytest.raises(ValueError, match="incongruent"):
        carry_save_shared_crt_factoring_bqm(a*b, 9, 9, (*group, 59, 67),
                                           residue_packets=((6, 0, (5, 13)),))


@pytest.mark.parametrize("layout", ROOT_LAYOUTS)
def test_ternary_phase_packet_with_genuine_order_three_residues(layout):
    a, b = 257, 263
    moduli = (7, 13, 59, 67)
    bqm, metadata = carry_save_shared_crt_factoring_bqm(
        a*b, 9, 9, moduli, binding="hybrid-carry", fold_backend="literal-sum",
        root_packets=((4, 3, (7, 13), layout),),
    )
    witness = carry_save_shared_crt_witness(metadata, a, b)
    assert set(witness) == set(bqm.variables)
    assert bqm.energy(witness) == 0
    assert metadata["root_packets"] == [
        {"stride": 4, "order": 3, "moduli": (7, 13), "layout": layout},
    ]
    assert max(map(abs, (*bqm.linear.values(), *bqm.quadratic.values()))) <= 64
    with pytest.raises(ValueError, match="incongruent root"):
        carry_save_shared_crt_factoring_bqm(a*b, 9, 9, moduli,
                                           root_packets=((4, 4, (7, 13), layout),))


def test_cyclotomic_packet_preserves_incongruent_prime_power_fallback():
    a, b = 257, 263
    model, meta = carry_save_shared_crt_factoring_bqm(
        a*b, 9, 9, (5, 7, 9, 59, 67), binding="hybrid-carry", fold_backend="literal-sum",
        root_packets=((2, 3, (7, 9), "cyclotomic-inline"),),
    )
    assert model.energy(carry_save_shared_crt_witness(meta, a, b)) == 0
