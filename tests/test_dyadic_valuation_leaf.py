from itertools import product
import pytest
from sat_qubo.dyadic_valuation_leaf import (
    free_unit_leaf, compile_valuation_leaf, decode, energy, witness, metrics,
    verify_valuation_components, compile_catalog_valuation_leaf)


@pytest.mark.parametrize('q', range(1, 7))
def test_free_affine_parent_is_an_exact_complete_inverse_cube(q):
    parent = free_unit_leaf(q)
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf
    audit = verify_shared_leaf(parent)
    assert audit['unit_pairs'] == 1 << (q - 1)
    assert len(audit['all_zero_words']) == 1 << (q - 1)


def test_free_parent_must_not_cross_the_known_failure_boundary():
    with pytest.raises(ValueError):
        free_unit_leaf(7)


@pytest.mark.parametrize('q,t', [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 1), (6, 1)])
@pytest.mark.parametrize('bounded', [False, True])
def test_complete_small_cubes_and_all_semantic_witnesses(q, t, bounded):
    leaf = compile_valuation_leaf(free_unit_leaf(q), t, bounded_fanout=bounded, target_unit=3)
    proof = verify_valuation_components(leaf)
    assert proof['status'] == 'exact_compositional_soundness_and_completeness_verified'
    covered = set()
    for bits in product((0, 1), repeat=leaf['variables']):
        E = energy(leaf, bits)
        assert E >= 0
        pair = decode(leaf, bits)
        if E == 0:
            assert pair[0] * pair[1] % leaf['modulus'] == leaf['target']
            covered.add(pair)
    expected = {(a, b) for a in range(leaf['modulus']) for b in range(leaf['modulus'])
                if a * b % leaf['modulus'] == leaf['target']}
    assert covered == expected
    assert len(covered) == (t + 1) * (1 << (q + t - 1))
    for a, b in covered:
        bits = witness(leaf, a, b)
        assert decode(leaf, bits) == (a, b)
        assert energy(leaf, bits) == 0


def test_large_top_valuation_is_linear_sparse_bounded_degree_but_not_a_unit_leaf():
    r = 1024
    leaf = compile_valuation_leaf(free_unit_leaf(1), r - 1, bounded_fanout=True)
    stats = metrics(leaf)
    assert verify_valuation_components(leaf)['complete_polynomial_identity']
    assert stats['variables'] == 3 * r - 3
    assert stats['quadratic_terms'] == 4 * (r - 1) - 1
    assert stats['maxQ'] == 2
    assert stats['max_degree'] <= 4
    assert stats['max_abs_h_times4'] <= 2
    assert stats['max_abs_J_times4'] == 2
    assert leaf['target'] != 1
    assert not leaf['uniform_linear_unit_inverse_compiler_proved']
    for i in (0, 1, 17, 511, 1022, 1023):
        a = (1 << i) * 3 % leaf['modulus']
        b = (1 << (r - 1 - i)) * 5 % leaf['modulus']
        assert energy(leaf, witness(leaf, a, b)) == 0


def test_parent_coordinates_are_replicated_without_hiding_them_as_auxiliaries():
    leaf = compile_valuation_leaf(free_unit_leaf(4), 16, bounded_fanout=True)
    stats = metrics(leaf)
    assert stats['variables'] == 3 * 17 + 6 * 16
    assert stats['auxiliary_bits'] == 0
    assert stats['maxQ'] <= 5
    assert stats['max_degree'] <= 10
    assert verify_valuation_components(leaf)['all_domain_wall_decoder_positions_proved']
    modulus = leaf['modulus']
    for i in (0, 1, 7, 15, 16):
        a = ((1 << i) * 11) % modulus
        b = ((1 << (16 - i)) * pow(11, -1, modulus)) % modulus
        witness(leaf, a, b)


def test_noncanonical_inputs_and_wrong_targets_are_rejected():
    parent = free_unit_leaf(4)
    for t in (-1, 8193, True):
        with pytest.raises(ValueError):
            compile_valuation_leaf(parent, t)
    with pytest.raises(ValueError):
        compile_valuation_leaf(parent, 1, target_unit=2)
    leaf = compile_valuation_leaf(parent, 1)
    with pytest.raises(ValueError):
        witness(leaf, 1, 1)
    with pytest.raises(ValueError):
        decode(leaf, [0] * (leaf['variables'] - 1))


@pytest.mark.parametrize('mutation', ['offset', 'weight', 'energy', 'layout', 'target', 'parent'])
def test_compositional_verifier_rejects_tampered_evidence(mutation):
    leaf = compile_valuation_leaf(free_unit_leaf(4), 2, bounded_fanout=True)
    if mutation == 'offset':
        leaf['right_offset'] ^= 1
    elif mutation == 'weight':
        leaf['left_weights'][leaf['layout']['products'][0][0]] ^= 1
    elif mutation == 'energy':
        leaf['linear'][0] += 1
    elif mutation == 'layout':
        leaf['layout']['highs'][0] = leaf['layout']['selectors'][0]
    elif mutation == 'target':
        leaf['target'] += 1
    else:
        leaf['unit_parent']['coefficients'][0] -= 1
    with pytest.raises(ValueError):
        verify_valuation_components(leaf)


def test_identity_unit_case_does_not_claim_to_generate_a_new_width():
    parent = free_unit_leaf(4)
    leaf = compile_valuation_leaf(parent, 0)
    proof = verify_valuation_components(leaf)
    assert leaf['variables'] == parent['variables']
    assert proof['valid_semantic_pairs'] == 8
    for a in range(1, 16, 2):
        witness(leaf, a, pow(a, -1, 16))


def test_existing_modular_binding_equations_accept_the_shared_nonunit_interface():
    from sat_qubo.shared_inverse_leaf import binary_binding_equations
    leaf = compile_valuation_leaf(free_unit_leaf(6), 1, target_unit=3)
    layout, equations = binary_binding_equations(leaf, 7, 7)
    for a, b in [(2, 3), (3, 2), (65, 6), (126, 125)]:
        assert a * b % 128 == 6
        values = [0] * len(equations[0][1])
        values[:leaf['variables']] = witness(leaf, a, b)
        for side, operand in [('left', a), ('right', b)]:
            for i, port in enumerate(layout[side + '_factor']):
                values[port] = operand >> i & 1
            quotient = (leaf[side + '_offset'] + sum(w * v for w, v in
                        zip(leaf[side + '_weights'], values))) // leaf['modulus']
            assert quotient < 1 << len(layout[side + '_quotient'])
            for i, port in enumerate(layout[side + '_quotient']):
                values[port] = quotient >> i & 1
        assert all(c + sum(w * v for w, v in zip(weights, values)) == 0 for c, weights in equations)


def test_linear_congruence_pair_enumeration_agrees_with_independent_grid():
    from sat_qubo.dyadic_valuation_leaf import modular_product_pairs, verify_all_valuation_witnesses
    for m in (2,4,7,8,9,16,27):
        for k in range(m):
            assert list(modular_product_pairs(m,k))==[(a,b) for a in range(m) for b in range(m) if a*b%m==k]
    leaf=compile_valuation_leaf(free_unit_leaf(4),2,target_unit=3)
    assert verify_all_valuation_witnesses(leaf)==96


def test_recipe_loading_and_odd_retargeting(tmp_path):
    import json
    path = tmp_path / 'recipes.json'
    path.write_text(json.dumps(dict(format='cryptoqubo.dyadic-valuation-constructor-catalog.v1',
        entries=[dict(modulus=128, target=2, valuation=1, residual_width=6,
                      bounded_fanout=False, parent_kind='free_affine_unit_cube')])))
    leaf = compile_catalog_valuation_leaf(128, 6, path=path)
    assert leaf['target'] == 6
    assert decode(leaf, witness(leaf, 2, 3)) == (2, 3)
    assert leaf['verification']['complete_polynomial_identity']
    with pytest.raises(ValueError):
        compile_catalog_valuation_leaf(128, 1, path=path)


def test_recipe_loader_rejects_stale_parent_content(tmp_path):
    import json
    path = tmp_path / 'recipes.json'
    parent = tmp_path / 'parent.json'; parent.write_text('{}')
    path.write_text(json.dumps(dict(format='cryptoqubo.dyadic-valuation-constructor-catalog.v1',
        entries=[dict(modulus=256, target=2, valuation=1, residual_width=7,
                      bounded_fanout=False, parent_kind='shared_unit_catalog',
                      parent_catalog_sha256='0' * 64)])))
    with pytest.raises(ValueError, match='catalog changed'):
        compile_catalog_valuation_leaf(256, 2, path=path, shared_path=parent)


def test_published_recipes_recompile_exactly_and_are_explicitly_not_unit_compilers():
    import json
    from sat_qubo.dyadic_valuation_leaf import VALUATION_CATALOG
    payload = json.loads(VALUATION_CATALOG.read_text(encoding='utf-8'))
    assert payload['recipe_catalog_not_expanded_QUBO_database']
    assert not payload['uniform_linear_unit_inverse_compiler_proved']
    from scripts.generate_dyadic_valuation_catalog import SPECS
    from scripts.extend_dyadic_valuation_catalog import EXTENSION_SPECS
    from scripts.publish_routed_valuation_catalog import NEW
    routed = bool(payload.get('affine_routing_epoch'))
    assert [(r['modulus'],r['target']) for r in payload['entries']]==[*SPECS,*EXTENSION_SPECS,*(NEW if routed else ())]
    for recipe in payload['entries']:
        leaf = compile_catalog_valuation_leaf(recipe['modulus'], recipe['target'])
        assert metrics(leaf) == recipe['metrics']
        assert leaf['verification'] == recipe['component_proof']
        assert leaf['auxiliary_bits'] == 0
        assert not leaf['legacy_disjoint_radix_entry']


def test_published_recipe_summary_is_regenerated_from_the_json():
    import json
    from sat_qubo.dyadic_valuation_leaf import VALUATION_CATALOG
    from scripts.generate_dyadic_valuation_catalog import summary
    payload = json.loads(VALUATION_CATALOG.read_text(encoding='utf-8'))
    assert VALUATION_CATALOG.with_suffix('.txt').read_text(encoding='utf-8') == summary(payload)


def test_extended_4096_recipe_constructs_both_valuation_splits_after_retargeting():
    leaf=compile_catalog_valuation_leaf(4096,6)
    expected = (38,2) if 'product_phases' in leaf['layout'] else (38,3) if 'route' in leaf else (41,20)
    assert (metrics(leaf)['variables'],metrics(leaf)['maxQ'])==expected
    for pair in [(2,3),(3,2),(2,2051),(2051,2),(4095,4090)]:
        bits=witness(leaf,*pair)
        assert energy(leaf,bits)==0 and decode(leaf,bits)==pair


def test_parent_fingerprint_allows_unrelated_catalog_edits_but_not_parent_edits(tmp_path):
    import json
    import hashlib
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint
    parent = compile_shared_inverse_leaf(128)
    parent_path = tmp_path / 'parents.json'
    source = dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1', entries=[parent])
    parent_path.write_text(json.dumps(source))
    source_hash = hashlib.sha256(parent_path.read_bytes()).hexdigest()
    recipes = tmp_path / 'recipes.json'
    recipes.write_text(json.dumps(dict(format='cryptoqubo.dyadic-valuation-constructor-catalog.v1',
        entries=[dict(modulus=256, target=2, valuation=1, residual_width=7,
                      bounded_fanout=False, parent_kind='shared_unit_catalog',
                      parent_catalog_sha256=source_hash, parent_leaf_sha256=inverse_leaf_fingerprint(parent))])))
    source['unrelated_catalog_note'] = 'does not change the parent polynomial or ports'
    parent_path.write_text(json.dumps(source))
    leaf = compile_catalog_valuation_leaf(256, 2, path=recipes, shared_path=parent_path)
    assert leaf['verification']['complete_polynomial_identity']
    source['entries'][0]['left_offset'] ^= 2
    parent_path.write_text(json.dumps(source))
    with pytest.raises(ValueError, match='parent certificate changed'):
        compile_catalog_valuation_leaf(256, 2, path=recipes, shared_path=parent_path)
