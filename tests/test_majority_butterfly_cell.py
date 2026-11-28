from compiler.majority_butterfly_cell import verify_primitive, boundary_states


def test_complete_universal_tile_and_exact_weighted_readout_conservation():
    proof = verify_primitive()
    assert proof['whole_tile_assignments_checked'] == 2048
    assert proof['old_state_count'] - proof['new_state_count'] == 1
    assert proof['projected_contexts'] == 36
    for raw in range(64):
        state, (U, V) = boundary_states(raw)
        b, Z = state[1], state[-1]
        for weight in (-7, 1, 2, 19):
            assert weight * (U + V) == weight * (Z + b)
            for modulus in (23, 37, 81, 128, 8192):
                assert weight * (U + V) % modulus == weight * (Z + b) % modulus


def test_solver_free_application_checks_structure_and_preserves_both_decoders():
    import pytest
    from compiler.majority_butterfly_cell import compile_rewrite
    from compiler.affine_count_circuit import CountBuilder, expression, literal, verify
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf
    builder = CountBuilder(7)
    a, b, c, d, t, u = [expression(0, [(i, 1)]) for i in range(6)]
    e = builder.majority([literal(a, 1), t, b])
    f = builder.majority([literal(u, 1), literal(c, 1), e])
    builder.majority([a, b, d]); builder.majority([a, literal(b, 1), c])
    builder.majority([c, d, e]); builder.majority([a, b, f])
    weights = [4] * 13; weights[0] = weights[1] = 2
    source = dict(modulus=8, target=1, variables=13, auxiliary_bits=0,
        coefficients=builder.coefficients(), affine_count_dag=builder.proof_program(),
        left_offset=1, right_offset=1, left_weights=weights, right_weights=weights.copy())
    verify(source)
    roles = dict(zip(('a','b','c','d','t','u','e','f','p','q','U','V'), [0,1,2,3,4,5,7,8,9,10,11,12]))
    point = compile_rewrite(source, roles)
    assert point['variables'] == 12 and point['auxiliary_bits'] == 0
    assert verify_shared_leaf(point)['unit_pairs'] == 4
    with pytest.raises(ValueError, match='butterfly'):
        compile_rewrite(source, dict(roles, t=roles['u'], u=roles['t']))


def test_balanced_nonterminal_consumers_work_and_asymmetric_ones_are_rejected():
    import pytest
    from compiler.majority_butterfly_cell import compile_rewrite
    from compiler.affine_count_circuit import CountBuilder, expression, literal, verify
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf
    from scripts.audit_partial_alias_candidate import scalar_energy
    for balanced in (True, False):
        builder = CountBuilder(7)
        a, b, c, d, t, u = [expression(0, [(i, 1)]) for i in range(6)]
        e = builder.majority([literal(a, 1), t, b])
        f = builder.majority([literal(u, 1), literal(c, 1), e])
        builder.majority([a, b, d]); builder.majority([a, literal(b, 1), c])
        U = builder.majority([c, d, e]); V = builder.majority([a, b, f])
        builder.majority([U, V, d] if balanced else [U, a, b])
        weights = [4] * 14; weights[0] = weights[1] = 2
        source = dict(modulus=8, target=1, variables=14, auxiliary_bits=0,
            coefficients=builder.coefficients(), affine_count_dag=builder.proof_program(),
            left_offset=1, right_offset=1, left_weights=weights, right_weights=weights.copy())
        proof = verify(source)
        roles = dict(zip(('a','b','c','d','t','u','e','f','p','q','U','V'), [0,1,2,3,4,5,7,8,9,10,11,12]))
        if not balanced:
            with pytest.raises(ValueError, match='quadratic-twin'):
                compile_rewrite(source, roles)
            continue
        point = compile_rewrite(source, roles)
        assert point['variables'] == 13 and point['nonterminal_balanced_consumers_supported']
        assert verify_shared_leaf(point)['unit_pairs'] == 4
        keep = [i for i in range(14) if i not in (11, 12)]
        for old in proof['all_zero_words']:
            Z = ((old >> 11) & 1) + ((old >> 12) & 1) - ((old >> 1) & 1)
            word = sum(((old >> axis) & 1) << j for j, axis in enumerate(keep)) | (Z << 12)
            assert scalar_energy(point['coefficients'], 13, word) == 0
