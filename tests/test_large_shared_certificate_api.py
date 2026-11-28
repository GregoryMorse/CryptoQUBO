import copy
import json
import pytest
from compiler.affine_count_circuit import CountBuilder, expression
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, verify_shared_leaf, complement_shared_leaf


def larger_toy_proof():
    # A deliberately redundant TEST fixture, never a catalog candidate.
    # It exercises the large-leaf proof boundary with only two input words.
    builder = CountBuilder(1); previous = expression(0, [(0, 1)])
    for _ in range(25):
        previous = builder.majority([previous, previous, previous])
    return dict(modulus=4, target=1, variables=26, auxiliary_bits=0,
        left_offset=1, right_offset=1, left_weights=[0, 2, *([2] * 24)],
        right_weights=[2, 0, *([2] * 24)], coefficients=builder.coefficients(),
        affine_count_dag=builder.proof_program())


def test_large_typed_certificate_loads_but_default_native_guard_stays_strict(tmp_path):
    point = larger_toy_proof(); path = tmp_path / 'proof.json'
    path.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1', entries=[point])))
    with pytest.raises(ValueError, match='limited to24'):
        verify_shared_leaf(point)
    loaded = compile_shared_inverse_leaf(4, path=path)
    assert loaded['verification']['unit_pairs'] == 2
    assert loaded['verification']['status'] == 'verified'
    assert loaded['verification']['proof_method'] == 'integer_affine_count_DAG'
    assert loaded['verification']['input_assignments_enumerated'] == 2
    assert not loaded['verification']['complete_native_cube_enumerated']
    scaled = compile_shared_inverse_leaf(4, target=3, path=path)
    for word in loaded['verification']['all_zero_words']:
        values = [(scaled[s + '_offset'] + sum(w * (word >> i & 1) for i, w in enumerate(scaled[s + '_weights']))) % 4 for s in ('left', 'right')]
        assert values[0] * values[1] % 4 == 3


def test_large_polynomial_tampering_or_missing_proof_never_uses_the_recorded_receipt(tmp_path):
    point = larger_toy_proof(); path = tmp_path / 'proof.json'
    broken = copy.deepcopy(point); broken['coefficients'][0] += 1
    path.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1', entries=[broken])))
    with pytest.raises(ValueError, match='whole polynomial'):
        compile_shared_inverse_leaf(4, path=path)
    changed = complement_shared_leaf(point, 1)
    assert 'affine_count_dag' not in changed and 'source_affine_count_dag_before_complement' in changed
    path.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1', entries=[changed])))
    with pytest.raises(ValueError, match='typed certificate'):
        compile_shared_inverse_leaf(4, path=path)
