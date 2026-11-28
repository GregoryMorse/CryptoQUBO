import copy
import pytest
from compiler.affine_count_circuit import CountBuilder, verify
from compiler.zero_chart_dyadic_lift import recognize
from compiler.count_program_dyadic_lift import lower


def test_small_exact_count_program_lift_and_tampered_source():
    b = CountBuilder(1)
    parent = dict(modulus=4, target=1, variables=1, auxiliary_bits=0,
        coefficients=b.coefficients(), left_offset=1, right_offset=1,
        left_weights=[2], right_weights=[2], affine_count_dag=b.proof_program())
    parent['verification'] = verify(parent)
    result = recognize(parent, seconds=2, maximum_cells=2)
    assert result['candidate'] is not None
    point = lower(parent, result['candidate'])
    assert point['modulus'] == 8
    assert verify(point)['unit_pairs'] == 4
    bad = copy.deepcopy(result['candidate']); bad['coefficients'][0] += 1
    with pytest.raises(ValueError):
        lower(parent, bad)
