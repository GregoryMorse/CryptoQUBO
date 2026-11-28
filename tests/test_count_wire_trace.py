from itertools import combinations_with_replacement
from scripts.trace_conditional_count_cells import decompose


def bank():
    v = [(0, 1, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1)]
    v += [(1, *[-a for a in row[1:]]) for row in tuple(v)]
    pairs = {}
    for i, j in combinations_with_replacement(range(len(v)), 2):
        pairs.setdefault(tuple(a+b for a, b in zip(v[i], v[j])), (i, j))
    return v, pairs


def test_trace_recovers_exact_four_input_count_and_source_promise():
    vectors, pairs = bank()
    target = (0, 1, 1, 1, 1)
    result = decompose(target, vectors, pairs)
    assert len(result['wires']) == 4 and 'source_promise' in result
    assert tuple(sum(vectors[i][j] for i in result['wires']) for j in range(5)) == target


def test_output_reflection_is_tried_before_accepting_more_inputs():
    vectors, pairs = bank()
    result = decompose((3, -1, 0, 0, 0), vectors, pairs)
    assert result['reflected'] and result['wires'] == [0]


def test_wire_bank_exclusion_does_not_assume_missing_coordinates():
    vectors, pairs = bank()
    assert decompose((0, 5, 0, 0, 0), vectors, pairs) is None
