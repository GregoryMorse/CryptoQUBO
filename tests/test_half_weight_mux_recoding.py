import copy
import itertools
import json

import pytest

from compiler.half_weight_mux_recoding import equal_mux, recognize, compile_recoding
from compiler.majority_cell_orientation import extract_circuit, cell_coefficients
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, residues
from sat_qubo.modular_cache import _zero_auxiliary_terms


def majority(a, b, c):
    return int(a + b + c >= 2)


def test_universal_selector_identity_and_even_modulus_decoder():
    for a, d, b, c in itertools.product(range(2), repeat=4):
        u, v = majority(a, d, b), majority(a, d, c)
        y = equal_mux(a, d, b, c)
        assert y == b ^ u ^ v
        for m in (2, 4, 6, 128, 4096, 10**10):
            assert (m // 2 * y - m // 2 * (b + u + v)) % m == 0


def test_selector_parity_slice_exactly_obstructs_a_standalone_zero_auxiliary_QUBO():
    # Fix b=1,c=0. Then y=XNOR(a,d). The two parity classes have identical
    # moments through degree2, so a nonnegative quadratic zero on one class
    # must also be zero on the other. This is an exact integer certificate,
    # not a floating LP status or a lower bound on the full inverse leaf.
    good = []; bad = []
    for a, d in itertools.product(range(2), repeat=2):
        y = equal_mux(a, d, 1, 0)
        good.append((a, d, 1, 0, y)); bad.append((a, d, 1, 0, 1 - y))
    for degree in range(3):
        for axes in itertools.combinations(range(5), degree):
            assert sum(all(row[i] for i in axes) for row in good) == sum(
                all(row[i] for i in axes) for row in bad)


@pytest.fixture(scope='module')
def source():
    return next(e for e in json.loads(SHARED_CATALOG.read_bytes())['entries'] if e['modulus'] == 4096)


def test_4096_recoding_retires_selector_and_replays_every_unit_row(source):
    circuit = extract_circuit(source)
    rule = recognize(source, circuit)
    assert rule['output'] == 18
    assert rule['controls'] == [2, 19] and rule['choices'] == [4, 15]
    candidate, dag = compile_recoding(source, rule, circuit)
    assert candidate['variables'] == 24 and candidate['auxiliary_bits'] == 0
    assert len(dag['cells']) == 13 and not dag['unresolved_outputs']
    retained = [i for i in range(23) if i != 18]
    covered = set()
    for old in source['verification']['all_zero_words']:
        bits = [old >> i & 1 for i in retained] + [0, 0]
        for cell in dag['cells']:
            bits[cell['output']] = int(sum(bits[i] ^ (cell['phase'] >> j & 1)
                for j, i in enumerate(cell['inputs'])) >= 2)
        actual = residues(candidate, bits)
        assert actual == residues(source, [old >> i & 1 for i in range(23)])
        assert actual[0] * actual[1] % 4096 == 1
        covered.add(actual)
    assert len(covered) == 2048
    # Each literal cell is globally nonnegative, not just zero on source rows.
    for phase in range(8):
        q = cell_coefficients(4, 3, [0, 1, 2], phase)
        constant, linear, pairs = _zero_auxiliary_terms(q, 4)
        for word in range(16):
            energy = constant + sum(v * (word >> i & 1) for i, v in enumerate(linear))
            energy += sum(v * (word >> i & 1) * (word >> j & 1) for (i, j), v in pairs.items())
            assert energy >= 0


def test_recoding_rejects_wrong_weight_provenance_and_relation(source):
    circuit = extract_circuit(source)
    rule = recognize(source, circuit)
    bad = copy.deepcopy(rule); bad['source_fingerprint'] = 'wrong'
    with pytest.raises(ValueError, match='provenance'):
        compile_recoding(source, bad, circuit)
    bad = copy.deepcopy(rule); bad['choices'] = list(reversed(bad['choices']))
    with pytest.raises(ValueError, match='every source row'):
        compile_recoding(source, bad, circuit)
    bad = copy.deepcopy(source); bad['left_weights'][18] = 1
    with pytest.raises(ValueError):
        compile_recoding(bad, rule, circuit)
