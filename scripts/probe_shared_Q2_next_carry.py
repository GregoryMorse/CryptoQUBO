"""Exact next-carry recognition on the newly recovered unit2048 Q2 chart.

This is a finite source-chart circuit test, not a new QUBO or a recurrence.
The affine decoder offsets and all ACTUAL source zeros are retained.
"""
from pathlib import Path
import argparse
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, inverse_leaf_fingerprint
from compiler.carry_cell_phase_search import search, replay
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():
        raise ValueError('fresh source-bound next-carry artifact required')
    leaf = compile_shared_inverse_leaf(2048, coefficient_cap=2)
    n = leaf['variables']; p = leaf['modulus']
    words = leaf['verification']['all_zero_words']
    if n != 20 or len(words) != 1024:
        raise ValueError('reviewed new twenty-port/all1024zero chart required')
    columns = [sum((w >> i & 1) << j for j, w in enumerate(words)) for i in range(n)]
    columns.append((1 << len(words)) - 1)  # free NOT/affine constant, not a physical variable
    carry = 0
    for j, word in enumerate(words):
        A = leaf['left_offset'] + sum(v * (word >> i & 1) for i, v in enumerate(leaf['left_weights']))
        B = leaf['right_offset'] + sum(v * (word >> i & 1) for i, v in enumerate(leaf['right_weights']))
        if (A * B - 1) % p:
            raise ValueError('source zero does not have the required unit product')
        carry |= (((A * B - 1) // p) & 1) << j
    result = search(columns, carry, len(words), seconds=15)
    for match in result['matches']:
        replay(match, columns, carry, len(words))
    atomic_json(output, dict(status='finite_new_shared_Q2_parent_carry_recognition_finished',
        parent_modulus=p, target_modulus=2 * p, parent_variables=n,
        parent_fingerprint=inverse_leaf_fingerprint(leaf), source_zero_words=words,
        source_columns_including_free_constant=columns, carry_truth_bits=carry,
        recognition=result, parent_complete_cube_audited=True,
        new_QUBO_or_uniform_recurrence_NOT_claimed=True))
    print(result['status'], result.get('matched_circuits'), result.get('seconds'), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)
