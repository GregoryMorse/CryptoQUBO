"""Check whether a newly compacted parent retains quadratic next-bit carry.

This is an exact full-care span diagnostic, not a new leaf. In particular,
finite variable savings do not automatically propagate to the next width.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.zero_chart_dyadic_lift import chart
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, compile_shared_inverse_leaf, inverse_leaf_fingerprint, verify_shared_leaf_certificate


def run(output):
    if output.exists():
        raise ValueError('fresh published-parent lookahead required')
    start = time.monotonic()
    records = []
    payload = json.loads(SHARED_CATALOG.read_bytes())
    primary = compile_shared_inverse_leaf(16384)
    older = next(p for p in payload['coefficient_frontier_variants'] if p['modulus'] == 16384 and p['variables'] == 36)
    older['verification'] = verify_shared_leaf_certificate(older)
    for role, parent in (('current_primary', primary), ('retained36_variable_chart', older)):
        zeros, columns, carry = chart(parent)
        affine = BinarySpan(((1 << len(zeros))-1, *columns))
        target = affine.reduce(carry)[0]
        quadratic = [affine.reduce(columns[i] & columns[j])[0] for i, j in combinations(range(len(columns)), 2)]
        span = BinarySpan(quadratic)
        remainder, _ = span.reduce(target)
        records.append(dict(variables=parent['variables'], role=role,
            parent_fingerprint=inverse_leaf_fingerprint(parent), complete_parent_rows=len(zeros),
            affine_rank=len(affine.basis), quadratic_quotient_rank=len(span.basis),
            next32768_carry_is_affine=not bool(target),
            next32768_carry_in_complete_quadratic_span=not bool(remainder),
            interpretation='A nonzero residual excludes sums of independent integer-affine bit1 count cells on THIS fixed parent,not cascaded/non-count cells or other parents. No count/size optimum is inferred from span membership.'))
    atomic_json(output, dict(status='published_parent_next_width_span_profile_complete',
        records=records, seconds=time.monotonic()-start, catalog_mutated=False,
        uniform_linear_compiler_proved=False))
    print('LIFTABILITY', [(r['variables'], r['next32768_carry_in_complete_quadratic_span']) for r in records], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)
