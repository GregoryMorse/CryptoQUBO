"""Record the global antipodal-pair bound against current verified prime cores.

This certifies VARIABLE COUNT only where the bound is attained. It does not
certify optimal coefficients, sparsity, adapters, or an all-width upper bound.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
from sympy import isprime
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.prime_inverse_cube_geometry import audit_prime_leaf_collisions
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():raise ValueError('fresh immutable prime bound audit required')
    raw=SHARED_CATALOG.read_bytes();payload=json.loads(raw);records=[]
    for entry in payload['entries']:
        p=entry['modulus']
        if p==2 or not isprime(p):continue
        leaf=compile_shared_inverse_leaf(p)
        row=audit_prime_leaf_collisions(leaf)
        row['source_fingerprint']=inverse_leaf_fingerprint(leaf)
        records.append(row)
        print(p,row['variables'],row['global_variable_lower_bound'],row['exact_variable_count_optimum_certified'],flush=True)
    if SHARED_CATALOG.read_bytes()!=raw:raise ValueError('prime catalog changed during the audit')
    result=dict(format='cryptoqubo.prime-antipodal-variable-bound-audit.v1',
        status='exact_prime_variable_bound_and_collision_audit_complete',
        source_catalog_sha256=hashlib.sha256(raw).hexdigest(),records=records,
        globally_variable_minimal_verified_primes=[r['prime']for r in records if r['exact_variable_count_optimum_certified']],
        lower_bound='2^v >= h(h-1)+2, h=(p-1)/2',
        scope='all nonnegative ideal quadratic encodings with two affine F_p readouts; offsets and hidden auxiliaries allowed',
        coefficient_or_sparsity_optimality_NOT_proved=True,uniform_compact_upper_bound_NOT_proved=True,
        prime_powers_NOT_covered=True,public_catalog_mutated=False)
    atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
