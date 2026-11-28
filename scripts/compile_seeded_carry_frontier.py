"""Compose and audit a seeded real carry circuit as a finite16384 leaf.

No automatic main-catalog admission: the compactness policy is separate
from exact mathematical validity. Preserve the source and all proof hashes.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(reference,carry,output):
    started=time.monotonic();parent=json.loads(reference.read_text());proposal=json.loads(carry.read_text())
    if(proposal['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
            or proposal['status']not in('finite_verified_carry_incumbent_NOT_uniform_compiler','verified_finite_root_window_carry_NOT_compiled_leaf')
            or proposal['cell_record']['source']!=parent['shared_leaf']):
        raise ValueError('completed source-bound actual carry incumbent required')
    proof=compile_record(proposal['cell_record'],finite_direct_frontier=True)
    proof.update(status='finite_16384_direct_gate_leaf_composition_verified',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        public_catalog_mutated=False,compactness_admission_NOT_assumed=True,
        uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,proof)
    leaf=proof['disjoint_leaf']
    print(dict(status=proof['status'],modulus=leaf['modulus'],variables=leaf['existing_variables'],
        maxQ=leaf['max_abs_coefficient'],NNZ=leaf['nonzero_coefficients'],L1=leaf['coefficient_l1'],
        unit_pairs=proof['all_high_orbit_unit_pairs'],parent_multiplier=proof['parent_penalty_multiplier'],
        seconds=proof['seconds']),flush=True)
    return proof


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.reference,a.carry,a.output)
