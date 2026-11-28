"""Compose a source-bound32768carry with a freshly replayed parent proof.

The primitive cells,all physical COPY/offset ports,full residue interfaces,
and every unit inverse pair are checked. Never infer main-catalog admission
or asymptotic bounds from successful finite composition.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.profile_composed_next_carry import composed_base_identity
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(reference,parent_carry,parent_proof,carry,output):
    started=time.monotonic();parent=json.loads(parent_proof.read_text());candidate=json.loads(carry.read_text())
    if(candidate['parent_proof_sha256']!=hashlib.sha256(parent_proof.read_bytes()).hexdigest()
            or candidate['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
            or candidate['status']!='verified_composed_root_carry_REQUIRES_compilation'):
        raise ValueError('completed source-bound actual root carry circuit required')
    record=dict(candidate['cell_record'],source=parent['shared_leaf'])
    proof=compile_record(record,finite_direct_frontier=True,composed_parent=(reference,parent_carry,parent_proof),
        composed_parent_replay_output=output.with_suffix('.parent-preflight.json'))
    # Bind the carry's stored care to the FRESH proof-derived parent,excluding
    # run-dependent timing metadata. The constructor never consumes that
    # submitted parent_base in place of the proof chain.
    fresh=json.loads(output.with_suffix('.parent-preflight.json').read_text())
    if composed_base_identity(fresh['source_base'])!=composed_base_identity(candidate['parent_base']):
        raise ValueError('carry and freshly verified parent algebra/care differ')
    proof.update(status='finite_32768_real_root_leaf_composition_verified',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),parent_carry_sha256=hashlib.sha256(parent_carry.read_bytes()).hexdigest(),
        parent_proof_sha256=hashlib.sha256(parent_proof.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        public_catalog_mutated=False,compactness_admission_NOT_assumed=True,uniform_linear_compiler_proved=False,
        parent_proof_is_compositional_NOT_full_cube_enumeration=True,seconds=time.monotonic()-started)
    atomic_json(output,proof);leaf=proof['disjoint_leaf']
    print(dict(status=proof['status'],modulus=leaf['modulus'],variables=leaf['existing_variables'],maxQ=leaf['max_abs_coefficient'],
        NNZ=leaf['nonzero_coefficients'],L1=leaf['coefficient_l1'],covered_unit_pairs=proof['all_high_orbit_unit_pairs'],
        parent_multiplier=proof['parent_penalty_multiplier'],seconds=proof['seconds']),flush=True)
    return proof


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','parent-carry','parent-proof','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.reference,a.parent_carry,a.parent_proof,a.carry,a.output)
