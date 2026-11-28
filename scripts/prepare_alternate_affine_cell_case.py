"""Freshly reverify another composed parent and export its actual carry care.

No coefficient or cell-count result from parentA transfers to parentB.
The existing independent parent proof is replayed, then every original carry
cell is checked by the shared joint-problem exporter as a feasible circuit.
"""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_composed_next_carry import run as preflight,composed_base_identity
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.export_current_affine_root_problem import root_problem
from scripts.export_joint_affine_cell_problem import run as export_joint
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(reference,parent_carry,parent_proof,carry,output_dir):
    output_dir.mkdir(parents=True,exist_ok=True);known=json.loads(carry.read_text())
    if(known['status']!='verified_composed_root_carry_REQUIRES_compilation'
            or known['parent_proof_sha256']!=hashlib.sha256(parent_proof.read_bytes()).hexdigest()
            or known['parent_carry_sha256']!=hashlib.sha256(parent_carry.read_bytes()).hexdigest()):raise ValueError('source-bound independently proved alternate parent required')
    prepared=preflight(reference,parent_carry,parent_proof,output_dir/'preflight.json');base=prepared['source_base']
    if composed_base_identity(base)!=composed_base_identity(known['parent_base']):raise ValueError('known alternate carry differs from freshly reconstructed actual parent')
    g=promoted_geometry(base);n=base['width']+1
    source=output_dir/'care.json';data=dict(format='cryptoqubo.fresh-alternate-composed-carry-care.v1',inputs=n,
        parent_base=base,input_words=g['words'],carry_bits=[g['carry']>>i&1 for i in range(len(g['words']))],
        source_parent_carry_sha256=known['parent_carry_sha256'],source_parent_proof_sha256=known['parent_proof_sha256'],
        known_carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),public_modular_catalog_mutated=False)
    atomic_json(source,data);A,minor,inverse,C=root_problem(g['words'],n)
    problem=output_dir/'root_problem.npz'
    if problem.exists():raise ValueError('fresh immutable alternate root problem required')
    np.savez_compressed(problem,A=A,C=C,inverse=inverse,minor_rows=np.asarray(minor,dtype=np.int64),
        metadata=np.asarray(json.dumps(dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),control=False))))
    result=export_joint(source,carry,problem,output_dir/'joint_problem.json',output_dir/'joint_problem.npz')
    print(dict(status='fresh_alternate_parent_and_known_carry_exported',seed_cells=result['seed_cells']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','parent-carry','parent-proof','carry','output-dir'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.reference,a.parent_carry,a.parent_proof,a.carry,a.output_dir)
