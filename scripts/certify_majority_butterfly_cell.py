"""Bind the reusable exact compiler tile to the discovered8192 relation cell."""
from pathlib import Path
import argparse
import json
import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.majority_butterfly_cell import CELL_COEFFICIENTS, compile_tile, verify_primitive, compile_rewrite
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, verify_shared_leaf_certificate
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source, output):
    if output.exists():
        raise ValueError('fresh immutable universal primitive receipt required')
    point = json.loads(source.read_bytes())['records'][1]['candidate']
    cell = point['promised_relation_cell']
    if tuple(cell['coefficients']) != CELL_COEFFICIENTS or cell['output_affine_gauge'] != 2:
        raise ValueError('fixed compiler primitive is not the source-bound discovered cell')
    proof = verify_primitive()
    original = json.loads(source.read_bytes())['verified_candidate_parent_portfolio'][0]
    roles = dict(a=2,b=6,c=7,d=8,t=5,u=4,e=14,f=22,p=25,q=26,U=28,V=29)
    direct = compile_rewrite(original, roles)
    if inverse_leaf_fingerprint(direct) != inverse_leaf_fingerprint(point):
        raise ValueError('solver-free structural rule does not reproduce the independently discovered leaf')
    direct['verification'] = verify_shared_leaf_certificate(direct)
    atomic_json(output, dict(status=proof['status'], proof=proof, tile=compile_tile(),
        source_discovery=source.resolve().relative_to(ROOT).as_posix(),
        source_bound_solver_free_reconstruction=direct,
        no_per_modulus_solver_required_for_this_rewrite=True,
        full_linear_inverse_compiler_still_open=True, public_catalog_mutated=False))
    print('UNIVERSAL_BUTTERFLY', proof, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.source, a.output)
