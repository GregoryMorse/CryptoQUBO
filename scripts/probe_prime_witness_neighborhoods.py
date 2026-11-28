"""Bounded prime witness exchanges with source audits and full-cube replay."""
from pathlib import Path
import argparse
import hashlib
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.antipodal_witness_neighborhood import geometry, run_neighborhood
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json, physical_score
from scripts.verify_affine_streaming_leaf import verify_affine_leaf


def run(catalog, output, modulus, seconds=72, full_half_cube=False):
    if output.exists() or modulus not in (43, 53, 59, 61):
        raise ValueError('fresh reviewed prime neighborhood required')
    began = time.monotonic(); e = load_modular_cache(catalog)[modulus, 1, False]
    source = dict(status='sat', mode='product', modulus=modulus, target=1,
        left_basis=list(e[2]), right_basis=list(e[3]), left_offset=0, right_offset=0,
        auxiliary_bits=0, coefficients=list(e[6]))
    audit = verify_affine_leaf(source); g = geometry(modulus, e[2], e[3], e[6])
    header = dict(format='cryptoqubo.prime-local-witness-exchanges.v1',
        source_catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        source_record=source, source_complete_cube_audit=audit,
        half_cube_orbits=len(g['groups']), source_half_zero_states=len(g['source_half_zero_words']),
        production_catalog_mutated=False)
    def save(result):
        atomic_json(output, dict(header, **result))
    answer = run_neighborhood(g, seconds=seconds, checkpoint=save,
                              load_full_half_cube=full_half_cube)
    candidate = dict(source, coefficients=answer['coefficients'])
    final = verify_affine_leaf(candidate)
    answer.update(candidate=candidate, independent_complete_cube_audit=final,
                  total_seconds=time.monotonic() - began)
    save(answer)
    print(modulus, physical_score(e[6]), answer['physical_score'], answer['retired_source_orbits'],
          answer['total_seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('catalog', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--modulus', type=int, required=True); p.add_argument('--seconds', type=float, default=72)
    p.add_argument('--full-half-cube', action='store_true')
    a = p.parse_args(); run(a.catalog, a.output, a.modulus, a.seconds, a.full_half_cube)
