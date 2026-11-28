"""Replay archived RUP exclusions on REBUILT current count geometries."""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_retirement_geometry import prepare, same_parity_affine_phase
from scripts.current_cell_source import load, EXPECTED
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.certify_affine_root_enumeration import replay_rup
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def run(modulus, output):
    if output.exists():
        raise ValueError('fresh current-source proof-transfer receipt required')
    started = time.monotonic(); state = load(modulus)
    folder, filename = (('round2032', 'retirements.json') if modulus == 16384
                        else ('round2052', 'retirement.json'))
    source = ROOT/'research_results/compact_campaign_20261001'/folder/filename
    saved = json.loads(source.read_bytes()); row = saved['records'][0]; stage = row['passes'][0]
    if (row['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent'])
            or stage['decision'] != 'exact_THIS_one_count_retirement_excluded'
            or stage['unresolved_seed_blocks'] or stage['certified_range_cuts']):
        raise ValueError('a matching unchanged raw-parent PURE geometry proof is required')
    current = state['payload']['forms']; archived = stage['input_forms']
    if len(current) != len(archived):
        raise ValueError('old-state count changed')
    phases = []
    for a, b in zip(archived, current):
        phase = same_parity_affine_phase(a, b); phases.append(phase)
        old_values = state['A'] @ np.asarray(a, dtype=np.int64)
        new_values = state['A'] @ np.asarray(b, dtype=np.int64)
        if np.any(((old_values//2) ^ (new_values//2) ^ (state['A'] @ np.asarray(phase))) & 1):
            raise ValueError('all-care affine count-bit transfer failed')
    old_geometry = prepare(state['B'], archived); current_geometry = prepare(state['B'], current)
    if (old_geometry['quadratic'] != current_geometry['quadratic']
            or old_geometry['old'] != current_geometry['old']):
        raise ValueError('polishing changed the supposedly identical geometry model')
    clauses, variables = geometry_master(current_geometry['quadratic'], current_geometry['old'], state['n'])
    if len(clauses) != stage['CNF_clauses'] or variables != stage['CNF_variables']:
        raise ValueError('rebuilt current source CNF dimensions differ from archived proof source')
    proof = source.parent/stage['proof_file']
    if sha(proof) != stage['proof_sha256'] or proof.stat().st_size > 16000000:
        raise ValueError('archived proof content changed or exceeds replay RAM guard')
    independent = replay_rup(clauses, proof.read_text().splitlines(), variables)
    report = dict(status='exact_current_count_retirement_geometry_RUP_replayed', modulus=modulus,
        source_catalog_sha256=EXPECTED, source_fingerprint=inverse_leaf_fingerprint(state['leaf']),
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), complete_parent_rows=len(state['B']),
        count_states=len(current), archived_source_sha256=sha(source), proof_sha256=sha(proof),
        CNF_variables=variables, CNF_clauses=len(clauses), independent_RUP=independent,
        exact_per_count_affine_transfer_phases=phases,
        literal_polished_forms_are_different=archived != current,
        rebuilt_geometries_match_exactly=True, no_new_SAT_solve_used=True,
        scope='THIS raw parent and fixed current count-state set:noONE parent-only bit1 integer-affine count '
              'replaces2+old outputs modulo free physical-affine phase. NOT general QUBOs,other parents,or multi-output circuits.',
        catalog_mutated=False, seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('CURRENT_GEOMETRY_RUP', modulus, independent['empty_clause_verified'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus', type=int, choices=(16384, 32768), required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.modulus, a.output.resolve())
