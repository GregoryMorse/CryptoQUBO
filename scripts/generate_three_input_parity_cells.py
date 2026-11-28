"""Generate the compact16-coset maxQ2 parity-cell catalog,not modular leaves."""
from pathlib import Path
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.three_input_parity_cells import compile_truth, templates, verify
from scripts.polish_streaming_fixed_leaf import atomic_json


def payload():
    for truth in range(256):
        verify(compile_truth(truth))
    entries = templates()
    return dict(format='cryptoqubo.three-input-parity-technology-catalog.v1',
        coefficient_convention='constant+linear+pairwise terms;linear,pairs,offset-last vector',
        scope='ALL256three-input Boolean functions,represented by16affine XOR cosets. '
              'At mosttwo physical technology states andmax|Q|<=2 INCLUDING constant. '
              'The output is an affine parity readout,NOT a free materialized ordinary circuit output.',
        state_minimality_proved=False, coefficient_optimality_proved=False,
        uniform_multiplication_compiler_proved=False,
        complete_cube_verification=dict(input_functions=256, input_words_per_function=8,
            unique_output_graph=True, every_physical_assignment_energy_checked=True), entries=entries)


def summary(data):
    lines = ['# Three-input Boolean PARITY-READOUT technology cells;generated,do not edit.',
             '# 16affine cosets cover256functions. XOR is readout,not a free ordinary output wire.',
             '# Every cell cube verified;state counts are constructive upper bounds,not global optima.']
    for e in data['entries']:
        lines.append(f"q={e['quadratic_anf_mask']} cubic={e['cubic_anf_bit']} truth={e['truth_byte']} "
            f"states={e['physical_state_cost']} vars={e['variables']} max|Q|={e['maxQ']} nnz={e['nnz']} "
            f"decoder_const={e['decoder_constant']} decoder_inputs={e['decoder_input_mask']} "
            f"decoder_states={tuple(e['decoder_output_mask'])} Q={tuple(e['coefficients'])}")
    return '\n'.join(lines)+'\n'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check', action='store_true')
    a = p.parse_args()
    data = payload()
    path = ROOT/'sat_qubo/data/qubo_three_input_parity_cells.json'
    txt = path.with_suffix('.txt')
    if a.check:
        if json.loads(path.read_bytes()) != data or txt.read_text(encoding='utf-8') != summary(data):
            raise ValueError('generated three-input technology catalog is stale')
    else:
        if path.exists() and json.loads(path.read_bytes()).get('format') != data['format']:
            raise ValueError('refuse to overwrite an unrelated catalog')
        atomic_json(path, data)
        txt.write_text(summary(data), encoding='utf-8')
    print('THREE_INPUT_PARITY_CATALOG16cosets256functions,states<=2,maxQ<=2;verified', flush=True)


if __name__ == '__main__':
    main()
