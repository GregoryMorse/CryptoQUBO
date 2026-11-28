"""Independent unit-propagation proofs of initial one-count geometry UNSAT."""
from pathlib import Path
import argparse
import json
import sys
import time
from threading import Timer
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.one_new_count_geometry import geometry
from scripts.current_cell_source import load, EXPECTED
from scripts.certify_affine_root_enumeration import replay_rup, explicit_empty_step
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(source, output):
    from pysat.solvers import Solver
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound initial geometry proof required')
    saved = json.loads(source.read_bytes())
    state = load(32768)
    if saved['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent']):
        raise ValueError('geometry source uses a different actual parent')
    report = dict(status='one_count_initial_geometry_proofs_running', source_sha256=sha(source),
        parent_fingerprint=saved['parent_fingerprint'], cases=[], catalog_mutated=False,
        uniform_linear_compiler_proved=False,
        scope='Oneunrestrictedparitycountclique plusKcounts fromTHIS103bank,ANYoldaffinephase. '
              'Evenignoresintegerheightconstraints:negativeappliestothisrestrictedparallelrootarchitecture,NOTallQUBOs.')
    atomic_json(output, report)
    for record in saved['frontier']:
        if record['status'] != 'initial_geometry_native_UNSAT_NEEDS_independent_proof' or record['attempts']:
            raise ValueError('only UNMODIFIED initial geometry may be certified,never heuristic range-blocked masks')
        k = record['retained_old_counts']
        g = geometry(state['B'], state['carry'], [list(f['form']) for f in state['fields']], k)
        c = g['cnf']
        row = dict(retained=k, status='initial_geometry_proof_unresolved_NOT_exclusion')
        started = time.monotonic()
        with Solver(name='g4', bootstrap_with=c.clauses, with_proof=True) as solver:
            timer = Timer(35, solver.interrupt)
            timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
            if answer is False:
                lines = explicit_empty_step(solver.get_proof())
                if len(lines) > 1000000:
                    raise ValueError('finite geometry proof line guard reached')
                path = output.parent/f'one_count_retained{k}.drup'
                path.write_text('\n'.join(lines)+'\n', encoding='utf-8')
                row.update(status='initial_one_count_geometry_independently_RUP_verified',
                    proof_sha256=sha(path), independent_RUP=replay_rup(c.clauses, lines, c.top))
            elif answer is True:
                row['status'] = 'geometry_SAT_native_negative_not_reproduced'
        row['seconds'] = time.monotonic()-started
        report['cases'].append(row)
        atomic_json(output, report)
    report['status'] = ('ALL_initial_one_count_geometries_independently_verified'
        if all(c['status'] == 'initial_one_count_geometry_independently_RUP_verified' for c in report['cases'])
        else 'initial_one_count_geometry_replay_INCOMPLETE')
    atomic_json(output, report)
    print('ONE_COUNT_GEOMETRY_PROOFS', report['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    run(a.source.resolve(), a.output.resolve())
