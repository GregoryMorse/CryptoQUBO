"""Joint relation/orientation selection at exact minimum physical count width."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_bank_coefficient_selection import prepare, solve
from compiler.general_count_dyadic_lift import construct, attach
from scripts.current_cell_source import load, EXPECTED
from scripts.probe_multioutput_count_top import source
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)


def run(output):
    import gurobipy as gp
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-pinned relation-selection experiment required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 9
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all nine arithmetic/exhaustive/MIP controls required')
    started = time.monotonic()
    report = dict(status='minimum_count_coefficient_selection_running', source_catalog_sha256=EXPECTED,
        cases=[], useful_candidates=[], catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Full supplied count bank,all orientations,exact minimum count width,thenassembledQ,NNZ,L1. '
              'No arbitrary native QUBO coefficients,implicitstates,or fixed coefficientcap. '
              'A proved optimum is finite-bank-specific,not globalQUBO optimality.')
    atomic_json(output, report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for tag in ('embedded32768', 'raw16384', 'primary32768'):
            if tag == 'embedded32768':
                state = load(32768)
                current, parent, B, target = state['leaf'], state['parent'], state['B'], state['carry']
                forms = [list(f['form']) for f in state['fields']]
            else:
                current, parent, B, target, forms = source(16384 if tag == 'raw16384' else 32768)
                if tag == 'primary32768':
                    data = json.loads((ROOT/'research_results/compact_campaign_20261001/round2234/audit.json').read_bytes())
                    if data['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
                        raise ValueError('primary count-bank source changed')
                    forms = data['prefix_forms']
            problem = prepare(B, target, forms, parent['coefficients'])
            case = dict(tag=tag, parent_fingerprint=inverse_leaf_fingerprint(parent),
                incumbent_fingerprint=inverse_leaf_fingerprint(current), incumbent_variables=current['variables'],
                incumbent_metrics=metrics(current), count_bank_forms=len(forms))
            if problem['status'] == 'target_outside_supplied_count_span':
                case['result'] = problem
            else:
                result = solve(problem, env, seconds=70)
                case['result'] = result
                spec = result['point']
                child = attach(parent, construct(parent, spec['forms'], spec['phase']))
                if {k: metrics(child)[k] for k in ('maxQ', 'nnz', 'L1')} != spec['metrics']:
                    raise ValueError('selection coefficients differ from portable positive-root construction')
                # Proof is replayed even for a non-improving candidate; this is
                # an arithmetic certificate, not just a coefficient objective.
                child['verification'] = verify_shared_leaf_certificate(child)
                case.update(candidate_fingerprint=inverse_leaf_fingerprint(child),
                    candidate_variables=child['variables'], candidate_metrics=metrics(child),
                    portable_full_proof_verified=True)
                path = output.parent/f'{tag}_candidate.json'
                atomic_json(path, child)
                if shared_leaf_rank(child) < shared_leaf_rank(current):
                    case['useful_candidate'] = True
                    report['useful_candidates'].append(dict(tag=tag, path=str(path.relative_to(ROOT)),
                        fingerprint=inverse_leaf_fingerprint(child), variables=child['variables'], metrics=metrics(child)))
            report['cases'].append(case)
            atomic_json(output, report)
            if report['useful_candidates']:
                break
    report.update(status=('VERIFIED_useful_count_selection_NEEDS_independent_admission' if report['useful_candidates'] else
                          'finite_count_selection_NO_useful_gain'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('COUNT_SELECTION', report['status'], 'useful', report['useful_candidates'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())
