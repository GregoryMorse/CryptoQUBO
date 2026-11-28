"""Search cheap one-root retirements on current and original early lifts.

Always use raw embedded parent/forms/phase, before output complement gauges.
Affine-dependent output groups are removed first. SAT geometry chooses
ANY merge of>=2 outputs; the strong binary-minor oracle tests count range.
Only verified range exclusions create global parity-mask nogoods.
"""
from pathlib import Path
from threading import Timer
import argparse
import copy
import hashlib
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_retirement_geometry import prepare, affine_dependency, replay
from compiler.integer_count_range import prepare as prepare_range
from compiler.binary_minor_count_range import solve as solve_range
from compiler.affine_count_circuit import literal
from compiler.general_count_dyadic_lift import construct, attach
from compiler.certified_cell_gauge import best_zero_word_gauge
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, verify_shared_leaf_certificate,
    inverse_leaf_fingerprint, shared_leaf_rank, metrics)


def source_cases(modulus=None):
    if modulus == 32768:
        if sha(SHARED_CATALOG) != 'b1b8d173478a97531d3d8b8d79e5290e54cd6874f43a3c4c4469fae9140151a4':
            raise ValueError('reviewed43/Q11 source changed')
        point = next(p for p in json.loads(SHARED_CATALOG.read_bytes())['entries'] if p['modulus'] == modulus)
        verify_shared_leaf_certificate(point)
        proof = point['affine_port_lift']
        return point, [dict(label='current32768seven', parent=proof['parent'], forms=proof['forms'], phase=proof['phase'])]
    if modulus is not None:
        raise ValueError('only the explicitly reviewed32768 source is supported')
    if sha(SHARED_CATALOG) != 'e5f6e5c91350db9b8ab075b49a93d95d3ce62bfaa2c5a1ce44482c2278865f3d':
        raise ValueError('reviewed35/Q6 source changed')
    point = next(p for p in json.loads(SHARED_CATALOG.read_bytes())['entries'] if p['modulus'] == 16384)
    proof = point['affine_port_lift']
    cases = [dict(label='current5', parent=proof['parent'], forms=proof['forms'], phase=proof['phase'])]
    archived = ROOT/'research_results/compact_campaign_20261001/round2020/catalog_before_general_count/qubo_mod_n_eq_k_shared_decoders.json'
    if sha(archived) != '197907a8f71708d65b49a92f5d44e6ac46a58a2101911fdf7f423794ec10bc79':
        raise ValueError('immutable original six-cell source changed')
    old = next(p for p in json.loads(archived.read_bytes())['entries'] if p['modulus'] == 16384)
    oldproof = old['affine_port_lift']
    n = oldproof['parent']['variables']
    forms = []
    for cell in oldproof['cells']:
        form = [0]*(n+1)
        for j, port in enumerate(cell['inputs']):
            port = literal(port, cell['phase'] >> j & 1)
            form[0] += port['constant']
            for i, value in port['terms']:
                form[i+1] += value
        forms.append(form)
    cases.append(dict(label='original6', parent=oldproof['parent'], forms=forms, phase=oldproof['phase']))
    return point, cases


def run(output, seconds=40, modulus=None, lazy_range=False):
    from pysat.solvers import Solver
    if output.exists() or not 10 <= seconds <= 60 or sys.platform == 'win32':
        raise ValueError('fresh bounded Linux count-retirement scout required')
    baseline, cases = source_cases(modulus)
    range_solver = solve_range
    if lazy_range:
        from compiler.lazy_binary_minor_range import solve as range_solver
    report = dict(status='one_root_early_retirement_running', source_catalog_sha256=sha(SHARED_CATALOG),
        records=[], candidate=None, catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    best_rank = shared_leaf_rank(baseline)
    for case in cases:
        start = time.monotonic()
        parent = copy.deepcopy(case['parent'])
        parent['verification'] = verify_shared_leaf_certificate(parent)
        zeros = np.asarray(parent['verification']['all_zero_words'], dtype=np.uint64)
        n = parent['variables']
        B = ((zeros[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
        range_problem = prepare_range(B)
        if range_problem['denominator'] != 1:
            raise ValueError('reviewed early parent must have unimodular count chart')
        forms, phase = copy.deepcopy(case['forms']), list(case['phase'])
        row = dict(label=case['label'], parent_fingerprint=inverse_leaf_fingerprint(parent),
            complete_parent_rows=len(B), initial_counts=len(forms), passes=[], merges=0)
        deadline = time.monotonic()+seconds
        for stage in range(7):
            if not forms or time.monotonic() >= deadline:
                break
            g = prepare(B, forms)
            stage_record = dict(stage=stage, input_forms=copy.deepcopy(forms), input_phase=phase[:],
                                counts=len(forms), geometry_seeds=[], certified_range_cuts=[], unresolved_seed_blocks=0)
            selected = affine_dependency(g)
            replacement = None
            if selected is not None:
                stage_record['decision'] = 'exact_affine_output_dependency_retired_without_new_bit'
            elif len(forms) < 2:
                stage_record['decision'] = 'one_nonaffine_count_remains'
                row['passes'].append(stage_record)
                break
            else:
                clauses, variables = geometry_master(g['quadratic'], g['old'], n)
                stage_record.update(CNF_variables=variables, CNF_clauses=len(clauses))
                selected = None
                with Solver(name='g4', bootstrap_with=clauses, with_proof=True) as solver:
                    active_clauses = list(clauses)
                    for attempt in range(32):
                        left = deadline-time.monotonic()
                        if left < .1:
                            break
                        timer = Timer(min(3, left), solver.interrupt)
                        timer.start()
                        try:
                            answer = solver.solve_limited(expect_interrupt=True)
                        finally:
                            timer.cancel()
                            solver.clear_interrupt()
                        if answer is None:
                            stage_record['decision'] = 'geometry_time_budget_NOT_infeasibility'
                            continue
                        if answer is False:
                            lines = explicit_empty_step(solver.get_proof())
                            checked = replay_rup(active_clauses, lines, variables)
                            path = output.with_name(output.stem+'.'+case['label']+'.stage'+str(stage)+'.drup')
                            path.write_text('\n'.join(lines)+'\n')
                            stage_record.update(decision=('exact_THIS_one_count_retirement_excluded' if not stage_record['unresolved_seed_blocks']
                                else 'blocked_seed_scout_exhausted_NOT_infeasibility'), independent_RUP=checked,
                                proof_file=path.name, proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                                scope='This raw parent and this fixed count-output set; not general QUBOs, other parents or multi-output replacements.')
                            break
                        model = {abs(v): int(v > 0) for v in solver.get_model()}
                        mask = tuple(model[i+1] for i in range(n))
                        choice = [j for j in range(len(forms)) if model[n+1+j]]
                        target = 0
                        for i in range(n):
                            for j in range(i+1, n):
                                if mask[i] and mask[j]:
                                    # Independent full-care geometric replay
                                    target ^= int.from_bytes(np.packbits((B[:, i]&B[:, j]).astype(np.uint8), bitorder='little').tobytes(), 'little')
                        old_parity = sum(g['values'][j]//2 for j in choice) % 2
                        column = int.from_bytes(np.packbits(old_parity.astype(np.uint8), bitorder='little').tobytes(), 'little')
                        if len(choice) < 2 or g['affine'].reduce(target ^ column)[0]:
                            raise ValueError('SAT count merge lost complete quadratic geometry')
                        result = range_solver(range_problem, mask, seconds=max(.2, min(4, deadline-time.monotonic())))
                        lines = result.pop('proof_lines', None)
                        seed = dict(mask=list(mask), selected=choice, range=result)
                        stage_record['geometry_seeds'].append(seed)
                        if result['form'] is not None:
                            selected, replacement = choice, result['form']
                            stage_record['decision'] = 'exact_new_count_merge_found'
                            break
                        if result['status'] == 'exact_THIS_parity_count_range_excluded':
                            path = output.with_name(output.stem+'.'+case['label']+'.stage'+str(stage)+'.mask'+str(attempt)+'.drup')
                            path.write_text('\n'.join(lines)+'\n')
                            seed.update(proof_file=path.name, proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
                            stage_record['certified_range_cuts'].append(list(mask))
                            block = [-i-1 if value else i+1 for i, value in enumerate(mask)]
                        else:
                            stage_record['unresolved_seed_blocks'] += 1
                            block = [-i-1 if value else i+1 for i, value in enumerate(mask)]
                            block += [-n-1-j if j in choice else n+1+j for j in range(len(forms))]
                        solver.add_clause(block)
                        active_clauses.append(block)
            row['passes'].append(stage_record)
            if selected is None:
                break
            delta = replay(g, selected, replacement)
            phase = [a ^ b for a, b in zip(phase, delta)]
            forms = [f for j, f in enumerate(forms) if j not in selected]
            if replacement is not None:
                forms.append(replacement)
            row['merges'] += 1
            print('COUNT_RETIREMENT', case['label'], selected, 'remaining', len(forms), flush=True)
        if row['merges']:
            if forms:
                point = attach(parent, construct(parent, forms, phase))
            else:
                from compiler.affine_port_dyadic_lift import construct as construct_empty
                from compiler.affine_port_lift_certificate import attach as attach_empty
                point = attach_empty(parent, construct_empty(parent, [], phase))
            point['verification'] = verify_shared_leaf_certificate(point)
            point['metrics'] = metrics(point)
            point, gauge = best_zero_word_gauge(point)
            row.update(candidate=point, gauge=gauge)
            if shared_leaf_rank(point) < best_rank:
                report['candidate'] = point
                best_rank = shared_leaf_rank(point)
        row.update(final_counts=len(forms), seconds=time.monotonic()-start)
        report['records'].append(row)
        atomic_json(output, report)
    report['status'] = 'finite_early_one_root_count_retirement_finished'
    atomic_json(output, report)
    print('EARLY_COUNT_RETIREMENT_DONE', None if report['candidate'] is None else
          (report['candidate']['variables'], report['candidate']['metrics']), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=40)
    p.add_argument('--modulus', type=int)
    p.add_argument('--lazy-range', action='store_true')
    a = p.parse_args()
    run(a.output, a.seconds, a.modulus, a.lazy_range)
