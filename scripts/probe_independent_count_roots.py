"""Broaden carry replacement to multiple independent adjacent-integer roots.

Each fresh output y gets its own P(S-2y),0<=S<=3 on the full parent
care. SAT chooses the odd-coefficient cliques jointly, modulo every affine
GF2 gauge. Exact minor values in0..3 then determine integer count forms.
No arbitrary coefficient cap or fixed output truth table is imposed.
"""
from itertools import combinations
from pathlib import Path
from threading import Timer
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.probe_lazy_count_band import count_columns
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
from compiler.integer_count_range import prepare, fit


def run(output, outputs=2, seconds=60):
    if output.exists() or outputs not in (1, 2, 3, 4) or not 10 <= seconds <= 120:
        raise ValueError('fresh bounded independent-count-root scout required')
    started = time.monotonic()
    source = ROOT/'research_results/compact_campaign_20261001/round1964/compact.json'
    if sha(source) != 'ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
        raise ValueError('reviewed carry source changed')
    child = json.loads(source.read_bytes())['records'][1]['candidate']
    parent = child['affine_port_lift']['parent']
    words = np.asarray(verify_shared_leaf_certificate(parent)['all_zero_words'], dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    count = count_columns(child['affine_port_lift']['cells'], B)
    columns = [bit_column(B[:, i]) for i in range(n)]
    affine = BinarySpan(((1 << len(B))-1, *columns))
    quadratic = [affine.reduce(columns[i] & columns[j])[0] for i, j in combinations(range(n), 2)]
    old = [affine.reduce(bit_column(v))[0] for v in count]
    space = BinarySpan(quadratic)
    pivots = sorted(space.basis)
    def compact(v):
        return sum((v >> p & 1) << i for i, p in enumerate(pivots))
    if any(space.reduce(v)[0] for v in old):
        raise ValueError('old carry not quadratic on complete care')
    if len(BinarySpan(tuple(compact(v[0]) for v in space.basis.values())).basis) != len(pivots):
        raise ValueError('quadratic quotient projection not injective')
    clauses, variables = geometry_master([compact(v) for v in quadratic], [compact(v) for v in old], n, outputs=outputs)
    problem = prepare(B)
    report = dict(status='independent_count_roots_running', source_sha256=sha(source), outputs=outputs,
        full_care_rows=len(B), parent_variables=n, quotient_dimension=len(pivots),
        exact_minor_denominator=problem['denominator'], exact_minor_rows=problem['minor_rows'],
        CNF_variables=variables, CNF_clauses=len(clauses), seeds=[], winner=None,
        arbitrary_coefficient_cap_used=False, catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    import gurobipy as gp
    from pysat.solvers import Solver
    search_start = time.monotonic()
    memo = {}
    with gp.Env(empty=True) as env, Solver(name='g4', bootstrap_with=clauses, with_proof=True) as solver:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        for iteration in range(24):
            left = seconds-(time.monotonic()-search_start)
            if left < .1:
                break
            timer = Timer(min(5, left), solver.interrupt)
            timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
                solver.clear_interrupt()
            if answer is False:
                if not report['seeds']:
                    lines = explicit_empty_step(solver.get_proof())
                    checked = replay_rup(clauses, lines, variables)
                    proof_path = output.with_suffix('.drup')
                    proof_path.write_text('\n'.join(lines)+'\n')
                    report['initial_geometry_exact_exclusion'] = dict(independent_RUP=checked,
                        proof_sha256=hashlib.sha256(proof_path.read_bytes()).hexdigest(),
                        scope=f'On THIS fixed36-port parent, no XOR of{outputs} unrestricted count cliques equals ANY sum of{outputs+1}..7 of the current7 states modulo affine GF2 functions. NOT general QUBO/other-parent infeasibility.')
                else:
                    report['geometry_exhausted_after_unresolved_seed_blocks_NOT_global_infeasibility'] = True
                break
            if answer is None:
                report.setdefault('SAT_observation_timeouts', 0)
                report['SAT_observation_timeouts'] += 1
                continue
            model = {abs(v): int(v > 0) for v in solver.get_model()}
            masks = [tuple(model[out*n+i+1] for i in range(n)) for out in range(outputs)]
            selected = [i for i in range(7) if model[outputs*n+1+i]]
            check = 0
            for mask in masks:
                S = B@np.asarray(mask, dtype=np.int64)
                check ^= bit_column((S*(S-1)//2) % 2)
            actual = bit_column(sum(count[i] for i in selected) % 2)
            if len(selected) <= outputs or affine.reduce(check ^ actual)[0]:
                raise ValueError('joint independent cliques failed complete quotient replay')
            seed = dict(selected=selected, parity_masks=[list(v) for v in masks], fits=[])
            forms = []
            for mask in masks:
                if mask not in memo:
                    left = seconds-(time.monotonic()-search_start)
                    if left < .1:
                        break
                    memo[mask] = fit(problem, mask, env, seconds=min(2, left))
                result = memo[mask]
                seed['fits'].append(result)
                if result['form'] is None:
                    break
                forms.append(result['form'])
            report['seeds'].append(seed)
            if len(forms) == outputs:
                parity = np.zeros(len(B), dtype=np.int64)
                for form in forms:
                    parity ^= (problem['A']@np.asarray(form, dtype=np.int64))//2
                difference = bit_column(parity ^ (sum(count[i] for i in selected) % 2))
                remainder, phase = affine.reduce(difference)
                if remainder:
                    raise ValueError('integer count forms lost exact old carry identity')
                report['winner'] = dict(selected=selected, integer_forms=forms,
                    affine_phase=[phase >> i & 1 for i in range(n+1)],
                    predicted_variables=n+7-len(selected)+outputs+1,
                    complete_parent_arithmetic_rows_replayed=True,
                    requires_typed_whole_leaf_compilation=True)
                break
            # This is only a finite scout. A timed-out range mask is not
            # declared impossible, and blocked seeds cannot justify UNSAT.
            block = [-out*n-i-1 if a else out*n+i+1 for out, mask in enumerate(masks) for i, a in enumerate(mask)]
            block += [-outputs*n-1-i if i in selected else outputs*n+1+i for i in range(7)]
            solver.add_clause(block)
            atomic_json(output, report)
    report.update(status='finite_independent_count_roots_finished', seconds=time.monotonic()-started,
                  search_seconds=time.monotonic()-search_start, range_masks_tested=len(memo))
    atomic_json(output, report)
    print('INDEPENDENT_COUNT_ROOTS', report['winner'], 'seeds', len(report['seeds']), 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--outputs', type=int, default=2)
    p.add_argument('--seconds', type=float, default=60)
    args = p.parse_args()
    run(args.output, args.outputs, args.seconds)
