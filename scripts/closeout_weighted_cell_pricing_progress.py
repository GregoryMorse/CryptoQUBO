"""Close finite cell-pricing experiments and the independently proved gauge gain.

Do not turn an optimizer's restricted-bank optimum or a timeout into a bound on
all QUBOs. This report also binds the new authoritative catalog snapshot.
"""
from pathlib import Path
import hashlib
import json
import sys
import xml.etree.ElementTree as ET

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_weighted_carry_capacity import check_capacity

D = ROOT / 'research_results/compact_campaign_20261001'


def read(name):
    return json.loads((D / name).read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exact_capacity(report_name, bank_name):
    saved = read(report_name)
    bank_path = D / bank_name
    if saved['technology_bank_sha256'] != sha(bank_path):
        raise ValueError('capacity bank binding changed')
    with np.load(bank_path, allow_pickle=False) as bank:
        q, costs = bank['quotients'], bank['costs']
        seed = read('round1020/mip.json')['known_seed_indices']
        target = np.bitwise_xor.reduce(q[seed], axis=0)
        actual = check_capacity(q, costs, target, saved['capacity_rows'],
                                saved['capacity_weights'], saved['capacity_denominator'])
    if actual != saved['exact_audit']:
        raise ValueError('exact integer capacity replay changed')
    return dict(report=report_name, bank=bank_name, bank_sha256=sha(bank_path),
                exact_replay=actual,
                conservative_rounding_NOT_exact_LP_optimum=saved.get(
                    'conservative_rounding_NOT_exact_LP_optimum', False),
                proves_known_eight_optimal=False)


def run():
    publication = read('round1030/promotion.json')
    main = ROOT / 'sat_qubo/data/qubo_mod_n_eq_k.json'
    snapshot = D / 'round1030/catalog_after_zero_gauge.json'
    if sha(main) != publication['new_main_sha256'] or sha(snapshot) != sha(main):
        raise ValueError('authoritative catalog and immutable snapshot differ')
    for name, digest in publication['companion_JSON_unchanged'].items():
        if sha(main.parent / name) != digest:
            raise ValueError('companion JSON changed')
    gain = publication['changes'][0]
    if (publication['catalog_entries'] != 119 or publication['unrelated_entries_preserved'] != 118
            or gain['old_score'][2] != 22 or gain['new_score'][2] != 20
            or gain['variables'] != 57 or gain['auxiliaries'] != 0
            or not gain['independent_audit']['full_Boolean_cube_nonnegativity_and_complete_zero_set_inherited_by_bijection']):
        raise ValueError('reviewed exact gauge publication changed')

    mixed = read('round1018/mixedA.json')
    exported = read('round1017/counters.json')
    classification = read('round1019/classification.json')
    bank = classification['technology_cost_bank']
    if (not exported['complete_generated_grammar'] or exported['tested_range_valid_counts'] != 899615
            or mixed['status'] != 'complete_generated_counter_plus_full_root_scalar_scan_no_gain'
            or mixed['queried_target_functions'] != 11578 * 163
            or mixed['hash_hits'] or mixed['false_hash_hits']
            or bank['affine_cost0'] + bank['scalar_cost1'] + bank['counter_cost2'] != 11578):
        raise ValueError('finite mixed/classification coverage changed')
    finite = read('round1020/mip.json')
    if (finite['solver_status'], finite['best_cost'], finite['solver_bound']) != (2, 8, 8.0):
        raise ValueError('initial restricted MIP result changed')
    joins = []
    integer_search = []
    for number in (1020, 1023, 1026):
        joined = read(f'round{number}/three.json')
        if any(not row['complete'] for row in joined['three_cell_join']):
            raise ValueError('three-cell finite scan incomplete')
        joins.append(dict(round=number, trace=joined['three_cell_join'], seconds=joined['seconds'],
                          no_improvement_in_this_bank=True))
        mip = read(f'round{number}/mip.json')
        if number != 1020 and (mip['solver_status'] != 9 or mip['best_cost'] != 8):
            raise ValueError('enriched integer search no longer an eight-only timeout')
        integer_search.append({k: mip[k] for k in ('technology_bank_sha256', 'nonaffine_cells',
            'solver_status', 'solver_bound', 'solver_node_count', 'best_cost', 'seconds')})
        integer_search[-1]['round'] = number
    capacities = [exact_capacity('round1021/capacity.json', 'round1019/cell_costs.npz'),
                  exact_capacity('round1025/capacity.json', 'round1022/enriched_costs.npz')]
    pricing = []
    for number, columns in ((1022, 4096), (1025, 2481)):
        priced = read(f'round{number}/pricing.json')
        if (not priced['pricing_scan_complete'] or priced['scalar_cells_priced'] != 101633224
                or priced['retained_new_one_state_columns'] != columns
                or not priced['all_retained_columns_freshly_whole_care_integer_verified']
                or sha(D / Path(priced['enriched_bank']['path']).relative_to(D.relative_to(ROOT)))
                   != priced['enriched_bank']['sha256']):
            raise ValueError('complete scalar pricing or retained bank binding changed')
        pricing.append(dict(round=number, **{k: priced[k] for k in (
            'scalar_cells_priced', 'scalar_realizations_violating_capacity',
            'retained_new_one_state_columns', 'retained_columns_are_a_bounded_shortlist_NOT_all_violators',
            'denominator', 'maximum_priced_numerator', 'enriched_bank', 'seconds')}))
    control = read('round1027/control.json')
    general = read('round1027/general_scalar.json')
    if (general['solver_status'] != 'UNKNOWN' or not control['control']
            or control['integer_affine_form'] != [0, 1, 1, 1]
            or control['exact_capacity_numerator'] != 3
            or not control['global_nonnegativity_by_integer_adjacent_root_identity']):
        raise ValueError('general scalar control/query result changed')

    resources = []
    failures = []
    for number in range(1016, 1028):
        r = read(f'round{number}/campaign_summary.json')
        aggregate = sum(map(int, r['concurrent_owned_memory_caps'].values()))
        if (r['status'] not in ('complete', 'complete_with_failed_jobs') or r['unstarted_jobs']
                or str(r['limits']['memory.swap.max']) != '0' or aggregate > 134909212672
                or len(r['affinity']) > 64 or 'oom_kill 0' not in r['final_memory_events']):
            raise ValueError('unsafe or unfinished campaign')
        resources.append(dict(round=number, status=r['status'],
            hard_RAM_bytes=int(r['limits']['memory.max']), aggregate_owned_hard_RAM_bytes=aggregate,
            sampled_peak_bytes=r['peak_cgroup_bytes'], CPU_affinity_count=len(r['affinity']),
            minimum_host_available_bytes=r['minimum_system_available_bytes'], swap_limit_bytes=0,
            OOM_kills=0))
        failures.extend(dict(round=number, **j) for j in r['jobs'] if j['returncode'])
    suites = list(ET.parse(D / 'round1031/regression.xml').getroot().iter('testsuite'))
    tests = {k: sum(int(s.attrib.get(k, 0)) for s in suites)
             for k in ('tests', 'failures', 'errors', 'skipped')}
    if tests != dict(tests=76, failures=0, errors=0, skipped=0):
        raise ValueError('focused regression not green')
    archive = D / 'round1031/weighted_pricing_sources.zip'
    if not archive.exists():
        raise ValueError('source snapshot missing')
    report = dict(format='cryptoqubo.weighted-cell-pricing-research-progress.v1', date='2026-10-25',
        goal_status='active', this_goal_turn_classification='progress:one exact literal-coefficient catalog gain;complete finite cell scans and dual-guided enrichment;uniform compiler still open',
        catalog_improvements=1, new_moduli=0, variable_count_improvements=0,
        main_catalog_entries=119, main_catalog_sha256=sha(main),
        authoritative_snapshot='round1030/catalog_after_zero_gauge.json',
        companion_catalogs_unchanged=publication['companion_JSON_unchanged'],
        publication='round1030/promotion.json',
        actual_catalog_gain=dict(modulus=32768, target=1, variables=57, auxiliaries=0,
            old_maxQ=22, new_maxQ=20, NNZ=401, old_L1=1983, new_L1=1984,
            couplers=345, max_degree=34, maxh=0.25, maxJ=5,
            exact_scope='Exact bit-complement conjugation of the existing proved formula;all16384unitpairs freshly replayed,all COPY/offset ports counted.',
            physical_Ising_ranges_and_graph_NOT_improved=True,
            optimal_among_all_complement_gauges_of_this_formula_NOT_all_encodings=True),
        completed_mixed_counter_scalar=dict(report='round1018/mixedA.json',
            range_valid_grammar_checks=899615, exact_quadratic_filter_retained=11578,
            exact_quadratic_filter_rejected=202940, full_root_AND_pairs=359128,
            full_root_Maj_triples=101274096, exact_complement_targets=1887214,
            no_gain_in_this_generated_counter_plus_root_scalar_family=True,
            not_general_QUBO_or_linear_family_impossibility=True),
        conditional_technology_catalog=dict(initial_bank=bank, total_functions_after_two_pricing_rounds=18155,
            additional_verified_one_state_columns=6577, costs_are_feasible_upper_bounds_NOT_global_minima=True,
            research_bank_NOT_public_modular_catalog=True),
        weighted_three_cell_joins=joins, weighted_global_integer_searches=integer_search,
        optimizer_scope='Gurobi reported8optimal on the original11577nonaffine-cell bank ONLY;no independent8lower certificate. Enriched banks timed out at8,bound5,not infeasible or optimal.',
        exact_nonnegative_capacity_certificates=capacities,
        exact_capacity_scope='3881/875 and300363892/100000000 imply integer lowerbounds5and4on their respective stored banks,NOT8or global QUBO bounds. Second recovery is conservative,not exactLPoptimum.',
        complete_full_root_pricing=pricing,
        general_beyond_root_scalar=dict(report='round1027/general_scalar.json',
            target='Any integer-affine S in0..3with capacity score strictly beyond the complete AND/Maj maximum.',
            synthetic_control_passed=True, actual_status='55secondUNKNOWN,not infeasible,no newcell'),
        technical_repair='1024rational recovery unresolved,not a bound;1025adds conservative rounddown and exact Pythoninteger checking of every column.',
        regressions=tests, source_archive='round1031/weighted_pricing_sources.zip', source_archive_sha256=sha(archive),
        resources=resources, failed_jobs=failures,
        maximum_aggregate_owned_hard_RAM_bytes=max(r['aggregate_owned_hard_RAM_bytes'] for r in resources),
        maximum_sampled_peak_bytes=max(r['sampled_peak_bytes'] for r in resources),
        minimum_host_available_bytes=min(r['minimum_host_available_bytes'] for r in resources),
        all_essential_evidence_local=True, all_jobs_terminal=True,
        final_remote_check='No running cryptoqubo-compact units on.78;1026and1027collected(not-found/inactive),campaign summaries terminal. Host available177995440128bytes;external swap211288064bytes;own swap0.',
        server80_not_used=True, uniform_linear_sparse_maxQ2_compiler_proved=False,
        conditional_compiler_theorem='For modulus2^r,if a solver-free balanced lift has V(r+1)=V(r)+2+g(r) and an all-width nonnegative potential with g(r)+Phi(r+1)-Phi(r)<=4,then V(r)<=6r-C. Linear NNZ and bounded assembled Q require separate composition invariants. No such repeatable retirement/potential/coefficient invariant is proved.',
        next_priority='Stop repeating completed counter/scalar/three-cell scans. General affine-count dual pricing beyond AND/Maj remains open;preserve persistent constraints rather than unchanged coldstarts. Seek collective history retirement or alternate-parent relations that repeat,with all COPY/offset costs and coefficient accumulation counted. New32768catalog formula is gauge-transported disjoint certificate,not unchanged native shared composition. Use immutable snapshots,never stale serverDEFAULT. Never.80;only.78/.111with enforced aggregateRAMandCPU<=half,swap0.')
    target = D / 'round1016_1030_progress.json'
    atomic_json(target, report)
    print(dict(report=str(target), catalog_gains=1, maxQ='22->20', tests=76,
               uniform_linear_compiler=False), flush=True)
    return report


if __name__ == '__main__':
    run()
