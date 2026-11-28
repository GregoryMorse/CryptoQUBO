"""Record completed experiments, the admitted gain, and the next source-frame obligations."""
from pathlib import Path
import argparse
import json
import sys
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def tests(path):
    suites = list(ET.parse(path).getroot().iter('testsuite'))
    return {k:sum(int(s.get(k, 0)) for s in suites) for k in ('tests', 'failures', 'errors', 'skipped')}


def run(output):
    base = ROOT/'research_results/compact_campaign_20261001'
    read = lambda r, name: json.loads((base/f'round{r}'/name).read_bytes())
    publication = read(2328, 'publication.json')
    admission = read(2328, 'admission.json')
    if publication['status'] != 'verified42_variable_gain_published':
        raise ValueError('complete independent admission and publication required')
    shared = ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json'
    if sha(shared) != publication['JSON_sha256'] or sha(shared.with_suffix('.txt')) != publication['TXT_sha256']:
        raise ValueError('published material differs from its receipt')
    previous = read(2310, 'turn_progress.json')
    current = {n:sha(shared.with_name(n)) for n in previous['protected_catalog_hashes']}
    for n, digest in previous['protected_catalog_hashes'].items():
        if n not in (shared.name, shared.with_suffix('.txt').name) and current[n] != digest:
            raise ValueError('an unrelated catalog changed')
    rounds = {}
    for r in (2312, 2314, 2316, 2318, 2320, 2322, 2324, 2326, 2328, 2330):
        folder = base/f'round{r}'
        c = read(r, 'campaign_summary.json')
        expected = 'complete_with_failed_jobs' if r in (2312, 2326) else 'complete'
        if c['status'] != expected:
            raise ValueError(f'round{r} is not terminal in its documented state')
        if (int(c['limits']['memory.max']) != 5368709120 or str(c['limits']['memory.swap.max']) != '0'
                or c['affinity'] != [126, 127] or 'oom_kill 0' not in c['final_memory_events']):
            raise ValueError('campaign resource evidence does not match its bounded envelope')
        rounds[str(r)] = dict(status=c['status'], jobs=c['jobs'],
            source_snapshot_sha256=sha(folder/'source_snapshot.tar'),
            tests={p.name:tests(p) for p in folder.glob('*.xml')},
            peak_cgroup_bytes=c['peak_cgroup_bytes'], minimum_host_available_bytes=c['minimum_system_available_bytes'],
            memory_max_bytes=c['limits']['memory.max'], swap_max_bytes=c['limits']['memory.swap.max'],
            actual_CPU_affinity=c['affinity'], final_memory_events=c['final_memory_events'])
    symbolic = read(2324, 'benders.json')
    frontier = symbolic['frontier']
    focused = read(2322, 'targeted.json')
    pooled = read(2320, 'pooled.json')
    progress = dict(date='2026-11-05', goal_remains_active=True,
        previous_goal_turn_classification=previous['this_goal_turn_classification'],
        this_goal_turn_classification='progress: independently verified and PUBLISHED one-variable compactness gain at32768; persistent symbolic range model now finds usable previously unknown count cells. NO all-width recurrence.',
        new_moduli=0, improved_primary_catalog_entries=1, physical_variable_reduction=1,
        protected_catalog_hashes=current,
        verified_frontier=[dict(modulus=16384, variables=35, auxiliary_bits=0, maxQ=6, nnz=160),
                           dict(modulus=32768, variables=42, auxiliary_bits=0, **admission['metrics'])],
        previous43_Q7_preserved_as_coefficient_frontier=True,
        tradeoff='One fewer variable; maxQ8instead7,NNZ289instead265,edges252instead226. Not an across-the-board hardware improvement.',
        scope='Overlapping affine shared decoders,NOTdisjointlegacyL/R. Counts exclude binary/range/COPY/embedding interfaces. Modulusbits areNOTfactorizationbits.',
        independent_admission=admission, publication=publication,
        scientific_findings=dict(
            old_geometry_count_classes=dict(original_forms=103, classes=28,
                feasibility_only=True, all_coefficient_variants_restored_for_polish=True),
            incremental_geometry=dict(seconds=read(2316, 'incremental.json')['frontier']['seconds'],
                geometry_candidates=63, result='no full integer triple in first short range budget'),
            direct_range_repricing=dict(additional_exact_integer_forms=12,
                result='No complete saved triple. Pooled rank exceeds old18 guard; exact weight4+4 meet-in-middle added.'),
            pooled_selection=dict(rank=pooled['rank'], minimum_count_states=pooled['minimum_count_states'],
                                  method=pooled['minimum_count_method'], no_gain=True),
            focused_third_mask=dict(mask=90517852,
                status=focused['attempts'][-1]['result']['status'],
                independent_RUP=focused['attempts'][-1]['result'].get('independent_RUP')),
            symbolic_range=dict(actual_known_count_control_seconds=[c['result']['seconds'] for c in symbolic['controls']],
                frontier_seconds=frontier['seconds'], range_masks_tested=frontier['range_masks_tested'],
                new_count_states=6, previous_count_states=7,
                native_range_cores=frontier['reusable_range_core_blocks'],
                independently_verified_actual_range_cores=frontier['independently_verified_range_core_blocks'],
                actual_core_widths=[35],
                actual_cores_did_NOT_prune_multiple_masks=True,
                honest_acceleration='Persistent symbolic RANGE ROWS and learned clauses,not empirically smaller assumption cores. Small-cube cores are independently certified; actual35-bit core proof replay hit size guard.',
                positive_validity_does_NOT_depend_on_certifying_search_negatives=True)),
        operational_failures=dict(round2312='missing controller pack import fixed in2314; no frontier result from failed run',
            round2326='admission completed arithmetic/stagedAPI but failed final ledger read because that LOCAL-only dependency was absent onserver; uploaded ledger and completed fresh2328 replay'),
        actual_published_API=read(2330, 'published_api.json'),
        compiler_regression=tests(base/'round2330/full_regression.xml'), rounds=rounds,
        no_uniform_linear_recurrence_proved=True, no_global_QUBO_minimum_proved=True,
        no_new_maxQ2_entry_claimed=True, no_QPU_performance_or_factoring_record_claim=True)
    atomic_json(output, progress)
    atomic_json(output.parent/'next_hypotheses.json', dict(
        first='42/Q8/NNZ289is now admitted.43/Q7kept. All services terminal and all receipts local. Do NOT rerun the prior failed saved triples.',
        source_migration_REQUIRED='scripts/current_cell_source.EXPECTED remains the OLD d9d876... hash and old43-leaf count-bank bindings. Do NOT blindly replace hashes or relax source gates. New42leaf uses the SAME actual35parent(383293f1...),so rebuild state explicitly from admitted42affine_port_lift parent/forms, old103 parent-verified counts plus the3new full-range forms, and existing parent-bound Boolean readouts.',
        next_target='41variables at32768means <=5 count outputs on the same35parent,plusorbit. Now use the106-form bank: one NEW+<=4retained, twoNEW+<=3, then threeNEW+<=2. The old one/two-new exclusions applied to the103bank,NOTthe enriched106bank. Calibrate first and stop on any positive for independent admission.',
        efficient_backend='Persistent symbolic range oracle is productive: three actual teacher counts recover in0.26/0.08/0.014sec, then full positive in41.6sec. Preserve one range model across queries. Full35-literal actual cores do NOT yet provide family-level cuts; their independent RUP replay was too large.',
        next_core_improvement='Try bounded deletion-based minimization of each native range-assumption core in the persistent range solver. ONLY an UNSAT query with a removed assumption justifies shrinking; SAT of the partial encoded row model does NOT prove full-care range feasibility. A smaller core can both prune whole families and make fresh RUP replay affordable. This is NOT yet implemented or measured on actual35-bit cores.',
        continue_count_bank_learning='Retain individually verified new count forms even when siblings fail. Exact bounded_syndrome_cover removes the rank18 BFS bottleneck up to64generators and <=8outputs. Restore coefficient variants before Q/NNZ/L1 polish; compare ungauged and gauged energies.',
        alternative='Parent chart/lookahead remains open. Do not transfer actual35 negative statements to primary35/36 alternatives. A better parent could improve both width and coefficients.',
        scaling='General count constructor currently guards parent<=40,m<=16384,care<=8192. New parent42at32768 for a65536leaf needs deliberate streaming and proof-limit engineering; NEVER just delete resource/verification guards.',
        safety='Only.78/.111;NEVER.80.5GiBhard4GiBchildswap0and2CPUaffinity were enforced. No all-width O(r)compiler or hardware success claim.'))
    print('GAIN_LEDGER', publication['candidate_fingerprint'], admission['metrics'])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())
