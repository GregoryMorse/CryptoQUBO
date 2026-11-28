"""Evidence ledger for the new-primitive and native quadratic compiler push."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tests(path):
    suites = list(ET.parse(path).getroot().iter('testsuite'))
    return {k: sum(int(s.get(k, 0)) for s in suites) for k in ('tests', 'failures', 'errors', 'skipped')}


def run(output):
    base = ROOT/'research_results/compact_campaign_20261001'
    read = lambda r, name: json.loads((base/f'round{r}'/name).read_bytes())
    previous = read(2288, 'turn_progress.json')
    protected = previous['protected_catalog_hashes']
    current = {n: sha(ROOT/'sat_qubo/data'/n) for n in protected}
    if protected != current:
        raise ValueError('catalog changed:admit and describe the gain before recording this no-gain ledger')
    rounds = {}
    for r in range(2290, 2312, 2):
        folder = base/f'round{r}'
        c = read(r, 'campaign_summary.json')
        if c['status'] != ('complete_with_failed_jobs' if r == 2306 else 'complete'):
            raise ValueError('campaign not terminal in its documented expected state')
        rounds[str(r)] = dict(terminal_status=c['status'], executed_source_snapshot_sha256=sha(folder/'source_snapshot.tar'),
            tests={p.name: tests(p) for p in folder.glob('*.xml')}, jobs=c['jobs'],
            peak_cgroup_bytes=c['peak_cgroup_bytes'], minimum_available_host_bytes=c['minimum_system_available_bytes'],
            enforced_RAM_max_bytes=c['limits']['memory.max'], enforced_swap_max_bytes=c['limits']['memory.swap.max'],
            actual_affinity=c['affinity'], concurrent_owned_caps=c['concurrent_owned_memory_caps'],
            final_memory_events=c['final_memory_events'])
        if (int(c['limits']['memory.max']) != 5368709120 or str(c['limits']['memory.swap.max']) != '0'
                or c['affinity'] != [126, 127] or 'oom_kill 0' not in c['final_memory_events']):
            raise ValueError('resource evidence does not match the strict experiment budget')
    signature = read(2294, 'signature.json')
    proofs = read(2296, 'one_count_proofs.json')
    pair = read(2296, 'pair.json')
    image = read(2298, 'image.json')
    direct = read(2304, 'global_two.json')
    portfolio = read(2308, 'portfolio.json')
    split = read(2310, 'split.json')
    if any(p.get('useful_candidate') for p in (signature, pair, direct, portfolio, split)):
        raise ValueError('useful candidate requires independent admission,not no-gain handoff')
    if proofs['status'] != 'ALL_initial_one_count_geometries_independently_verified':
        raise ValueError('do not claim an incomplete geometry proof')
    latest = tests(base/'round2310/full_regression.xml')
    if any(latest[k] for k in ('failures', 'errors', 'skipped')):
        raise ValueError('latest compiler regression not clean')
    lemma = output.parent/'complement_split_lemma.txt'
    if not lemma.exists():
        raise ValueError('self-contained scoped complement lemma required')
    concise = lambda r: dict(status=r['status'], seconds=r['seconds'], attempts=len(r['attempts']),
        new_outputs=r.get('new_outputs', 1), retained_old_counts=r['retained_old_counts'],
        retained_limit_is_at_most=r.get('retained_count_limit_is_at_most', False),
        CNF_variables=r['CNF_variables'], CNF_clauses=r['CNF_clauses'],
        native_parity_equations=r.get('direct_native_equations', 0), range_masks=r.get('distinct_range_masks_tested', 0))
    report = dict(date='2026-11-05', goal_remains_active=True,
        previous_goal_turn_classification='progress:verified five-billion-context fixed-bank recognizer;no modular gain',
        this_goal_turn_classification='progress:new unknown-count discovery,exact source-specific complement taxonomy,compact native quadratic compiler,and independently verified one-count architecture exclusions. NO modular gain or all-width recurrence.',
        new_modular_entries=0, new_moduli=0, physical_variable_reductions=0,
        protected_catalog_hashes=current,
        unchanged_verified_frontier=previous['current_verified_shared_frontier'],
        scope=previous['scope'],
        generic_new_count_discovery=dict(module='compiler/new_count_feature_master.py',
            method='Unimodular minor count values0..3,two-bitmod4matchingdifferences,ANYlocalgroupfunction+ANYoldphase,lazyfullcareheights.',
            exact_native_controls=True, actual_2290_status=read(2290, 'new_count.json')['status'],
            actual_2292_status=read(2292, 'new_count.json')['status'],
            frontier_skipped_due_to_unrecovered_actual_teachers=True,
            finding='Many full-range count candidates recovered,not the required teacher relation. This is NOTinfeasibility.'),
        guided_new_count_discovery=dict(module='compiler/one_new_count_geometry.py',
            cold_actual_one_count_teachers=[concise(c['result']) for c in signature['calibrations']],
            references_not_seeded=True,
            one_count_initial_geometry_proofs=[dict(retained=c['retained'],status=c['status'],
                independent_RUP=c.get('independent_RUP'),proof_sha256=c.get('proof_sha256')) for c in proofs['cases']],
            proof_scope='EXACTLY3,4,or5retainedcountsfromTHIS103bank+onearbitraryparityclique. Notat-most,otherparents,ornonparallelroots.'),
        conditional_two_count_discovery=dict(module='compiler/conditional_new_count_pair.py',
            conditional_actual_teachers=[dict(status=c['result']['status'],seconds=c['result']['seconds'],
                reference_difference_SUPPLIED=True,reference_count_forms_NOT_seeded=True) for c in pair['calibrations']],
            finite_difference_grammar=len(pair['frontier']['families']),
            explicit_small_nullspace_families=sum(f['complete'] for f in pair['frontier']['families']),
            large_nullspaces_resolved_by_image=len(image['cases']),
            exact_image_status=image['status'], count_image_pricing_seconds=image['seconds'],
            zero_selector_nullspace_directions_preserved=True,
            scope='Only15,335declaredknown-mask/pair-difference/radius1differences,notthefull2**35differenceuniverse.'),
        native_quadratic_compiler=dict(module='compiler/quadratic_native_xor.py',
            existing_isolated_runtime='tool_envs/cryptominisat_20261026', no_package_install=True,
            baseline_legacy_teacher_formula=dict(variables=39233,clauses=155743),
            direct_teacher_formula=dict(variables=1333,CNF_clauses=3852,native_parity_equations=291),
            full_small_formula_equivalence_masks=576,
            direct_actual_two_count_teachers=[concise(c['result']) for c in direct['calibrations']],
            native_Gaussian_activity_NOT_measured=True,
            baseline_redundant_XOR_version_was_slower_NOT_a_speedup_claim=True),
        at_most_architecture_portfolio=[concise(c) for c in portfolio['frontier']],
        complement_taxonomy=dict(lemma=str(lemma.relative_to(ROOT)),lemma_sha256=sha(lemma),
            assumption_checks=split['calibrations'][0]['result']['complement_taxonomy'],
            necessary_condition='XORofallEVENnewmasks=0',
            three_distinct_nonzero_branches=['all_odd','all_even_XORzero'],
            actual_branch_teachers=[dict(branch=c['branch'],**concise(c['result'])) for c in split['calibrations']],
            actual_frontier=[dict(branch=c['branch'],**concise(c['result'])) for c in split['frontier']],
            negative_native_statuses_NOT_independent_proofs=True,
            finding='EvenbranchinitialgeometrynativeUNSAT;oddbranchnofirstgeometryincumbentin30sec. No range fit was reached on either frontier branch.'),
        next_real_bottleneck='Unrestrictedthree-ODD-maskquadraticgeometryontheactual35parent. NOTmaxQminimizationorintegerlabelabilityyet.',
        failed_control_and_repair=dict(round=2306,
            reason='TautologicalCardEnc.atmostreturnednv0;counterwasincorrectlyresetandprimaryIDsreused.',
            corrected_by='cnf.top=max(cnf.top,card.nv)',
            frontier_gated_OFF_in_failed_round=True, corrected_round=2308),
        latest_regression=latest, rounds=rounds,
        resources=dict(authorized_server='157.181.172.78', prohibited_server_NEVER_used='157.181.172.80',
            enforced_RAM_max_bytes=5368709120, child_AS_limit_bytes=4294967296, swap_max_bytes=0,
            actual_cpu_affinity=[126,127], cpu_max_unavailable_NOT_claimed=True,
            peak_cgroup_bytes=max(r['peak_cgroup_bytes'] for r in rounds.values()),
            minimum_available_host_bytes=min(r['minimum_available_host_bytes'] for r in rounds.values())),
        all_executed_sources_and_results_retrieved_locally=True,
        uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    atomic_json(output.parent/'next_hypotheses.json', dict(
        first='2290..2310areterminal,local,sourcearchived. No cataloggain;protectedtenhashesunchanged. 1029regressiontestspass.',
        do_not_repeat='DoNOTrerunfixed103-bankcombinations,one-newcountparitymaster,15,335conditionaldifferences,orlargeXOR-treebackend. Single/twonewat-mostnativegeometriesresolvedUNSAT,buttheirbroadernativeclaimsneedindependentproofbeforerelyingaslowerbounds.',
        target='THREEoddnewmasks+<=3oldcounts. Directnativeformulaismuchsmallerandcalibrated,butfirstfrontiergeometrypointstillnotfoundwithin30seconds. TheevenXORzerobranchisnativeUNSAT,notindependentlycertified.',
        structural_next_route='Use thequadraticrefinementidentityQ(a)+Q(b)+Q(c)=Q(s)+cross(u,v),s=aXORbXORc,u=aXORc,v=bXORc. Intheoddbranchsodd,u/veven. sisaGramcharacteristicinvariant;O(3,2)onlypermutesrows(lexalreadydoes),soavoidclaimingmoregaugefreedomthanexists. Considerconditioning/pricingsoverlineage-informedbutexplicitfinitegrammar,orrank3GramcompletionratherthanaddingmoregenericSATtime.',
        alternative='Change thecompletePARENTchart/lookahead:currentgreedy35parentmayforceanexpensivecarry. DoNOTtransfernegativeproofstotheprimary35or36alternatives. Transportenergy,bothdecoders,completecareandcountforms. Thisisstillopenandcouldyieldcataloggainswithoutsolvingthehardthree-maskface.',
        speculative_not_results='Oddcharacteristic/wedgereparameterizationhasnotyetbeenimplementedorbenchmarked. No O(r)recurrence,rank3minimumclaim,orhardwarefactoringclaim.',
        positive_admission='Onanyactualfrontierpositive:STOPscouting. Removeconstant/redundantparallelstateswithhonestphaseadjustmentifpossible;constructpositive-rootprogram,completeunitpaircoverage,typedproof,independentreplay,thenrank/promoteandpreserveoldlow-Qhardwarevariants.',
        safety='Only.78/.111;NEVER.80.5GiBhardcap,4GiBchild,swap0,2CPUaffinity,aggregateownedcapsbelowhalfhostRAM. Allcurrentownedround2*servicesconfirmedterminal.'))
    print('NEW_COUNT_PUSH_LEDGER', output, latest, 'modular gains0', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())
