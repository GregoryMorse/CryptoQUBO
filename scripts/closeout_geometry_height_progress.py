"""Record exact geometry progress without relabeling it as a new modular leaf."""
from pathlib import Path
from collections import Counter
import hashlib, json, sys, xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
D = ROOT / 'research_results/compact_campaign_20261001'


def read(name): return json.loads((D / name).read_text())
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()


def run():
    previous = read('round1046_1058_progress.json'); main = ROOT / 'sat_qubo/data/qubo_mod_n_eq_k.json'
    if sha(main) != previous['main_catalog_sha256']: raise ValueError('main catalog changed')
    for name, digest in previous['companion_catalogs_unchanged'].items():
        if sha(main.parent / name) != digest: raise ValueError('companion catalog changed')
    proofs = []
    for mask in (96, 24, 72, 80):
        solved = read(('round1060/' if mask == 96 else 'round1061/') + f'mask{mask}.json')
        checked = read(f'round1062/mask{mask}.json')
        if (checked['status'] != 'independently_verified_UNSAT_specific_retained_count_family'
                or solved['queries'] != [dict(iteration=0, SAT_seconds=solved['queries'][0]['SAT_seconds'], SAT_status='UNSAT')]
                or solved['provisional_geometry_blockers'] or solved['exact_height_cuts']
                or checked['model']['teacher'] != 'published'):
            raise ValueError('expected independently certified necessary-geometry-only exclusion')
        proofs.append(dict(mask=mask, states=[j for j in range(8) if mask >> j & 1],
            total_seconds=solved['seconds'], SAT_seconds=solved['queries'][0]['SAT_seconds'],
            independent_proof=checked['RUP'], audit=f'round1062/mask{mask}.json'))
    controls = [read('round1060/control.json'), read('round1063/control.json'), read('round1064/control.json')]
    if any(not c['all_actual_care_ranges_and_carry_parity_verified'] for c in controls): raise ValueError('known positive control failed')
    joint = read('round1063/triangle88.json')
    if joint['queries'][0]['SAT_status'] != 'UNKNOWN': raise ValueError('inspect new joint geometry decision before closing')
    polar = read('round1064/triangle88.json'); pa = read('round1066/polarization.json')
    if (polar['statistics'] != {'difference_queries': 35328} or pa['differences'] != 35328
            or pa['status'] != 'all_bounded_difference_systems_excluded_by_exact_GF2_dual_witnesses'):
        raise ValueError('structured difference exclusion incomplete')
    master = read('round1067/master.json'); ma = read('round1068/master.json')
    if (master['status'] != 'all_difference_geometry_master_unresolved_NOT_infeasibility'
            or ma['status'] != 'all_radical_cuts_exactly_verified_NOT_a_feasibility_decision'
            or ma['cuts'] != len(master['cuts']) or master.get('difference') is not None):
        raise ValueError('inspect a resolved or changed master instead of recording a timeout')
    resources = []
    for number in (1060, 1061, 1062, 1063, 1064, 1066, 1067, 1068):
        r = read(f'round{number}/campaign_summary.json')
        cap = sum(map(int, r['concurrent_owned_memory_caps'].values()))
        if (r['status'] != 'complete' or r['unstarted_jobs'] or any(j['returncode'] for j in r['jobs'])
                or str(r['limits']['memory.swap.max']) != '0' or cap > 134909212672
                or len(r['affinity']) > 64 or 'oom_kill 0' not in r['final_memory_events']):
            raise ValueError('incomplete or unsafe remote campaign')
        resources.append(dict(round=number, aggregate_hard_RAM_bytes=cap, sampled_peak_bytes=r['peak_cgroup_bytes'],
                              CPU_affinity_count=len(r['affinity']), swap_limit_bytes=0, OOM_kills=0))
    suites = list(ET.parse(D / 'round1065/regression.xml').getroot().iter('testsuite'))
    tests = {k: sum(int(s.attrib.get(k, 0)) for s in suites) for k in ('tests', 'failures', 'errors', 'skipped')}
    if tests != dict(tests=113, failures=0, errors=0, skipped=0): raise ValueError('regression tests incomplete')
    archive = D / 'round1065/geometry_height_sources.zip'
    if not archive.exists(): raise ValueError('source archive missing')
    report = dict(format='cryptoqubo.geometry-height-and-polarization-progress.v1', date='2026-10-26', goal_status='active',
        this_goal_turn_classification='progress:three prior UNKNOWN published pair replacements independently excluded in<4s each;exact differential/radical reduction gives a symbolic all-difference master,still unresolved;no new leaf or uniform compiler',
        catalog_improvements=0, new_moduli=0, variable_count_improvements=0,
        main_catalog_sha256=sha(main), authoritative_snapshot='round1030/catalog_after_zero_gauge.json',
        companion_catalogs_unchanged=previous['companion_catalogs_unchanged'],
        compiler_question=dict(notation='r=log2(modulus),not modulus itself',
            target='V(r)<=6r-C,NNZ(r)=O(r),assembled max|Q|<=2,with a uniform solver-free constructor',
            conditional_accounting='If V(r+1)-V(r)=2+g(r),all interface/COPY costs included,and nonnegativePhi satisfies g(r)+Phi(r+1)-Phi(r)<=4,then V(r)<=6r+O(1). No such all-width invariant has been established.',
            coefficient_and_sparsity_invariants_separate=True,
            current_4096='35variables,maxQ7', current_8192='39variables,maxQ18',
            current_32768='57variables,maxQ20;the latest22->20gain was a binary complement gauge,not an Ising or graph gain',
            range_safe_integer_factoring_interface_NOT_free=True,
            uniform_linear_sparse_maxQ2_compiler_proved=False),
        exact_geometry_height_decomposition=dict(
            unbounded_integer_coefficients_NOT_capped=True, exact_unimodular_count_minor=True,
            Boolean_master='Odd coefficient clique+retained coefficientbit1 geometry,all original-parent-affine phases eliminated exactly.',
            heights='Minor countvalues=P+2H,Hbinary. LPheightrelaxation first;exactFarkascuts;smallILPresidues next. Integer timeouts only provisional,never UNSAT.',
            tests_and_known_positive_controls_pass=True,
            independently_replayed_exclusions=proofs,
            three_previous_published_UNKNOWN_masks_resolved=[24,72,80],
            previous_other_teacher_UNKNOWN_templates_remaining=13,
            NO_global_QUBO_lower_bound=True),
        joint_three_state_replacement=dict(removed_states=[3,4,6],new_independent_counts=2,
            direct_geometry_status=joint['status'],direct_geometry_seconds=joint['seconds'],
            direct_geometry_timeout_NOT_infeasibility=True),
        algebraic_polarization=dict(
            identity='q(a)+q(a+d)=q(d)+B_q(a,d)overGF2;forfixed difference d,the remaining geometry is linear.',
            grammar=polar['grammar'], differences_tested=35328, geometrically_feasible_differences=0,
            seconds=polar['seconds'], independent_exact_linear_dual_witnesses=35328,
            independent_audit='round1066/polarization.json', witness_archive='round1066/polarization.npz',
            grammar_exclusion_NOT_general_two_count_exclusion=True),
        symbolic_radical_master=dict(
            theorem='Foranydualwannihilatingfreegamma,feasibledmustleaveker(Mw)or satisfy q_w(d)=w.target. Onker(Mw),q_wisexactlylinear;thusoneclauseoverlinearparitiescoversanentiredifferencefamily.',
            all38_difference_bits_symbolic_NOT_enumerated=True,
            report='round1067/master.json',status=master['status'],seconds=master['seconds'],
            initial_duals=master['seed_dual_constraints'], learned_duals=len(master['cuts'])-master['seed_dual_constraints'],
            total_exact_dual_cuts=len(master['cuts']),iterations=len(master['queries']),
            SAT_variables=master['SAT_variables'],SAT_clauses=master['SAT_clauses'],
            independent_cut_audit='round1068/master.json',
            independent_radical_character_equations=ma['exact_radical_basis_character_equations'],
            polar_rank_histogram=dict(Counter(len(c['polar_rows']) for c in master['cuts'])),
            no_incumbent_no_UNSAT=True,resume_supported_with_source_hash_and_exact_cut_reconstruction=True,
            geometry_positive_would_still_require_heights_native_COPY_offsets_and_unit_coverage=True),
        regressions=tests,source_archive='round1065/geometry_height_sources.zip',source_archive_sha256=sha(archive),
        resources=resources,maximum_aggregate_owned_hard_RAM_bytes=max(r['aggregate_hard_RAM_bytes'] for r in resources),
        maximum_sampled_peak_bytes=max(r['sampled_peak_bytes'] for r in resources),maximum_CPU_affinity_count=max(r['CPU_affinity_count'] for r in resources),
        all_owned_jobs_terminal=True,all_essential_evidence_local=True,server80_not_used=True,
        uniform_linear_sparse_maxQ2_compiler_proved=False,
        next_priority='Use the saved3134exactradicalcuts and strictsource-boundresume,not cold CP/phase masters or randomradix enumeration. The jointtwo-countgeometry is still open beyond theexcluded35328differencegrammar. Ifgeometry closesnegative,changearchitecture to genuine coupled0..7cells or joint parent-history retirement;no repeats ofindependentlyexcludedone-countpublishedpairs. Any positive needs full integer/native/COPY/offset/unitcoverage verification before catalog promotion. All-width6r-C requires a closedstate/potential invariant plus independent sparsity/coefficient controls. Never.80;only.78/.111with aggregate RAM/CPU<=half,swap0.')
    target = D / 'round1060_1068_progress.json'; atomic_json(target, report)
    print(dict(report=str(target),catalog_gains=0,exact_pair_proofs=4,tests=113,radical_cuts=len(master['cuts'])),flush=True)
    return report


if __name__ == '__main__': run()
