"""Audit this finite count-resynthesis turn without inventing a catalog gain."""
from pathlib import Path
import json
import sys
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def run():
    base = ROOT/'research_results/compact_campaign_20261001'
    read = lambda name: json.loads((base/name).read_bytes())
    output = base/'round2108/turn_progress.json'
    if output.exists():
        raise ValueError('fresh final evidence receipt required')
    published = read('round2088/promotion.json')
    catalog = ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json'
    if sha(catalog) != published['new_shared_sha256'] or sha(catalog.with_suffix('.txt')) != published['new_shared_TXT_sha256']:
        raise ValueError('authoritative shared catalog changed;re-audit actual state')
    if catalog.with_suffix('.txt').read_text(encoding='utf-8') != shared_summary(json.loads(catalog.read_bytes())):
        raise ValueError('shared summary does not match actual formulas')
    if any(sha(catalog.with_name(name)) != digest for name, digest in published['protected_catalog_hashes'].items()):
        raise ValueError('one of the eight protected catalogs changed')
    resources = []
    for number in (2090, 2092, 2094, 2096, 2098, 2100, 2102, 2104, 2106, 2108):
        saved = read(f'round{number}/campaign_summary.json')
        expected = 'complete_with_failed_jobs' if number in (2098, 2106) else 'complete'
        if (saved['status'] != expected or saved['unstarted_jobs'] or saved['limits']['memory.swap.max'] != '0'
                or any(line not in saved['final_memory_events'].splitlines() for line in ('high 0', 'max 0', 'oom 0', 'oom_kill 0'))
                or len(saved['affinity']) > 64 or sum(map(int, saved['concurrent_owned_memory_caps'].values())) > 134909212672):
            raise ValueError('campaign is nonterminal,unexpected,or outside the safe resource budget')
        resources.append(dict(round=number,status=saved['status'],peak_bytes=saved['peak_cgroup_bytes'],
            aggregate_owned_caps_bytes=sum(map(int,saved['concurrent_owned_memory_caps'].values())),
            minimum_system_available_bytes=saved['minimum_system_available_bytes']))
    exact = []
    for name, expected_pairs, modulus in (('round2096/geometry.json',120,32768),('round2102/geometry16384.json',26,16384)):
        saved = read(name)
        point = next(p for p in json.loads(catalog.read_bytes())['entries'] if p['modulus'] == modulus)
        if (saved.get('modulus',modulus) != modulus or saved['source_fingerprint'] != inverse_leaf_fingerprint(point)
                or saved['proposal'] is not None or saved['selected_old_subsets_per_gap'] != expected_pairs or len(saved['cases']) != 6):
            raise ValueError('unexpected geometric witness or incomplete gap panel')
        for case in saved['cases']:
            if (not case['closed_with_only_exact_geometry_and_height_proofs'] or len(case['attempts']) != 1
                    or case['attempts'][0]['geometry']['status'] != 'exact_THIS_gap_ANY2plus_one_root_geometry_excluded'
                    or not case['attempts'][0]['fresh_geometry_RUP_replay']['empty_clause_verified']):
                raise ValueError('claimed all-subset root exclusion lacks its exact source-rebuilt proof')
        exact.append(dict(source=name,modulus=modulus,parent_fingerprint=saved['parent_fingerprint'],
            parent_variables=saved['parent_variables'],complete_care_rows=saved['complete_parent_rows'],
            root_gaps=[c['gap']for c in saved['cases']],old_subsets_per_gap=expected_pairs))
    triple=read('round2090/three_cells.json')
    if triple['candidate']is not None or not triple['triple_search']['complete_declared_iterator']:
        raise ValueError('triple bank not complete or a candidate requires attention')
    lookahead=read('round2100/lookahead.json')
    if (lookahead['candidate']is not None or len(lookahead['records'])!=12
            or any(r['cover']['selected']is not None for r in lookahead['records'])):
        raise ValueError('unexpected lookahead candidate or incomplete portfolio')
    continued=[]
    for modulus in(32768,16384):
        before=read(f'round2104/gray{modulus}.json')
        after=read(f'round2108/gray{modulus}.json')
        if after['proposal']is not None:
            raise ValueError('new positive requires portable proof and promotion,not this negative closeout')
        first=after['attempts'][0]['geometry']
        if (after['resume_checkpoint_sha256']!=sha(base/f'round2104/gray{modulus}.json')
                or not first['saved_subset_CNF_rebuilt_exactly'] or first['initial_source_rows_reused']!=64
                or first['CDCL_learned_clauses_restored']):
            raise ValueError('continuation did not preserve the exact source constraints')
        continued.append(dict(modulus=modulus,source=f'round2108/gray{modulus}.json',
            status=first['status'],old_source_rows=64,new_source_rows=len(first['encoded_row_indices_in_order']),
            independent_geometric_unknowns=first['independent_unknowns'],
            removed_high_minor_bits=first['eliminated_high_minor_bits'],
            original_CNF_clauses=before['attempts'][0]['geometry']['CNF_clauses'],
            current_CNF_clauses=first['CNF_clauses'],seconds=first['seconds']))
    suites=ET.parse(base/'round2108/full_regression.xml').getroot()
    tests=len(list(suites.iter('testcase')))
    if tests<763 or any(int(s.get(k,0))for s in suites.iter('testsuite')for k in('failures','errors','skipped')):
        raise ValueError('full passing compiler regression panel required')
    archive=base/'round2108/source_snapshot.zip'
    if not archive.exists():
        raise ValueError('final reproducible source snapshot required')
    atomic_json(output,dict(date='2026-11-04',goal_remains_active=True,
        previous_goal_turn_classification='Progress:published35/Q6 and43/Q7 density refinements,19new Boolean readouts and verified smallL1gain;no uniform compiler.',
        this_goal_turn_classification='Progress:exact all-subset gapped-root exclusions onTWOactualparents,complete three-cell finite-bank and12-parent finite-bank lookahead,new highest-minor-bit elimination and source-bound continuations. NOnewcatalog entry or uniformrecurrence.',
        new_catalog_entries=0,new_moduli=0,physical_variable_reductions=0,
        shared_catalog_sha256=sha(catalog),shared_summary_sha256=sha(catalog.with_suffix('.txt')),
        all_eight_protected_catalog_hashes_unchanged=published['protected_catalog_hashes'],
        exact_gapped_root_scope=exact,
        not_a_global_lower_bound='Only one adjacent-root cellP(S-qz),specifiedq2..7,andtheexactfixedparent/countbank. DoesNOTexclude arbitrarynonrootQUBOs,multioutputcells,otherparents,otherrootweights,or a linearcompiler.',
        three_cell_bank=dict(source='round2090/three_cells.json',cells=triple['triple_search']['cells_processed'],
            pair_comparisons=triple['triple_search']['pair_comparisons'],no_exchange=True,
            scope='Two141-wireAND2/MAJ3/recovered count cells plus one designated28-class count. NOTalltriples.'),
        parent_lookahead=dict(source='round2100/lookahead.json',all12parents=True,
            template_classes_per_parent=[r['nonzero_template_classes']for r in lookahead['records']],
            no_up_to6cover_in_THIS_common_base_phase_bank=True,
            unavailable_nonbase_masks_not_copied=lookahead['unavailable_nonbase_masks_NOT_copied']),
        mathematical_reduction=dict(identity='G(R+4H)=G(R)XOR(H mod2),G=bit1XORbit2,valid for ALL integers.',
            geometry='S_minor=v+4h;R=Cv;G(R)XOR(Cmod2)*(v//2)=targetXOR(Cmod2)*target_minor.',
            height='Onlyaftergeometry,require0<=R//4+C*h<=1 withBooleanminorh.',
            solver_parameters_reduced_by='one high minor bit per affine coordinate;36at32768parent and30at16384parent.',
            formal_scope='Exact fixed-chart reparameterization,NOTa variable-count upper bound or all-width recurrence.',
            historical_overlap='Reuses existing residueBDD and moduloD remainder theory fromround1000,not claimed as entirelynew. Earliercoupled model removed physicalphase but retained highest countminorbits.'),
        continued_two_output_queries=continued,full_tests=tests,
        failures_preserved=[dict(round=2098,cause='Wrong archivedsix-cellparent chosen;preflight carry identity rejected it. Correct197907...source used in2100;rawcarry/quotient separated before positive path.'),
                            dict(round=2106,cause='Relativecheckpointmetadata.relative_to(ROOT)error before solver;fixedresolve normalization and2regressiontests;correctcontinuation2108.')],
        resources=resources,maximum_campaign_peak_bytes=max(r['peak_bytes']for r in resources),
        maximum_aggregate_owned_caps_bytes=max(r['aggregate_owned_caps_bytes']for r in resources),
        memory_high_max_OOM_events_all_zero=True,swap_limit_bytes=0,CPU_affinity=[126,127],
        forbidden80_never_contacted=True,all_owned_jobs_terminal=True,all_essential_evidence_local=True,
        source_snapshot='round2108/source_snapshot.zip',source_snapshot_sha256=sha(archive),
        next_action='Resume the unresolved projectedGray family from its source constraints if diagnostics justify it;otherwise target genuinely multi-output/nonroot relation cells or cross-level state replacement. DoNOTrepeat the now-excluded one-rootq2..7families on these sameparents. No global impossibility inferred.',
        uniform_linear_compiler_proved=False))
    print('COUNT_FRONTIER_AUDITED',tests,'tests;no catalog gain;goal active',flush=True)


if __name__=='__main__':
    run()
