"""Record actual completed ordered-state experiments without inventing a leaf."""
from pathlib import Path
from collections import Counter
import argparse
import json
import sys
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def tests(path):
    ss=list(ET.parse(path).getroot().iter('testsuite'))
    return {k:sum(int(s.get(k,0)) for s in ss) for k in ('tests','failures','errors','skipped')}


def census(rows):
    result=Counter((r['new_count_outputs'],r['result']['status']) for r in rows)
    return [dict(new_count_outputs=n,status=s,cases=v) for (n,s),v in sorted(result.items())]


def run(output):
    base=ROOT/'research_results/compact_campaign_20261001'
    read=lambda r,name:json.loads((base/f'round{r}'/name).read_bytes())
    protected=read(2398,'turn_progress.json')['protected_catalog_hashes']
    if protected!={name:sha(ROOT/'sat_qubo/data'/name) for name in protected}:
        raise ValueError('protected catalog changed; a positive needs independent admission before this ledger')
    rounds={}
    for r,expected_tests in ((2400,1197),(2402,1211),(2404,1218),(2406,1225),(2408,1226)):
        folder=base/f'round{r}';campaign=read(r,'campaign_summary.json')
        if campaign['status']!='complete' or any(j['returncode'] for j in campaign['jobs']):
            raise ValueError(f'round{r} did not finish all jobs successfully')
        panels={p.name:tests(p) for p in folder.glob('*.xml')}
        if (panels['full_regression.xml']['tests']!=expected_tests
                or any(v[k] for v in panels.values() for k in ('errors','failures','skipped'))):
            raise ValueError('declared complete regression/control scope not met')
        if (int(campaign['limits']['memory.max'])!=5*(1 << 30) or campaign['limits']['memory.swap.max']!='0'
                or campaign['child_address_space_bytes']!=4*(1 << 30) or len(campaign['affinity'])!=2
                or campaign['peak_cgroup_bytes']>5*(1 << 30)
                or 'oom 0' not in campaign['final_memory_events'] or 'oom_kill 0' not in campaign['final_memory_events']):
            raise ValueError('campaign safety receipt changed or reports an OOM')
        rounds[str(r)]=dict(status=campaign['status'],tests=panels,jobs=campaign['jobs'],
            source_archive_sha256=sha(base/f'round{r}_source.tar'),peak_cgroup_bytes=campaign['peak_cgroup_bytes'],
            minimum_system_available_bytes=campaign['minimum_system_available_bytes'],affinity=campaign['affinity'],
            hard_RAM_bytes=int(campaign['limits']['memory.max']),child_address_space_bytes=campaign['child_address_space_bytes'],
            swap_max=campaign['limits']['memory.swap.max'],final_memory_events=campaign['final_memory_events'],
            CPU_affinity_enforced_but_cpu_max_controller_not_available=campaign['limits']['cpu.max'] is None,
            files={p.name:sha(p) for p in folder.iterdir() if p.suffix in ('.json','.xml','.log','.tar','.drup')
                and p.name not in ('turn_progress.json','next_hypotheses.json')})
    one=read(2400,'ordered_prefix.json');deep=read(2402,'ordered_prefix.json')
    two=read(2404,'two_prefixes.json');counter=read(2406,'counter_prefix.json');proof=read(2408,'independent_geometry.json')
    for result in (one,deep,two,counter,proof):
        if result['source_catalog_sha256']!=EXPECTED or result['source_fingerprint']!=CURRENT_FP:
            raise ValueError('ordered source epoch/fingerprint changed')
        if result.get('useful_candidate') is not None:raise ValueError('positive candidate needs its own admission')
    if not all((one['complete_one_new_prefix_scan'],one['complete_two_new_portfolio'],
            deep['complete_three_new_prefix_scan'],deep['complete_four_new_portfolio'],
            two['complete_one_new_physical_MAJ_pair_scan'],two['complete_three_new_shortlist'],
            counter['complete_direct_screen'],counter['complete_one_new_selected_portfolio'],counter['complete_two_new_selected_portfolio'])):
        raise ValueError('claimed completed finite panels are incomplete')
    if any(r['status']=='CNF_SAT_native_negative_NOT_reproduced_NEEDS_diagnosis' for r in proof['cases']):
        raise ValueError('independent geometry counterexample requires diagnosis before ledger')
    record=dict(goal_remains_active=True,previous_goal_turn_classification='no_progress_asymptotic_discussion_only',
        this_goal_turn_classification='progress',
        progress_detail='Implementedandtestedtrueorderedcountcompiler/portableproofwithcarryandorbitmodes; '
            'completeoriginalcareprefixbindings;one/twoprefixandtwo-outputcounterexperiments; '
            'cheap2244counterbankcoverscreen;selectedinitialgeometryCNF/RUPaudit. Noresultpromoted.',
        protected_catalog_hashes=protected,new_moduli=0,improved_catalog_entries=0,
        current_frontier=dict(modulus=32768,variables=42,auxiliary_bits=0,maxQ=8,fingerprint=CURRENT_FP),
        verified_65536_leaf_exists=False,uniform_linear_compiler_proved=False,
        ordered_compiler=dict(module='compiler/streamed_sequential_count_lift.py',
            parent_limit=48,parent_modulus_limit=32768,child_limit=64,total_new_count_heads_limit=8,
            complete_parent_rows_limit=16384,complete_child_rows_limit=32768,
            block_weights=[[2],[2,4]],orbit_twisted_internal_bits_are_charged=True,
            new_head_ranges_checked_on_complete_preceding_graph=True,
            global_nonnegativity_by_integer_adjacent_roots=True,
            independent_quadratic_basis_identity_and_raw_carry_replayed=True,
            full49_variable_typed_dispatch_control_with_REUSED_orbit_head=True,
            legacy_native_and_sequential_guards_unchanged=True),
        one_prefix=dict(prefixes=34,first=census(one['cases']),deeper=census(deep['cases'])),
        two_prefixes=dict(declared_pairs=561,complete_all_pair_scan=two['complete_two_new_all_pair_scan'],
            distinct_pairs_tested=len({tuple(r['prefix_indices']) for r in two['cases']}),cases=census(two['cases']),
            maximum_cached_augmented_contexts=two['maximum_cached_augmented_contexts']),
        two_output_counter=dict(declared_forms=counter['distinct_counter_forms'],
            direct_screen_tested=counter['direct_screen_tested'],complete_direct_screen=counter['complete_direct_screen'],
            affine_dependent_prefixes_skipped_NOT_excluded=counter['affine_dependent_prefixes_skipped'],
            viable_independent_prefixes=counter['viable_independent_two_bit_counter_prefixes'],
            direct_candidates=len(counter['direct_candidates']),suffix_cases=census(counter['suffix_cases'])),
        selected_initial_geometry_independent_audit=dict(
            source='round2408/independent_geometry.json',
            certified_cases=proof['independently_certified_cases'],
            cases=[{k:r[k] for k in ('prefix_index','status','CNF_variables','CNF_clauses') if k in r} for r in proof['cases']],
            scope=proof['scope']),
        no_overclaim='No65536leaf,newcatalogentry,O(r)compiler,globalminimumorannealerresult. '
            'NativeUNSATrequiresindependentreplay;timeoutsandencodingguardsarenotexclusions. '
            'Prefixfunctionsandselectedportfoliosarerestricted;495ofthe561pairshadNOtwo-newpaneltest.',
        rounds=rounds)
    atomic_json(output,record)
    plan=dict(
        source_fingerprint=CURRENT_FP,source_catalog_sha256=EXPECTED,
        resolved='DoNOTrepeat34one-prefix1/3-newnativecases,8one-prefix2-newcases,21physical-MAJpairs+1new, '
            'the66testedtwo-prefix+2newcases,or72selectedtwo-outputcounter+1/2newcaseswithidenticalbudgets. '
            'Four-newone-prefixcasesandthreeofthe16two-prefixthree-newcasestimedout:unresolved,notUNSAT.',
        diagnostic='AllsuccessfulcompletednegativemasterattemptsfailedBEFOREintegerfitting. '
            'CoefficientpolishingisNOTthebottleneckoftheseorderedfamilies. '
            'Shareddecoderfrontierstill42/Q8at32768. ThisdoesNOTproveanyasymptoticlowerbound.',
        next_architecture='Testgenuinelylargermulti-outputwordcellsratherthanmoreone/twonew0..3heads. '
            'A0..15counterexposesthreebitsatcost3;generatefromTHREEpriorcountformswithsigned/reflectedchoices, '
            'runcheapfullbankcoverBEFOREfreshminor/coefficientsearch. NeedEXPLICITthree-output '
            'portableproofprofileforweights[2,4,8];donotsilentlywidentheexecutedv1one/two-outputformat.',
        alternate_branch='Orderedlookaheadonpreserved43/Q7parentisdifferentfromtheparallel2398probeandremainsopen. '
            'Mustundoreviewedgaugeandregenerateitsownprefixbank;primary42-parenttruthformscannotbepaddedblindly.',
        real_objective='UsefulcompactnewcatalogentriesANDaconstructiblefamily. '
            'Verifierengineeringandscopednegativeevidencearenotafinishedcompiler. '
            'PositiveleavesrequireindependentadmissionbeforeJSON/TXTpromotion;keepall10cataloghashesunlessadmitted.',
        safety='Only.78/.111;NEVER.80.5GiBhard,4GiBchild,noswap,twoCPUaffinity,aggregateownedRAMcaps<=halfhost. '
            'Limitretainedaugmentedminorcontexts:4,not561. Noexpiredlicenseexcuse. Goalactive.')
    atomic_json(output.parent/'next_hypotheses.json',plan)
    print(json.dumps(dict(status='ordered_count_progress_recorded',new_moduli=0,
        new_entries=0,full_tests=rounds['2408']['tests']['full_regression.xml']['tests'],
        independently_certified_selected_geometry_cases=proof['independently_certified_cases'])))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
