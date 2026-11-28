"""Evidence ledger after dual-guided synthesis and independent prime polish."""
from pathlib import Path
import argparse
import json
import sys
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.refreshed_count_source import EXPECTED,ORIGIN_EPOCH,CURRENT_FP,validate_publication
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def tests(path):
    suites = list(ET.parse(path).getroot().iter('testsuite'))
    return {k:sum(int(s.get(k,0)) for s in suites) for k in ('tests','failures','errors','skipped')}


def run(output):
    base = ROOT/'research_results/compact_campaign_20261001'
    read = lambda r,name:json.loads((base/f'round{r}'/name).read_bytes())
    publication = read(2364,'publication.json')
    validate_publication(publication)
    api = read(2366,'published_api.json')
    if api['JSON_sha256'] != EXPECTED or not api['entire_original_compact_geometry_equal']:
        raise ValueError('fresh published prime/large-source API verification required')
    protected = dict(publication['eight_other_catalog_hashes_unchanged'])
    protected.update({'qubo_mod_n_eq_k_shared_decoders.json':EXPECTED,
                      'qubo_mod_n_eq_k_shared_decoders.txt':publication['TXT_sha256']})
    if protected != {name:sha(ROOT/'sat_qubo/data'/name) for name in protected}:
        raise ValueError('published or protected catalog changed')
    rounds = {}
    for r in (2356,2358,2360,2362,2364,2366,2368,2370):
        folder = base/f'round{r}'
        c = read(r,'campaign_summary.json')
        outcomes = {p.name:tests(p) for p in folder.glob('*.xml')}
        documented_failure = False
        if r == 2366:
            failures = {t.attrib['name'] for t in ET.parse(folder/'full_regression.xml').getroot().iter('testcase')
                        if t.find('failure') is not None}
            documented_failure = failures == {
                'test_signed_NAE_projection_gains_are_independently_verified[43-None-13-72-72]',
                'test_signed_NAE_projection_gains_are_independently_verified[47-None-13-13-72]'}
        bad_jobs = [j for j in c['jobs'] if j['returncode'] and not
                    (documented_failure and j['name']=='full_regression' and j['returncode']==1)]
        bad_tests = any(s[k] for s in outcomes.values() for k in ('errors','skipped')) or any(
            s['failures'] and not (documented_failure and name=='full_regression.xml' and s['failures']==2)
            for name,s in outcomes.items())
        status_ok = c['status']=='complete' or documented_failure and c['status']=='complete_with_failed_jobs'
        if (not status_ok or bad_jobs
                or int(c['limits']['memory.max']) != 5368709120 or str(c['limits']['memory.swap.max']) != '0'
                or c['affinity'] != [126,127] or 'oom_kill 0' not in c['final_memory_events']
                or bad_tests):
            raise ValueError(f'round{r}: expected terminal finite jobs, documented historical failures only, clean final controls and strict RAM/CPU envelope')
        rounds[str(r)] = dict(jobs=c['jobs'],tests=outcomes,source_archive_sha256=sha(base/f'round{r}_source.tar'),
            peak_cgroup_bytes=c['peak_cgroup_bytes'],minimum_system_available_bytes=c['minimum_system_available_bytes'],
            memory_max_bytes=int(c['limits']['memory.max']),swap_max_bytes=int(c['limits']['memory.swap.max']),
            actual_CPU_affinity=c['affinity'],concurrent_owned_caps=c['concurrent_owned_memory_caps'],
            historical_catalog_assertions_failed_and_resolved_in2368=documented_failure,
            CPU_quota_NOT_claimed_enforced=c['limits'].get('cpu.max') is None,final_memory_events=c['final_memory_events'])
    directions = read(2356,'directions.json')['direction_enrichment']
    even,odd = read(2358,'subspace.json'),read(2360,'subspace.json')
    caps = read(2370,'exact_caps.json')
    if even['useful_candidate'] or odd['useful_candidate']:
        raise ValueError('a new-width positive needs separate admission, not this no-new-modulus ledger')
    compact = lambda q:dict(direction=q.get('direction'),origin=q.get('origin'),new=q['new_count_outputs'],
        retained=q['retained_limit'],status=q['synthesis']['status'],attempts=len(q['synthesis']['attempts']),
        seconds=q['synthesis']['seconds'])
    record = dict(goal_remains_active=True,
        previous_goal_turn_classification='progress:16384row/D2/proofpathandexactrestricted11Dpair-envelopeobstruction',
        this_goal_turn_classification='progress:all861minimalphysicaldirectionextensionsresolved,46necessarypositives,simultaneous12Dpairedandoddbranchesvalidated/tested,two13varprimeL1gainspublishedwithindependentnative/Grayadmission',
        new_moduli=0,improved_catalog_entries=2,maxQ_reductions=0,variable_reductions=0,
        prime_catalog_gains=publication['records'],protected_catalog_hashes=protected,
        fixed_old_zero_chart_coefficient_caps=caps['records'],
        current_frontier=dict(modulus=32768,variables=42,auxiliary_bits=0,maxQ=8,nnz=286,edges=248,L1=763),
        new_source_epoch=dict(module='scripts/refreshed_count_source.py',catalog_sha256=EXPECTED,
            historical_dyadic_admission_catalog_sha256=ORIGIN_EPOCH,unchanged_source_fingerprint=CURRENT_FP,
            full_original_next_width_geometry_replayed_equal=True),
        dual_guidance=dict(physical_pairs=directions['physical_pairs_tested'],
            dual_breaking=directions['physical_pairs_breaking_original_dual'],
            inside_envelope_extensions=len(directions['inside_extensions']),
            alternating_dual_rank=directions['dual_alternating_matrix_rank'],
            minimum_expanded_envelope_rank=min(r['expanded_envelope_rank'] for r in directions['inside_extensions']),
            original_envelope_rank=directions['source_envelope']['envelope_rank'],
            distinct_augmented_spaces=even['distinct_augmented_difference_subspaces']),
        even_subspace_cases=[compact(q) for q in even['cases']],odd_subspace_cases=[compact(q) for q in odd['cases']],
        actual_bottleneck='Noneoftheeven/oddrestrictednextwidthmastersreturnedaninitialgeometrypoint. Restored121formfull1..3newcasesnativeUNSAT. ThisisNOTarange-or-coefficientpolishbottleneck. TimeoutsandnativeUNSATarenotindependentglobalnegatives.',
        no_overclaim='46envelopepositivesareNECESSARYgeometryonly. Pair-envelopeobstructiondoesnotexcludeunpairedoddcharts. PrimegainsareL1/oneedge,NOTlowermaxQorfewerbits. No65536entry,allwidthcompiler,globalminimum,orannealerfactoringrecord.',
        rounds=rounds)
    atomic_json(output,record)
    plan = dict(
        first='Alleightcampaignscomplete/local. 2366had2staleexpectationfailures;2368strengthenedarchived-parent/L1tests,2370finalfullregressionclean. Currentcatalog9a313...,prime43L1=2536,prime47L1=544/edges71. Bothvars13/maxQ72or13unchanged. Dyadicfrontier42/Q8/286unchanged. DO_NOTrepeat15even+15odd/restoredcaseswithsamebudgets.',
        source='Use scripts.refreshed_count_source, NOT historical variant_count_source. EXPECTED9a313...,ORIGINb752...,CURRENT_FP246d...;historicadmission2338stillb752viaexplicitoptionaladmission_catalog_sha256. Freshload_source()replays42chart16384rows/D2andALLcompact420geometryequalto2356.',
        resolved='All861weight2extensionschecked;455breakdual;46makeU+u envelopecontainstarget. Sevenminimalrank300extensionsareSAMEaugmentedU+u;doNOTenumerateequivalentfamilies. MatchedbasisUdim11,lowestoutsideu=68=(1<<2)|(1<<6). Noactualintegercountsfound.',
        fast_lower_width='Restored2companionforms=>121forms/27cosets/rank13;1/2/3new+6/5/4oldinitialnativeUNSAT. No rangequeries. DoNOTmistakeforproof/allQUBOUNSAT.',
        next_architecture='EliminatepairedgeometryBEFOREjointSAT. FororiginalU,defineK=span(old,Q(U_basis),cross(U_basis,V)),rank296. OddsingletonmaskcNECESSARILYhasQ(c)+target in K. SinceQ(c+u)==Q(c) modK,conditiondependsONLYoncosetV/U:31bits,not42. ChoosephysicalunitcomplementRofU;solvejustthe31bitquadraticcharacteristicquotientwithoddnorm. ThisisnotanactualboundedpairfactorizationorQUBO.',
        scope_detail='OriginaltargetoutsideK:anevenunpairedmaskmustlieinUbycomplementlinearidentity,henceQ(c)inKandcannothelp. ThusoriginalUrequiresoddunpairedbranch,which2360jointmastertimedouton. EnrichedUtargetalreadyinK,soquotientcharacteristictrivialoldcosetsareuninformative;prioritizeoriginalU.',
        next_if_coset_SAT='FitALLparityadjustmentsc+Ujointly,not2048separateparities. StreamedCountRangeOraclealreadyhasallphysicalcoefficientparitiesasprimarybits;addlinearquotientobservablesandquerytheirlabels. Generalizeinternalsolve_assumptionscarefully,preserveD1/D2divisibility/fullcare/RUPandcorebinding. Avalidinteger0..3singletoncosetcanthenseed/fixfulloddpairedgeometry.',
        next_if_coset_UNSAT='NativeUNSATstillneedsindependentCNF/RUPforanexactnegative. Scopeisodd-singletonplusarbitraryU-differencepairsandoldbank,NOTallQUBOs/allO(r)families. Newdirectionsorchangedparent/cascadedmultioutputcellsremainopen.',
        direct_counts_alternative='All239oldBooleanreadoutspadfrom35to42;add42physicalbitsandsixlowrootreadoutsS-2z. Cantryfiniteone/twoMAJ/ANDcells+oldcountBFSviaexistingcount_cell_mixed_coverwithEXPLICITstreamedprofile,notblindlyraiselegacy8192/40guards. Neverrepeat ifnative1/2newalreadyexcludesselectedbankwithoutindependentauditreason.',
        prime_caps=caps['records'],
        prime_scope='ExactdualsifpresentexcludeMaxQ<=71or12atunitinvalidgap1WITHoriginalzerochartanddecodersfixed. NotANYalternativezerochoice/allradices/globalminima. DoNOTkeepcoefficientpolishingtheseidenticalchartsforlowerMaxQ;changeradices/chart/variablesifneeded.',
        safety='Only.78/.111,NEVER.80.5GiBhard4GiBchildswap0twoCPUaffinity;aggregateownedcaps<=halfRAM. Preserveallsourcearchivesandnew9a313catalog. Goalactive.')
    atomic_json(output.parent/'next_hypotheses.json',plan)
    print(json.dumps(dict(status='dual_subspace_and_published_prime_progress_recorded',improved_catalog_entries=2,
        new_moduli=0,full_tests=rounds['2370']['tests']['full_regression.xml']['tests'])))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
