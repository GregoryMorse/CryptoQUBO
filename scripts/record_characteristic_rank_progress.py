"""Source-bound evidence ledger after characteristic and rank-factor campaigns."""
from pathlib import Path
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
    suites=list(ET.parse(path).getroot().iter('testsuite'))
    return {k:sum(int(s.get(k,0)) for s in suites) for k in ('tests','failures','errors','skipped')}


def run(output):
    base=ROOT/'research_results/compact_campaign_20261001'
    read=lambda r,name:json.loads((base/f'round{r}'/name).read_bytes())
    prior=read(2370,'turn_progress.json')
    protected=prior['protected_catalog_hashes']
    if protected!={name:sha(ROOT/'sat_qubo/data'/name) for name in protected}:
        raise ValueError('one of the ten protected catalog files changed')
    rounds={}
    for r in (2372,2374,2376,2378,2380,2382,2384):
        folder=base/f'round{r}';campaign=read(r,'campaign_summary.json')
        bad=[j for j in campaign['jobs'] if j['returncode']]
        documented=(r==2382 and len(bad)==1 and bad[0]['name']=='enriched_rank' and bad[0]['returncode']==1
            and 'binary range node RAM guard reached; not infeasibility' in (folder/'enriched_rank.log').read_text())
        if campaign['status'] not in ('complete','complete_with_failed_jobs') or bad and not documented:
            raise ValueError(f'campaign{r} is incomplete or has an undocumented failure')
        outcomes={p.name:tests(p) for p in folder.glob('*.xml')}
        if any(v[k] for v in outcomes.values() for k in ('failures','errors','skipped')):
            raise ValueError(f'campaign{r} regression/control panel is not clean')
        archive=base/f'round{r}_source.tar'
        rounds[str(r)]=dict(status=campaign['status'],jobs=campaign['jobs'],tests=outcomes,
            source_archive_sha256=sha(archive),peak_cgroup_bytes=campaign['peak_cgroup_bytes'],
            minimum_system_available_bytes=campaign['minimum_system_available_bytes'],affinity=campaign['affinity'],
            hard_RAM_bytes=int(campaign['limits']['memory.max']),swap_max=campaign['limits']['memory.swap.max'],
            final_memory_events=campaign['final_memory_events'],
            failure_documented_and_repaired_in2384=documented,
            files={p.name:sha(p) for p in folder.iterdir() if p.suffix in ('.json','.xml','.log','.tar')
                   and p.name not in ('turn_progress.json','next_hypotheses.json')})
    quotient=read(2372,'quotient.json');coset=read(2374,'coset_counts.json')
    cells=read(2376,'cell_cover.json');fixed=read(2378,'fixed_pairs.json')
    rank=read(2380,'rank_factor.json');enriched=read(2384,'enriched_rank.json')
    for obj in (quotient,coset,cells,fixed,rank,enriched):
        if obj['source_catalog_sha256']!=EXPECTED or obj['source_fingerprint']!=CURRENT_FP:
            raise ValueError('fresh source binding missing from a campaign result')
        if obj.get('useful_candidate') is not None:
            raise ValueError('a positive new leaf requires independent admission, not this unchanged-catalog ledger')
    if (coset['census_certificate']['status']!='independently_RUP_certified_characteristic_census_complete'
            or len(rank['one_wing_exact_checks'])!=2047 or any(v['feasible'] for v in rank['one_wing_exact_checks'])
            or sum(v['tested'] for v in fixed['scouts'])!=18200
            or any(v['linear_feasible'] or not v['complete'] for v in fixed['scouts'])
            or len(enriched['enriched_spaces'])!=35):
        raise ValueError('declared finite-census scopes not actually completed')
    record=dict(goal_remains_active=True,previous_goal_turn_classification='no progress',
        previous_turn_detail='The preceding user-facing turn explained asymptotic interpretation; no encoding was improved.',
        this_goal_turn_classification='progress',
        progress_detail='Implemented and tested exact fixed-pair/complement filters, class-wing envelopes, '
            '11x30rank-factor direction prediction, independent proof checks, and all35source-distinct enrichment comparisons. '
            'These change the next construction attack, not the catalog frontier.',
        new_moduli=0,improved_catalog_entries=0,variable_reductions=0,maxQ_reductions=0,
        protected_catalog_hashes=protected,current_frontier=prior['current_frontier'],
        characteristic=dict(physical_width=42,quotient_width=31,eliminated_U_dimensions=11,
            verified_quotient_class=coset['characteristic_code'],physical_representative=coset['representative_mask'],
            independent_census_status=coset['census_certificate']['status'],
            three_physical_input_counts=7,all_characteristic_class_envelope_rank=rank['envelope_rank'],
            characteristic_class_alone_spans_target=rank['characteristic_class_alone_spans_target'],
            all2047_one_wing_differences_independently_GF2_dual_checked=True),
        finite_cell_bank={k:cells['cell_cover'][k] for k in ('records_declared','records_filled','groups_joined',
            'count_syndrome_dimension','source_products_replayed','complete_iterator','best_output_cost')},
        fixed_three_pair_scout=dict(tested=18200,linear_feasible=0,integer_range_queries=0,
            scope='SevenphysicalMAJsingletons x all2600tripleswithreplacementfromfirst24sourceUdirections,<=oneoldstate.'),
        mixed_rank_problem=dict(shape=[rank['rank_problem']['rows'],rank['rank_problem']['cols']],
            image_rank=rank['rank_problem']['image_rank'],native_results=rank['rank_cases'],
            independent_proofs=enriched['independent_proofs'],symmetrizer_probe=enriched['symmetrizer_probe'],
            scope='NecessaryprojectedgeometryforTHISparentandTHISdifferenceU,witharbitrarycharacteristic-classstates. '
                  'NOTagloballowerboundonQUBOsizeorcountcomplexity.'),
        original_relaxed_point=enriched['original_relaxed_point'],
        enrichment_ranking=[dict(direction=r['direction'],rank_upper_bound=r['relaxed_point'].get('rank_upper_bound'),
            class_envelope_rank=r['class_envelope_rank'],mixed_image_rank=r['mixed_image_rank'],
            rank3_status=r.get('rank3_search',{}).get('status')) for r in enriched['enriched_spaces']],
        actual_integer_cases=[dict(direction=r['direction'],status=r['result']['status'],
            range_attempts=len(r['result']['attempts'])) for r in enriched['integer_cases']],
        no_overclaim='No65536leaf,linearcompiler,globalminimality,orannealersuccessclaim. '
            'NativeUNSATrequiresseparateproof. RelaxedmatrixpointsareNOTintegercountgadgets.',
        rounds=rounds)
    atomic_json(output,record)
    plan=dict(
        source='Use refreshed_count_source/load_source; catalog9a313..., frontierFP246d...,42ports/16384care rows. '
            'Historical admission and direction archive stay b752, never overwrite their epoch hashes.',
        resolved='Do not repeat the 18,200originalUfixed-three-paircases, the 2.667Mone/twocellreadoutcover, '
            'or originalUrank2/3/4native tests. Preserve independent-proof statuses exactly as recorded.',
        next='Use the actual enrichment ranking and proof outcomes, not coefficient polishing. '
            'If a relaxed low-rank enrichment has no valid count fit, its unresolved obligation is count labelability, '
            'not radix feasibility. If all one-direction enrichments remain high-rank, compare TWO independent '
            'source-guided enrichments (explicit13Dspace/13x28matrix, bounded batches) or replace the parent representation. '
            'Do not just increase the same SAT timeouts.',
        scalability='Appending states is not an O(r)compiler. The architectural target remains collective state retirement '
            'or a repeatable low-cost rechart; native or relaxed algebraic positives alone are insufficient.',
        failed_shortcut='The symmetrizer probe produced only the bound recorded; do not cite an absent rank lower bound. '
            '2382proof guard was an engineering failure, not infeasibility; 2384 is the repaired explicit proof profile.',
        publication='Catalog unchanged until independently verified useful leaf. Keep the42/Q8frontier and43/Q7variant; '
            'p43/p47lastpublishedgains remain L1only and are not new gains this turn.',
        safety='NEVER.80. Onlyauthorized.78/.111;5GiBhard/4GiBchild/no swap/twoCPUaffinity; '
            'aggregateownedcaps<=halfRAM. Goal remains active.')
    atomic_json(output.parent/'next_hypotheses.json',plan)
    print(json.dumps(dict(status='characteristic_rank_evidence_recorded',new_moduli=0,
        catalog_improvements=0,full_tests=rounds['2384']['tests']['full_regression.xml']['tests'],
        completed_rounds=list(rounds))))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
