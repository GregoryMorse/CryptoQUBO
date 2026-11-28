"""Bind this ANY-witness round's published gains, exact negatives and limits."""
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
import json
import sys
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.witness_orbit_refresh_source import EXPECTED,PRIME_FPS,CURRENT_FP,validate_current_catalog
from scripts.audit_mandatory_ANY_exclusions import audit_exclusion
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics


def run():
    validate_current_catalog();base=ROOT/'research_results/compact_campaign_20261001';out=base/'round2470/turn_progress.json'
    if out.exists():raise ValueError('fresh immutable ANY research progress ledger required')
    prior=json.loads((base/'round2452/turn_progress.json').read_bytes());oldhashes=prior['protected_catalog_hashes']
    hashes={name:sha(SHARED_CATALOG.with_name(name))for name in oldhashes}
    others={k:v for k,v in hashes.items()if k not in(SHARED_CATALOG.name,SHARED_CATALOG.with_suffix('.txt').name)}
    if others!={k:oldhashes[k]for k in others}:raise ValueError('one of eight unrelated catalogs changed')
    pub=json.loads((base/'round2464/publication.json').read_bytes());published=[]
    for m,cap in((59,98),(61,36)):
        point=compile_shared_inverse_leaf(m);low=compile_shared_inverse_leaf(m,coefficient_cap=cap)
        if inverse_leaf_fingerprint(point)!=PRIME_FPS[m]or(low['variables'],metrics(low)['maxQ'])!=(18,cap):
            raise ValueError('published default or lower-Q fallback changed')
        published.append(dict(modulus=m,physical_variables=point['variables'],auxiliary_bits=point['auxiliary_bits'],
            fingerprint=PRIME_FPS[m],metrics=metrics(point),complete_native_assignments=1<<point['variables'],
            native_zero_words=len(point['verification']['all_zero_words']),unit_pairs=point['verification']['unit_pairs'],
            lower_coefficient_option=dict(physical_variables=18,maxQ=cap),
            changed_unit_pair=point['complement_witness_orbit_mutation']['unit_pair']))
    proposals=json.loads((base/'round2450/collective.json').read_bytes())['proposals']
    any_source=json.loads((base/'round2458/ANY.json').read_bytes());any_audits=[]
    for row in any_source['mandatory_records']:
        if row['result']['status']=='ANY_decoder_excluded_by_mandatory_zero_conflict':
            chart=canonical_medium_chart(proposals[row['source_index']])
            any_audits.append(dict(source_index=row['source_index'],audit=audit_exclusion(chart,row['result'])))
    if len(any_audits)!=4:raise ValueError('four exact ANY decoder exclusions required')
    campaigns=[]
    for number in(2454,2456,2458,2460,2462,2464,2466,2468):
        path=base/f'round{number}/campaign_summary.json';r=json.loads(path.read_bytes())
        if(r['status']!='complete'or r['unstarted_jobs']or any(j['returncode']for j in r['jobs'])
                or r['limits']['memory.max']!=str(5*2**30)or r['limits']['memory.swap.max']!='0'
                or len(r['affinity'])>2 or 'oom_kill 0'not in r['final_memory_events']):
            raise ValueError('campaign incomplete, failed or outside the verified resource envelope')
        campaigns.append(dict(round=number,receipt_sha256=sha(path),peak_cgroup_bytes=r['peak_cgroup_bytes'],
            minimum_system_available_bytes=r['minimum_system_available_bytes'],affinity=r['affinity'],jobs=r['jobs'],
            hard_memory_bytes=5*2**30,child_address_space_bytes=r['child_address_space_bytes'],
            additional_swap_bytes=0,CPU_affinity_enforced=True,CPU_quota_enforced=False))
    ctx=(base/'round2466/unchanged_large_source.log').read_text()
    if 'UNCHANGED42_SOURCE 42 35 119 8192'not in ctx:raise ValueError('large dyadic proof did not replay in current epoch')
    suites=list(ET.parse(base/'round2468/full_regression.xml').getroot().iter('testsuite'))
    count=sum(int(s.get('tests',0))for s in suites)
    if count<1296 or any(int(s.get(k,0))for s in suites for k in('failures','errors','skipped')):
        raise ValueError('final complete compiler regression missing')
    census=json.loads((base/'round2454/witnesses.json').read_bytes());orbits=json.loads((base/'round2460/orbits.json').read_bytes())
    post=json.loads((base/'round2468/coordinates.json').read_bytes())
    sources={name:sha(base/name)for name in('round2454/witnesses.json','round2458/ANY.json','round2460/orbits.json',
        'round2460/ANY_audit.json','round2462/polish.json','round2464/admission.json','round2464/publication.json','round2468/coordinates.json')}
    report=dict(status='two_verified_prime_catalog_gains_from_alternate_witnesses_published',
        timestamp_UTC=datetime.now(timezone.utc).isoformat(),goal_remains_active=True,
        previous_goal_turn_classification='progress',this_goal_turn_classification='progress',
        protected_catalog_hashes=hashes,eight_other_catalog_hashes_unchanged=others,published_gains=published,
        new_shared_prime_moduli=[61],improved_existing_shared_moduli=[59],
        current_dyadic_frontier=dict(modulus=32768,physical_variables=42,maxQ=8,fingerprint=CURRENT_FP,
            original_35_port_parent_proof_replayed=True),
        witness_census=dict(measured_charts=census['charts_measured'],declared_charts=census['declared_charts'],
            all_measured=census['all_declared_charts_measured'],unique_exact_ANY_partitions=census['unique_ANY_partitions'],
            primary59_witnesses_per_unit_range=[11,68]),
        exact_ANY_exclusions=any_audits,
        soft_witness_search=dict(new_catalog_points=0,
            pre_fix_round2456_is_NOT_evidence_of_infeasibility=True,
            repaired_bug='EachobjectivepreferenceMUSThaveitsE(w)>=0rowinthepartialLPbeforeoptimization;otherwiseartificialunboundedness.',
            corrected_round2458_completed=True,failures_are_NOT_exclusions=True),
        seeded_orbit_search=dict(declared=orbits['declared_mutations'],tested=orbits['tested_mutations'],
            all_tested=orbits['all_declared_mutations_tested'],verified_private_frontier_points=len(orbits['verified_candidates']),
            successful_principle='ChangeBOTHbit-complementunitwitnesses,retaintheremainingverifiedsection;thenpolishONLYafterintegerfeasibility.'),
        post_ANY_coordinate_search=dict(declared=post['declared_unique_charts'],tested=post['tested_charts'],
            all_tested=post['all_declared_charts_tested'],verified_candidates=post['verified_candidates'],
            census_counts=[dict(modulus=p['modulus'],care_kind=p['care_kind'],care_rows=p['care_rows'],
                Boolean_forms=len(p['census']['forms']),new_unique_proposals=p['new_unique_proposals'])for p in post['parents']]),
        old_prime59_floor=dict(maxQ=154,scope='OLDfixedzerosectionONLY',still_valid=True,
            current_same_decoder_Q125_is_NOT_a_contradiction=True,global_coefficient_minimality_proved=False),
        source_proof_hashes=sources,final_regression_tests_passed=count,campaigns=campaigns,
        uniform_linear_compiler_proved=False,verified_65536_leaf_exists=False,
        asymptotic_lower_bound_proved=False,hardware_embedding_or_factoring_record_claimed=False)
    atomic_json(out,report)
    lines=['Verified ANY-witness campaign closeout',
        'Published59:17 physical variables,0 aux,Q125 (was17/Q154). Retained18/Q98 cap option.',
        'Published61:17 physical variables,0 aux,Q147. Retained18/Q36 cap option.',
        'Both received independent131072-state native/scalar audits and complete unit-target transport checks.',
        '59 changed only the selected complementary unit orbit21/38;61 used orbit13/48.',
        'Old59 fixed-section coefficient minimum154 remains true; it was never an ANY/global minimum.',
        f'Native witness census:{census["charts_measured"]} charts,{census["unique_ANY_partitions"]} exact ANY partitions.',
        'Four14-variable dyadic decoder charts now excluded for ALL zero-witness selections, with scalar full-native/Farkas replay.',
        'Repaired artificial partial-LP unboundedness; corrected broad soft search found no catalog gain.',
        f'Seeded orbit neighborhood:{orbits["tested_mutations"]}/{orbits["declared_mutations"]} mutations tested; not exhaustive.',
        f'Post-ANY coordinate test:{post["tested_charts"]}/{post["declared_unique_charts"]} sections,{len(post["verified_candidates"])} private verified candidates.',
        f'Final full compiler regression:{count} passed. Eight unrelated catalog files unchanged.',
        'Dyadic frontier unchanged:32768,42 variables,Q8. Original35-parent compositional proof replayed.',
        'Each campaign:5GiB hard memory,4GiB child address space,no additional swap,two-CPU affinity.',
        'Goal active: no uniform linear compiler, asymptotic lower bound, or annealer record established.']
    atomic_text(out.parent/'summary.txt','\n'.join(lines)+'\n');print('ANY_WITNESS_PROGRESS_CLOSED',sha(out),flush=True)


if __name__=='__main__':run()
