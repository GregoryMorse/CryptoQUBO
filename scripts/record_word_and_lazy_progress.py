"""Source-bound ledger for word cells, exact ANY cuts and lazy LP evidence."""
from pathlib import Path
from itertools import combinations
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


def scalar_ray(chart,proof):
    n=chart['variables'];m=chart['modulus'];total=[0]*(1+n*(n+1)//2);rhs=0
    def features(word):
        if type(word) is not int or not 0<=word<1 << n:raise ValueError('bounded literal original cube word required')
        b=[word >> i&1 for i in range(n)]
        return [*b,*[b[i]*b[j] for i,j in combinations(range(n),2)],1]
    def valid(word):
        x,y=[(chart[s+'_offset']+sum(v*(word >> i&1) for i,v in enumerate(chart[s+'_weights'])))%m for s in ('left','right')]
        return x*y%m==1
    for word,weight in zip(proof['gap_rows'],proof['gap_weights']):
        if type(weight) is not int or weight<=0:raise ValueError('positive exact gap weight required')
        total=[a+weight*b for a,b in zip(total,features(word))];rhs+=weight*int(not valid(word))
    for word,weight in zip(proof['zero_rows'],proof['zero_weights']):
        if type(weight) is not int or not weight or not valid(word):raise ValueError('exact valid-zero row multiplier required')
        total=[a+weight*b for a,b in zip(total,features(word))]
    if any(total) or rhs<=0 or rhs!=proof['strict_integer_contradiction']:
        raise ValueError('independent scalar original-feature Farkas replay failed')
    return dict(strict_integer_contradiction=rhs,positive_gap_rows=len(proof['gap_rows']),
        signed_zero_rows=len(proof['zero_rows']),all_scalar_quadratic_coefficients_annihilated=True,
        decoder_arithmetic_replayed_without_producer_feature_matrix=True)


def tests(path):
    ss=list(ET.parse(path).getroot().iter('testsuite'))
    return {k:sum(int(s.get(k,0)) for s in ss) for k in ('tests','errors','failures','skipped')}


def run(output):
    base=ROOT/'research_results/compact_campaign_20261001';read=lambda r,n:json.loads((base/f'round{r}'/n).read_bytes())
    protected=read(2408,'turn_progress.json')['protected_catalog_hashes']
    if protected!={name:sha(ROOT/'sat_qubo/data'/name) for name in protected}:raise ValueError('catalog change needs admission, not an unchanged ledger')
    rounds={}
    for r,count in ((2410,1234),(2412,1235),(2414,1235),(2416,1235),(2418,1237),(2420,1239),(2422,1240),(2424,1240),(2426,1242)):
        folder=base/f'round{r}';c=read(r,'campaign_summary.json');panels={p.name:tests(p) for p in folder.glob('*.xml')}
        if (c['status']!='complete' or any(j['returncode'] for j in c['jobs'])
                or panels['full_regression.xml']['tests']!=count
                or any(p[k] for p in panels.values() for k in ('errors','failures','skipped'))):
            raise ValueError(f'round{r} unfinished or regression/control failure')
        if (int(c['limits']['memory.max'])!=5*(1 << 30) or c['limits']['memory.swap.max']!='0'
                or c['child_address_space_bytes']!=4*(1 << 30) or len(c['affinity'])!=2
                or 'oom 0' not in c['final_memory_events'] or 'oom_kill 0' not in c['final_memory_events']):
            raise ValueError('strict campaign safety evidence changed')
        rounds[str(r)]=dict(status=c['status'],jobs=c['jobs'],tests=panels,
            source_archive_sha256=sha(base/f'round{r}_source.tar'),peak_cgroup_bytes=c['peak_cgroup_bytes'],
            minimum_system_available_bytes=c['minimum_system_available_bytes'],affinity=c['affinity'],
            hard_RAM_bytes=int(c['limits']['memory.max']),child_address_space_bytes=c['child_address_space_bytes'],
            campaign_swap_max=c['limits']['memory.swap.max'],final_memory_events=c['final_memory_events'],
            CPU_quota_NOT_claimed_when_controller_absent=c['limits']['cpu.max'] is None,
            files={p.name:sha(p) for p in folder.iterdir() if p.suffix in ('.json','.xml','.log','.tar','.drup')
                and p.name not in ('turn_progress.json','next_hypotheses.json','prime59_scalar_certificates.json')})
    word=read(2410,'word_prefix.json');any53=read(2412,'prime53_ANY.json');face=read(2414,'prime53_zero_faces.json')
    eight=read(2416,'unrestricted_eight.json');lazy=read(2418,'lazy59.json');pair=read(2420,'two_words.json')
    oldany=read(2422,'lazy59_ANY.json');tail=read(2424,'two_words.json');newany=read(2426,'lazy59_ANY.json')
    for result in (word,any53,face,eight,lazy,pair,oldany,tail,newany):
        if result['source_catalog_sha256']!=EXPECTED:raise ValueError('source epoch changed')
        if result.get('useful_candidate') is not None or result.get('useful_candidates'):
            raise ValueError('positive candidate requires separate independent admission first')
    if (not word['direct_scan_complete'] or word['distinct_forms_tested']!=167552
            or not word['complete_suffix_portfolio'] or not tail['complete_mixed_word2_word3_scan']
            or tail['word3_forms']!=167552 or not tail['complete_two_word2_scan']):
        raise ValueError('declared complete word grammars not exhausted')
    prime59=[]
    for r in lazy['records']:
        if r['exact_farkas'] is None or not set(r['exact_farkas']['zero_rows'])<=set(r['care_words']):
            raise ValueError('fixed-section proof lost actual selected zeros')
        prime59.append(dict(chart=r['chart'],care_words=r['care_words'],proof=r['exact_farkas'],
            independent_scalar_replay=scalar_ray(r['chart'],r['exact_farkas']),seconds=r['seconds'],LP_rows=r['final_LP_rows']))
    atomic_json(output.parent/'prime59_scalar_certificates.json',dict(
        source_sha256=sha(base/'round2418/lazy59.json'),records=prime59,
        scope='THREEfixedone-per-unitsectionsONLY. OtherANYrepresentativesNOTexcluded.'))
    p53audits=[scalar_ray(any53['chart'],r['proof']) for r in any53['result']['learned_conflicts']]
    p59audits=[]
    for result,old in zip(newany['records'],lazy['records']):
        p59audits.append([scalar_ray(old['chart'],r['proof']) for r in result['learned_conflicts']])
    census=lambda records,key:dict(Counter(r[key] for r in records))
    record=dict(goal_remains_active=True,previous_goal_turn_classification='progress',this_goal_turn_classification='progress',
        progress_detail='Explicitthree-outputwordcompiler;167552signedwordforms;exact2+2and2+3wordjoins; '
            'unrestricted5..8NEWrootprofile;ANYexact-cutandfeasible-faceexperiments; '
            'subsecondstreamedLPproves3previouslytimed-out59fixedsections; '
            'repairactual128supportproofbottleneckusingexplicit160profileand130supportcontrol.',
        protected_catalog_hashes=protected,new_moduli=0,improved_catalog_entries=0,
        current_frontier=dict(modulus=32768,variables=42,maxQ=8,auxiliary_bits=0,fingerprint=CURRENT_FP),
        verified_65536_leaf_exists=False,uniform_linear_compiler_proved=False,
        three_output_word=dict(forms=167552,complete_direct_screen=True,
            no_single_word_target_even_with_unbounded_old_span=word['direct_target_in_word_plus_old_span']==0,
            suffix_native_cases=len(word['suffix_cases']),all_states_charged=True,
            legacy_one_two_output_proof_format_NOT_widened=True),
        two_word_join=dict(word2_forms=tail['word2_forms'],exact_word2_records=tail['exact_word2_table_records'],
            exact_outside_buckets=tail['exact_outside_buckets'],mixed_word3_forms=tail['word3_forms'],
            mixed_word3_mode_queries=tail['word3_records_queried'],complete_mixed_finite_scan=True,
            continuation_skipped_previously_tested_forms=tail['already_tested_word3_prefix'],
            every_inside_syndrome_preserved_and_original_truth_NOT_hashed=True,
            scope=tail['scope']),
        unrestricted_eight_head_cases=[dict(new=r['new_count_outputs'],retained=r['retained_limit'],
            status=r['geometry']['status'],range_attempts=len(r['geometry']['attempts'])) for r in eight['cases']],
        prime53=dict(exact_Benders_conflicts_independently_scalar_replayed=len(p53audits),
            Benders_status=any53['result']['status'],feasible_face_status=face['result']['status'],
            feasible_face_best_unit_groups=face['result']['best_covered_unit_groups'],unit_groups=52,
            no_positive_or_global_ANY_negative=True),
        prime59_fixed_sections=[dict(seconds=r['seconds'],LP_rows=r['LP_rows'],
            scalar_replay=r['independent_scalar_replay']) for r in prime59],
        prime59_ANY_before_repair=[dict(status=r['status'],iterations=r['iterations_completed'],
            subproblem_statuses=[s['status'] for s in r['iterations']]) for r in oldany['records']],
        prime59_ANY_after_explicit160_repair=[dict(status=r['status'],iterations=r['iterations_completed'],
            exact_conflicts_scalar_replayed=len(a),recovery_methods=census(r['learned_conflicts'],'source'),
            exact_medium160_recovered=sum(t['proof'].get('recovery_method')=='explicit_medium160_integer_support_kernel'
                for t in r['learned_conflicts'])) for r,a in zip(newany['records'],p59audits)],
        no_overclaim='No65536leaforuniformcompiler. ExactwordnegativesONLYdeclaredfinitegrammars. '
            'NativeUNSATandtimeoutsarenotglobalbounds. Prime59fixedsectionproofsdoNOTexcludeANY. '
            'Feasible-facepartialcoverageisNOTacatalogentry.',rounds=rounds)
    atomic_json(output,record)
    plan=dict(source_catalog_sha256=EXPECTED,source_fingerprint=CURRENT_FP,
        resolved='DoNOTrepeat167552singlewords,full2+2/2+3joins,53dense39cuts/64faceiterations, '
            'or59same3fixedsections. Theircertificatesandscopesarelocal. '
            '5..8unrestrictednativegeometry18stimedoutwithoutmasks:unresolved,NOTUNSAT.',
        actual_new_accelerator='Lazyfull-cubeLPseparationresolved3fixed17-port59sectionsin0.827/1.084/1.497s. '
            'Thisisfastunboundedfeasibilityfiltering,notcoefficientcapping. '
            'Explicit160supportkernelrepairsproofrecovery,notLPfeasibility. Keepold128supportguards.',
        constructor_gap='Sumsof<=3priorcountforms,evenTWOmulti-outputwordcellswithtotal<=8heads, '
            'didnotproduce65536. ThisdoesNOTexcludeotherwordforms,non-countrelationcellsorotherparents. '
            'Newarchitecturemustchangeoneofthose,notmerelyrunthesamegrammaragain.',
        next_candidate_routes=['Orderedlookaheadonpreserved43/Q7parentwithactualgaugeundoanditsOWNfreshprefixbank.',
            'UsefastlazyANYtoevaluateNEWradix/coordinateproposals;doNOTgrindthesamebad59chartblindly.',
            'A2xthree-outputwordjoinisnotcoveredby2+2/2+3,butrequiresanexplicitboundedmemoryMITMprofile; '
            'firsttestfullbankspan/momentdualbeforereservinggigabytes.',
            'Replace/retireparentstateswithgeneralMULTI-outputrelationcellsratherthanaddonlycountroots.'],
        positive_gate='Independentintegerraw-cubeorportabletypedproofadmissionbeforepublishingJSON+TXT. '
            'Noasymptotic,globalminimum,annealerorDAGalgorithmclaimfromfiniteleaves.',
        safety='Only.78/.111;NEVER.80.5GiBhard4GiBchildswap0twoCPUaffinity;aggregatecaps<=halfhost. '
            'Noactivejobmaybededucedfromafilename:checksystemdhandle. Goalactiveandincomplete.')
    atomic_json(output.parent/'next_hypotheses.json',plan)
    print(json.dumps(dict(status='word_and_lazy_progress_recorded',new_entries=0,
        full_tests=rounds['2426']['tests']['full_regression.xml']['tests'],
        exact59_fixed_sections=3,scalar_replayed_53_conflicts=len(p53audits),
        scalar_replayed_59_conflicts=list(map(len,p59audits)))))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
