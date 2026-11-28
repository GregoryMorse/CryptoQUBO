"""Record completed paid-state, held-out-prime and parent-lookahead evidence."""
from pathlib import Path
from itertools import combinations
import argparse
import json
import math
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


def scalar_section_dual(result):
    record=next(r for r in result['records'] if r['modulus']==53)
    chart=record['chart'];attempt=record['records'][0];proof=attempt['exact_farkas']
    n=chart['variables'];mod=chart['modulus'];care=attempt['care_words']
    features=lambda w:[*[w >> i&1 for i in range(n)],
        *[(w >> i&1)*(w >> j&1) for i,j in combinations(range(n),2)],1]
    decode=lambda w,side:(chart[side+'_offset']+sum(v*(w >> i&1) for i,v in enumerate(chart[side+'_weights'])))%mod
    total=[0]*(1+n+n*(n-1)//2);rhs=0;rows=[]
    for word,weight in proof['inequality_weights']:
        if type(weight) is not int or weight<0 or not 0<=word<1 << n:raise ValueError('invalid inequality witness')
        bound=int(decode(word,'left')*decode(word,'right')%mod!=1)
        total=[a+weight*b for a,b in zip(total,features(word))];rhs+=weight*bound
        rows.append(dict(word=word,weight=weight,kind='universal_semantic_gap',rhs=bound))
    for position,weight in proof['equality_weights']:
        word=care[position]
        if type(weight) is not int or decode(word,'left')*decode(word,'right')%mod!=1:
            raise ValueError('invalid selected-zero witness')
        total=[a+weight*b for a,b in zip(total,features(word))]
        rows.append(dict(word=word,weight=weight,kind='selected_zero',rhs=0))
    if any(total) or rhs!=proof['positive_rhs'] or rhs<=0:raise ValueError('independent scalar Farkas replay failed')
    return dict(modulus=mod,variables=n,left_offset=chart['left_offset'],right_offset=chart['right_offset'],
        left_weights=chart['left_weights'],right_weights=chart['right_weights'],rows=rows,
        exact_integer_contradiction=rhs,all_quadratic_coefficients_annihilated=True,
        scope='THISfixedselectedzerochart,ALLrealquadraticcoefficients. NOTANYalternativeunitwitnessesorotherdecoders.')


def run(output):
    base=ROOT/'research_results/compact_campaign_20261001'
    read=lambda r,name:json.loads((base/f'round{r}'/name).read_bytes())
    previous=read(2384,'turn_progress.json');protected=previous['protected_catalog_hashes']
    if protected!={name:sha(ROOT/'sat_qubo/data'/name) for name in protected}:raise ValueError('protected catalog changed')
    rounds={}
    for r in (2386,2388,2390,2392,2394,2396,2398):
        folder=base/f'round{r}';c=read(r,'campaign_summary.json');bad=[j for j in c['jobs'] if j['returncode']]
        failures={t.attrib['name'] for p in folder.glob('*.xml') for t in ET.parse(p).getroot().iter('testcase')
                  if t.find('failure') is not None}
        repaired=(r==2392 and len(bad)==1 and bad[0]['name']=='full_regression' and bad[0]['returncode']==1
            and failures=={'test_sixteen_variable_dense_oracle_keeps_feature_memory_bounded'})
        if c['status'] not in ('complete','complete_with_failed_jobs') or bad and not repaired:
            raise ValueError(f'campaign{r} incomplete or failed without documented repair')
        panels={p.name:tests(p) for p in folder.glob('*.xml')}
        if any(v[k] for v in panels.values() for k in ('errors','skipped')):
            raise ValueError('control or regression panel has errors/skips')
        if any(v['failures'] for v in panels.values()) and not repaired:raise ValueError('unresolved regression')
        rounds[str(r)]=dict(status=c['status'],jobs=c['jobs'],tests=panels,source_archive_sha256=sha(base/f'round{r}_source.tar'),
            peak_cgroup_bytes=c['peak_cgroup_bytes'],minimum_system_available_bytes=c['minimum_system_available_bytes'],
            affinity=c['affinity'],hard_RAM_bytes=int(c['limits']['memory.max']),swap_max=c['limits']['memory.swap.max'],
            final_memory_events=c['final_memory_events'],regression_guard_wording_repaired_in2394=repaired,
            files={p.name:sha(p) for p in folder.iterdir() if p.suffix in ('.json','.xml','.log','.tar')
                and p.name not in ('turn_progress.json','next_hypotheses.json','p53_fixed_section_exact_dual.json')})
    two=read(2386,'two_enrichment.json');paid=read(2388,'canonical_spans.json')
    primes=read(2390,'medium_primes.json');medium=read(2394,'medium_separators.json')
    any53=read(2396,'prime53_ANY.json');variant=read(2398,'variant_lookahead.json')
    for row in (two,paid,primes,medium,any53,variant):
        if row['source_catalog_sha256']!=EXPECTED:raise ValueError('source epoch mismatch')
        if row.get('useful_candidate') is not None or row.get('useful_candidates'):
            raise ValueError('positive candidate needs separate independent admission before unchanged-catalog ledger')
    if (not two['complete_finite_screen'] or len(two['space_screens'])!=591
            or len(two['deep_rank_cases'])!=24 or len(paid['cases'])!=9
            or any(r['result']['feasible_sums'] for r in paid['exact_basis_sum_censuses'])):
        raise ValueError('declared finite scopes not completed')
    dual=scalar_section_dual(medium)
    atomic_json(output.parent/'p53_fixed_section_exact_dual.json',dual)
    rank_points=[dict(enrichments=r['directions'],rank=t['rank'],factors=t['result']['wing_factors'])
        for r in two['deep_rank_cases'] for t in r.get('rank_searches',[]) if t['result'].get('wing_factors')]
    record=dict(goal_remains_active=True,previous_goal_turn_classification='progress',this_goal_turn_classification='progress',
        progress_detail='Exactcross-frameparentpointtransport;591two-enrichmentspaces;basis-sumlemma '
            'removesunpaidHloophole;directactual-costcanonicalsearch;held-outprime53/59coordinateproposals, '
            'fixedsectiondualandANYtest;fresh43-portvariantlookaheadwithreviewedgaugeundo.',
        new_moduli=0,improved_catalog_entries=0,variable_reductions=0,maxQ_reductions=0,
        protected_catalog_hashes=protected,current_frontier=previous['current_frontier'],
        two_enrichments=dict(canonical_spaces=591,raw_parent_pairs=595,all_transports_exact=True,
            deep_descent_cases=24,relaxed_rank4_points=rank_points,
            relaxed_rank4_points_are_NOT_integer_count_constructions=True),
        exact_basis_sum_exclusions=paid['exact_basis_sum_censuses'],
        canonical_actual_cost_cases=[dict(enrichments=r['enrichments'],rank=r['rank'],retained=r['retained'],
            zero_sum=r['zero_sum'],status=r['geometry']['status'],seconds=r['geometry']['seconds'],
            integer_status=None if r['integer_result'] is None else r['integer_result']['status']) for r in paid['cases']],
        held_out_prime_proposals=[dict(modulus=r['modulus'],source_variables=r['source_variables'],
            proposals=len(r['proposals']),best_proposed_variables=r['best_proposed_variables']) for r in primes['records']],
        prime53_fixed_section=dict(exact_scalar_dual='p53_fixed_section_exact_dual.json',contradiction=dual['exact_integer_contradiction'],
            scope=dual['scope'],ANY_status=None if any53['ANY_result'] is None else any53['ANY_result']['status'],
            ANY_numeric_status=None if any53['ANY_result'] is None else any53['ANY_result']['numeric_status']),
        prime59_LP_cases=[dict(variables=r['variables'],statuses=[v['feasibility_status'] for v in r['records']],
            soft_memory_gib=[v['solver_soft_memory_gib'] for v in r['records']]) for r in medium['records'] if r['modulus']==59],
        alternate_parent=dict(published_fingerprint=variant['published_variant_fingerprint'],
            raw_search_fingerprint=variant['source_fingerprint'],gauge_undone=variant['search_coordinate_gauge_removed'],
            variables=43,quadratic_care_rank=variant['quadratic_care_rank'],direct_old_bank=variant['direct_old_bank'],
            cases=[dict(kind=r['kind'],status=r['result']['status'],point=r['result']['point'] is not None) for r in variant['cases']]),
        no_overclaim='No65536leaforuniformcompiler. Rank4relaxedpointsdidnotpayrealstatecost. '
            'PrimecoordinateproposalsarenotQUBOs. p53fixedsectiondualdoesNOTexcludeANY. '
            'NativeUNSAT/timeoutsarenotglobalorindependentlycertifiednegatives.',rounds=rounds)
    atomic_json(output,record)
    plan=dict(
        source='Current9a313sharedcatalogandall10protectedhashesunchanged. Primary32768:42/Q8FP246d. '
            'Preserved43/Q7FPa8b8shares35-parent3832buthas7rootsandcoordinatecomplement207103852704; '
            'MUSTundo/transportgaugewithraw_variantbeforepadding35-parentforms. DoNOTsilentlyusepublishedports.',
        resolved='DoNOTrepeat591space/24descent,30fixedWbasis-sums,9paidcanonicalcases, '
            '53samefixedzeroLP,or43-parent1/2/3-newcaseswithsamemodelandbudgets. '
            'p59status9isTIME_LIMIT,paststatus17wasSOFTMEMLIMIT,noteitherinfeasible.',
        decisive_gap='FreeHrelaxationallowsunconstructedcharacteristicstates:rank4isnotan8headconstruction. '
            'Canonicalpairmodelnowchargesactualselectorsandcanvarythepairbasis. StillONLYparallel0..3counts.',
        next_architecture='Orderedcountcells: appendONEknownvalidcountheadz=bit1(S)fromtheactualoldcountbank, '
            'then searchone/twonewcountsthatmayUSEz,withtotalprefix+new+retained<=8. '
            'Thischangesgeometrytoacascade,notmoreparallelheads. Existingsequential_count_block_lift '
            'implementsone/two-bitblocksbutlegacyparent40/child48needsanEXPLICITstreamed16384/parent48/child64profile, '
            'typedproofandtests,beforepublishing. Firstdiscoverfull-careorderedintegercounts;donotassumecompilerproof.',
        prefix_context='Forverifiedparentcontextc andknowninteger0..3prefixf,appendz=(A*f)//2 toB; '
            'fresh_prepare_affineandFULLrange/minordivisibilitycheck. Useanexplicitsequential-prefixcontextbinding, '
            'notafakecatalogleaf/sourcefingerprint. Oldbankformsappend0;targetoriginalcarry. '
            'Unknowncountformsreferenceparent+prefix. No native2**44cube.',
        sequential_certificate='RootP(S-2z)staysgloballynonnegativeforALLintegerS. VerifyorderedSrangeonCOMPLETE '
            'parentzerochart,uniqueoutputs,polynomialbasisidentityandallchildunitpairs. Prefixcostalwayscharged. '
            'If finalaffinephaseusesprefix,itsdecoderroleiscarry(L=m,R=0);ifnot,anexplicitorbit '
            'twist(L=m,R=m)preservesproductbecausebothoperandsoddandchildfreeorbitindependent. '
            'ThisisNOTfreeinformation:recordinternalstate/orbit-twistaxesandtotalvariablestransparently.',
        prime_next='p53fixedzeroscontradiction546isexactbutallunitgroupsnonsingletonandANY30stimedout. '
            'p59fixed17-portchartsLP8stimedoutaftersoftmemoryrepair. Preferstreamed/lazyconstraintLP '
            'andexactFarkasunit-sectionBendersusingexistingsearch_dyadic_sat_lp_any/recoverfunctions; '
            'donotclaimnewprimesfromarithmeticproposals. Preservelegacy15canonical/16cube/default0.75GiBprofiles.',
        required_positive_gate='Everynewleafmustbeindependentlyinteger/care/coverage/typedproofauditedbefore '
            'publication. Preserveallfrontiervariantsandothercataloghashes;addJSON/TXTtogether. '
            'NoO(r),globalminimumorannealerclaimfromfinitecascadedpoints.',
        safety='Only.78/.111,NEVER.80.5GiBhard4GiBchildswap0twoCPUaffinity;aggregateownedcaps<=halfRAM. '
            'Sevennewcampaignsfinished/localandservermirror;goalactive.')
    atomic_json(output.parent/'next_hypotheses.json',plan)
    print(json.dumps(dict(status='paid_span_and_prime_transfer_progress_recorded',new_moduli=0,improvements=0,
        exact_fixed_section_contradiction=dual['exact_integer_contradiction'],full_tests=rounds['2398']['tests']['full_regression.xml']['tests'])))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
