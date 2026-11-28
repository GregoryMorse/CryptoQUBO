"""Evidence ledger and exact finite-span rigidity replay for the next-width handoff."""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.count_mask_orbit import rank
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha


def tests(path):
    suites = list(ET.parse(path).getroot().iter('testsuite'))
    return {k:sum(int(s.get(k, 0)) for s in suites) for k in ('tests', 'failures', 'errors', 'skipped')}


def run(output):
    base = ROOT/'research_results/compact_campaign_20261001'
    read = lambda r, name: json.loads((base/f'round{r}'/name).read_bytes())
    finite = read(2342, 'finite.json')
    lookahead = read(2344, 'lookahead.json')
    if finite['useful_candidate'] or lookahead['useful_candidate']:
        raise ValueError('positive candidates require admission before a no-gain handoff')
    pub = read(2338, 'publication.json')
    folder = ROOT/'sat_qubo/data'
    protected = dict(pub['eight_other_catalog_hashes_unchanged'])
    protected.update(qubo_mod_n_eq_k_shared_decoders_json=pub['JSON_sha256'])
    protected.pop('qubo_mod_n_eq_k_shared_decoders_json')
    protected['qubo_mod_n_eq_k_shared_decoders.json'] = pub['JSON_sha256']
    protected['qubo_mod_n_eq_k_shared_decoders.txt'] = pub['TXT_sha256']
    if protected != {name:sha(folder/name) for name in protected}:
        raise ValueError('catalog changed during this finite geometry/profile round')
    # Independent small rank replay: all quadratic-refinement features of
    # the six basis masks are independent, and target Gram is exactly I6.
    p = finite['pure_span']
    by_word = {r['combination']:r for r in p['records']}
    diagonal = [by_word[1 << i]['code'] for i in range(6)]
    offdiag = [by_word[(1 << i)|(1 << j)]['code'] ^ diagonal[i] ^ diagonal[j]
               for i, j in combinations(range(6), 2)]
    target = 0
    for code in diagonal:
        target ^= code
    if rank([*diagonal, *offdiag]) != 21 or target != p['target_code']:
        raise ValueError('independent full-rank Gram-I6 premise failed')
    source_masks = read(2340, 'source_audit.json')['current_count_masks']
    known = set(source_masks)
    positive = {q['mask'] for q in finite['range_queries'] if q['result']['form'] is not None}
    rejected = {q['mask'] for q in finite['range_queries'] if q['result']['status'] == 'independently_certified_symbolic_range_core'}
    all_odd = {r['mask'] for r in p['records'] if r['mask'].bit_count()%2}
    if (not finite['range_grammar_complete'] or known | positive | rejected != all_odd
            or known & positive or (known | positive) & rejected or len(rejected) != 24):
        raise ValueError('complete odd-mask label census not independently certified')
    codes = {r['mask']:r['code'] for r in p['records']}
    legal = []
    for selected in combinations(sorted(known | positive), 6):
        value = 0
        for mask in selected:
            value ^= codes[mask]
        if value == target:
            legal.append(list(selected))
    if legal != [sorted(source_masks)]:
        raise ValueError('the claimed unique legal finite-span frame failed exhaustive replay')
    rigidity = dict(status='exact_six_mask_span_count_rigidity_verified', source_finite_sha256=sha(base/'round2342/finite.json'),
        physical_mask_dimension=6, quadratic_refinement_rank=21, target_Gram='I6',
        lower_bound=6, attained_count=6,
        proof='Injective21-featuremapforcesT^T*T=I6forANYcountmasksinthisspan. rank(T)>=6. '
              'At6rowsTissquareorthogonal,sorowsareodd. All32oddmaskscovered:6known+2valid+24RUPexcluded. '
              'AllC(8,6)=28remainingmasksetschecked;onlyoriginalbasisworks.',
        independently_RUP_certified_excluded_masks=24, positive_odd_masks=8,
        six_mask_subsets_checked=28, legal_frames=legal,
        scope='THISfixedsix-dimensionalcoefficientmaskspanandparallel0..3countbit1familyONLY. Notarbitraryphysicalmasks,otherparents,cascadedcells,orallQUBOs.')
    atomic_json(output.parent/'finite_span_rigidity.json', rigidity)
    rounds = {}
    for r in (2342, 2344):
        d = base/f'round{r}'
        c = read(r, 'campaign_summary.json')
        if (c['status'] != 'complete' or int(c['limits']['memory.max']) != 5368709120
                or str(c['limits']['memory.swap.max']) != '0' or c['affinity'] != [126,127]
                or 'oom_kill 0' not in c['final_memory_events']):
            raise ValueError('completed strict resource envelope required')
        rounds[str(r)] = dict(status=c['status'], jobs=c['jobs'], source_snapshot_sha256=sha(d/'source_snapshot.tar'),
            tests={x.name:tests(x) for x in d.glob('*.xml')}, peak_cgroup_bytes=c['peak_cgroup_bytes'],
            minimum_available_host_bytes=c['minimum_system_available_bytes'],
            RAM_max_bytes=c['limits']['memory.max'], swap_max_bytes=c['limits']['memory.swap.max'],
            actual_CPU_affinity=c['affinity'], final_memory_events=c['final_memory_events'])
    if any(tests(base/'round2344/full_regression.xml')[k] for k in ('failures','errors','skipped')):
        raise ValueError('clean final compiler regression required')
    progress = dict(goal_remains_active=True,
        previous_goal_turn_classification='progress:published42/Q8/286nnzvariant,finite32-framegeometrysource,andclarifiedasymptotic-vs-variable-countdistinction',
        this_goal_turn_classification='progress:exactrestrictedminimum/rigidity,24independentrangelabelproofs,andfresh65536nextcarryeligibilityon42/43parentcharts. NOnewcatalogentry.',
        new_moduli=0, improved_catalog_entries=0, variable_reductions=0,
        protected_catalog_hashes=protected,
        current_frontier=dict(modulus=32768,variables=42,auxiliary_bits=0,maxQ=8,nnz=286,edges=248,L1=763,
                              lower_Q43_variable_variant_preserved=True),
        finite_span_rigidity=rigidity,
        finite_geometry=dict(seconds=finite['geometry_seconds'], pure_span_minimum=6, existing_bank_plus_odd_span_minimum=6,
            original_bank_forms=119, verified_pool_forms=finite['verified_positive_cover']['forms'],
            verified_pool_generators=finite['verified_positive_cover']['generators'], verified_pool_rank=19,
            new_labelable_masks=sorted(positive), new_independent_directions=2,
            target_closure_absent_until_matching_new_directions_are_discovered=True),
        range_proofs=dict(complete_26_mask_grammar=True, independently_RUP_verified=24,
            minimized_core_widths=sorted(q['result']['core_width'] for q in finite['range_queries'] if q['result'].get('core')),
            note='Proofcompressionmostlyremovedignoreddeletions,notbootstrapclauses. Allnovelstepsstillchecked.'),
        next_width_profiles=lookahead['baseline_profiles'],
        lookahead_status=lookahead['status'], matched_companion_search_SKIPPED_because_existing_parents_are_eligible=True,
        existing_constructor_and_native_cube_guards_UNCHANGED=True,
        actual_next65536_leaf_NOT_constructed=True,
        latest_regression=tests(base/'round2344/full_regression.xml'), rounds=rounds,
        catalog_scope='Overlappingaffinesharedinverseleafcores;notdisjointL/R. No factor-range/COPY/embedding costs included.',
        uniform_linear_compiler_proved=False, all_source_snapshots_and_results_retrieved_locally=True)
    atomic_json(output, progress)
    atomic_json(output.parent/'next_hypotheses.json', dict(
        first='2342/2344terminal,alllocal,1074testsPASS,catalogunchangedB752...42/Q8/286. Nextrealfrontieris65536,notmorererunsinsideclosedcurrent6-maskspan.',
        critical_positive='Current42andprevious42areeligibleforquadraticnextcarry:16384rows,43affinerank,463totaldegree<=2rank=>420quadraticquotientrank. Preserved43/Q7alsoeligible:44affinerank,469totalrank. TheseareNECESSARYgeometrypositives,NOTdiscoveredcountformsorcompiled65536QUBOs.',
        correct_source='scripts/variant_count_source.load()returns35-parentchartfortheCURRENT32768construction. ItdoesNOTreturnthe42-variable32768chartfornext65536lift. Buildnewnext-widthcontextfromcompile_shared_inverse_leaf(32768)andfreshtypedcomplete16384zeros. Neverconfusethesetwolevels.',
        next_implementation='Createexplicitboundedstreamedcountcontextandproofpathforparent42/care16384,nextmod65536,expectedchild49/50if6/7countheadswork. Preserveolddefaultguards. Memorybudgetsaremodest:42physicalcolumns+861packedpairsat16384bits,not2**42cube. Reuseexactminorstreaming4096-rowselector;verifyDandintegerdivisibility.',
        old_guard_map='quaternary_carry_fit.data<=8192rows;one_new_count_geometry<=40vars/8192rows;symbolic_count_range_oracle<=8192rows;general_count_dyadic_liftparent<=40,m<=16384,child<=48;zero_chart_dyadic_lift.chartsameplus8192zeros;affine_port_lift_certificatechild<=48,m<=32768. Existingfull-native-cubeguard24MUSTremain. Addseparateboundedstreamedprofile/formatwithself-containedproof,notblindbounddeletions.',
        proof_extension='PositiveIRcoefficientsaregenericandhavea4millioncontributionbudget. NewtypedstreamedGeneralCountformatcanfreshlyverifyparent42,checkall16384countrows,uniquelyextendto32768childunitpairs,andcomparepolynomialon<=2081quadraticbasispointsforchild<=64. BoundproofdepthandRAM;addmutation/large-proofAPItests. Newgaugecensusmuststream32768zerosifneeded;oldzero_word_gauge_choicehas48var/16384rowguard.',
        initial_next_width_search='Liftold119countformsand239Booleanreadoutsto42coordinatesbyappending7zeros;addnewrootlowBooleanreadoutsS-2z. Firstcheckcarrycomplementdeltaandnormrequirements,ratherthanassumingodd-only. Prepared42targetisknownquadratic,butinteger0..3labelabilitystillrequired. Try1/2/3newcountheadsplusretainedbankwithin6/7totalheadsusingtheproductivepersistent symbolic range oracle.',
        closed_family='Exact6Dmaskspanminimum6anduniquelegal6-maskbasisprovedbyinjective21-featureGrammap+28valid-row-subsetchecks+24RUPexclusions. Evenmaskscannotgiveanother6-rowfactorofI6. No41resultpossibleINSIDEthisspan;NOglobal41lowerbound. All119bank+32oddspanhypotheticalgeometryalsomin6.',
        retained_alternative='Twonewvalidmasks67186798,83972249expandold17syndromespaceindependentlyto19andcannotaloneparticipateintargetcovers. Ifneednew35-parentcharts,matchoneorbothwithONEunknowncountand4or3oldcounts,respectively,toform6chargedoutputs. Controller2344containsroute,butskippeditbecausecurrent42alreadyeligibleforward.',
        no_overclaim='Noall-widthlinearrecurrence,globalQUBOminimum,new65536catalogleaf,orhardwarefactoringclaim. NativeSATandQUBOoptimaltargetarenotdeterminedbydeterministicmultiplicationrunning-timebounds.',
        safety='Only.78/.111,NEVER.80.5GiBhard,4GiBchild,swap0,2CPUaffinity,aggregateRAMchecks. Allservicescurrentlyterminal. Keepgoalactive.'))
    print('SPAN_LOOKAHEAD_LEDGER', len(rejected), len(legal), lookahead['status'])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output.resolve())
