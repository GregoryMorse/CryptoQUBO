"""Replay finite root-frontier evidence and update its research ledger.

This is a closeout of finite experiments,not an all-width compiler proof.
It does not modify any modular catalog. Existing immutable proof artifacts
remain unchanged; the generated report names both improvements and failures.
"""
from pathlib import Path
import argparse,hashlib,json,sys,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.certify_counted_core_coefficient_bound import replay as replay_bound
from scripts.generate_qubo_mod_cache import cache_entry_score
from sat_qubo.modular_cache import load_modular_cache

D=ROOT/'research_results/compact_campaign_20261001'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())


def run():
    target=D/'round746_782_progress.json';text_target=target.with_suffix('.txt')
    latest=D/'round776/catalog_after_port_saving.json'
    live=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json'
    if sha(latest)!=sha(live):raise ValueError('live catalog changed after this reviewed finite snapshot')
    main=load_modular_cache(latest);before=load_modular_cache(D/'round744/catalog_after_40Q34.json')
    keys={(4096,1,False),(8192,1,False)}
    if {k:v for k,v in main.items()if k not in keys}!={k:v for k,v in before.items()if k not in keys}:
        raise ValueError('unreviewed unrelated catalog changes')
    gains=[]
    for m,count,cap,proof_name,promotion_name in (
            (4096,35,7,'round775/proof4096_35Q7.json','round776/promotion4096_35Q7.json'),
            (8192,39,26,'round767/proof39Q26.json','round768/promotion39Q26.json')):
        p=D/proof_name;proof=read(p);promotion=read(D/promotion_name)
        if (proof['status']!='complete_integer_leaf_independently_verified'
                or promotion['proof_sha256']!=sha(p)
                or cache_entry_score(main[m,1,False])[:3]!=(count,0,cap)
                or cache_entry_score(main[m,1,False])>=cache_entry_score(before[m,1,False])):
            raise ValueError('latest useful point not bound to its reviewed proof')
        gains.append(dict(modulus=m,k=1,variables=count,auxiliaries=0,**proof['metrics'],
            previous_score=cache_entry_score(before[m,1,False]),proof=proof_name,proof_sha256=sha(p),
            promotion=promotion_name,complete_native_integer_assignments_per_order=proof['native_audit']['assignments'],
            independently_reversed_cube_replayed=proof['native_audit']['assignments']==proof['reversed_audit']['assignments'],
            full_unit_pairs=m//2,all_COPY_and_offset_ports_counted=proof['all_COPY_and_offset_ports_counted'],
            coefficient_global_optimality_NOT_claimed=True))
    companions=read(D/'round776/promotion4096_35Q7.json')['companion_catalog_hashes']
    for name,digest in companions.items():
        if sha(ROOT/'sat_qubo/data'/name)!=digest:raise ValueError('companion catalog changed')
    negatives=[]
    for folder,pattern,expected in (('round758','case*.json',71),('round761','case*.json',50),('round766','case34_*.json',4)):
        paths=sorted((D/folder).glob(pattern))
        if len(paths)!=expected:raise ValueError('incomplete negative-certificate batch')
        for p in paths:
            r=read(p);source=ROOT/r['source']
            if r['status']!='exact_fixed_teacher_infeasible' or sha(source)!=r['source_sha256']:
                raise ValueError('negative certificate source binding failed')
            audit=replay_farkas(r['case'],r['exact_proof'])
            negatives.append(dict(file=p.relative_to(D).as_posix(),source_sha256=r['source_sha256'],replay=audit))
    lower=replay_bound(read(D/'round767/bound39.json'))
    if lower['integer_maxQ_lower_bound']!=18:raise ValueError('fixed-chart lower proof changed')
    resources=[];failed_jobs=[]
    for number in range(746,782):
        p=D/f'round{number}/campaign_summary.json'
        if not p.exists():continue
        r=read(p);limits=r['limits'];caps=r['concurrent_owned_memory_caps']
        if (r['status'] not in ('complete','complete_with_failed_jobs') or r['unstarted_jobs'] or str(limits['memory.swap.max'])!='0'
                or 'oom_kill 0' not in r['final_memory_events']):
            raise ValueError(f'nonterminal or unsafe campaign summary:{p}')
        aggregate=sum(map(int,caps.values()))
        if aggregate>134909212672 or len(r['affinity'])>64:raise ValueError('server half-resource rule exceeded')
        resources.append(dict(round=number,hard_RAM_bytes=int(limits['memory.max']),aggregate_owned_hard_RAM_bytes=aggregate,
            sampled_peak_cgroup_bytes=r['peak_cgroup_bytes'],CPU_affinity_count=len(r['affinity']),
            minimum_system_available_bytes=r['minimum_system_available_bytes'],swap_limit_bytes=0,OOM_kills=0))
        for job in r['jobs']:
            if job['returncode']:failed_jobs.append(dict(round=number,**job))
    xml=ET.parse(D/'round782/local_regression.xml').getroot()
    suites=list(xml.iter('testsuite'));local={k:sum(int(s.attrib.get(k,0))for s in suites)for k in ('tests','failures','errors','skipped')}
    if local['failures'] or local['errors']:raise ValueError('local regression not green')
    native_log=(D/'round781/licensed_explicit_snapshot_regression.log').read_text()
    if '54 passed, 1 deselected' not in native_log:raise ValueError('licensed native regression not green')
    cofactor=read(D/'round778/root_cofactors.json')
    beams=[read(p)for p in sorted((D/'round780').glob('residual*.json'))]
    report=dict(format='cryptoqubo.complete-root-frontier-closeout.v1',date='2026-10-24',goal_status='active',
        public_catalog_gains=gains,new_moduli=0,catalog_entries=len(main),
        unrelated_entries_preserved=len(main)-len(keys),main_catalog_sha256=sha(live),
        explicit_native_catalog_snapshot='round776/catalog_after_port_saving.json',
        strict_maxQ2_frontier_advanced=False,strict_and_shared_catalog_hashes_unchanged=companions,
        authoritative_dyadic_frontier={str(m):cache_entry_score(main[m,1,False])for m in (128,256,512,1024,2048,4096,8192)},
        complete_integer_affine_root_census={str(m):dict(roots=read(D/file)['root_count'],seconds=read(D/file)['seconds'],
            proof=file,scope=read(D/file)['completeness_scope'])for m,file in (
            (4096,'round764/all_roots4096.json'),(8192,'round753/all_roots.json'))},
        new8192_roots_beyond_transported_old_pool=52,
        root_census_is_exponential_NOT_polynomial_time=True,
        complete_pair_coordinate_grammar=dict(
            source8192_roots=392,arithmetic39_port_geometries=82,nonretiring39_port_geometries=11,
            retiring39_port_teachers_exactly_excluded=71,
            strict38_port_geometries_in_11_transported_charts=50,all50_retiring_teachers_exactly_excluded=True,
            source4096_roots=262,arithmetic34_port_geometries=4,all4_teachers_exactly_excluded=True,
            arithmetic35_port_geometries=1944,materialized_and_numeric_screened35_port_geometries=252,
            all1944_not_optimized=True,negative_scope='Fixed required teachers and explicit one/two integer-affine-root unimodular coordinate grammars only'),
        exact_negative_teacher_replays=negatives,
        fixed39_chart_coefficient_interval=dict(lower=18,verified_upper=26,lower_proof='round767/bound39.json',
            replay=lower,scope='Required39-port chart plus canonical COPY/offset split only',
            finite_cap18_and20_integer_searches_timed_out_NOT_infeasible=True,global_maxQ_optimum_NOT_claimed=True),
        positive_gate_composition=dict(implementation='compiler/affine_root_qubo.py',
            formula='t=sum(integer-affine Boolean care inputs)-2y; P=t(t-1)/2',
            two_inputs='AND2',three_inputs='MAJ3',globally_nonnegative_on_all_integer_inputs=True,
            parent_multiplier_required=1,input_roots_allocate_no_new_states=True,
            assembled_coefficient_or_sparsity_bound_NOT_automatic=True),
        arithmetic_cofactors=dict(proof='round778/root_cofactors.json',
            counts=cofactor['counts'],affine_quotient_lift_counts=cofactor['affine_quotient_lift_counts'],
            only_functional_identities_NOT_state_history_compression=True),
        next_width_parallel_root_gate_scope=dict(complete_one_two_scan='round770/full_root_next_carry.json',
            root_functions=393,triples=10039316,no_one_two_match_in_this_grammar=True,
            three_gate_shortlist_is_NOT_exhaustive=True,
            residual_beam_artifacts=[f'round780/{p.name}'for p in sorted((D/'round780').glob('residual*.json'))],
            residual_beam_statuses=[r['status']for r in beams],
            residual_rank_sequence_in_explored_beams=[10,8,6],
            no_general_QUBO_or_rank_lower_bound_inferred=True),
        regressions=dict(local=local,local_junit='round782/local_regression.xml',
            native='54 passed,1 deselected;all licensed Gurobi controls passed',
            native_live_companion_check_excluded_because_DEFAULT_is_intentionally_stale=True,
            native_artifact='round781/licensed_explicit_snapshot_regression.log'),
        failures_not_hidden=failed_jobs,
        failure_corrections=dict(round752='Old512-care minor guard;streaming selector fixed and1024-care unit passes;superseded by complete Walsh census',
            round755='Unsupported positional CLI arguments;corrected constructor batch756',
            round765='Inner coefficient-bound guard still16;both guards extended to64;exact cap17 proof replayed767',
            round779='Native DEFAULT companion hash is intentionally stale;separated live-local assertion from immutable tests;corrected native781'),
        server_resource_audits=resources,
        maximum_aggregate_owned_hard_RAM_bytes=max(r['aggregate_owned_hard_RAM_bytes']for r in resources),
        maximum_sampled_cgroup_bytes=max(r['sampled_peak_cgroup_bytes']for r in resources),
        minimum_observed_system_available_bytes=min(r['minimum_system_available_bytes']for r in resources),
        maximum_per_campaign_CPU_affinity_count=max(r['CPU_affinity_count']for r in resources),
        all_owned_jobs_terminal_and_results_retrieved=True,forbidden_server80_never_used=True,
        native_state_history=dict(source4096=20,source8192=25,history_replacement_NOT_achieved=True),
        uniform_linear_sparse_bounded_coefficient_compiler_proved=False,
        target_6r_minus_C_is_conjecture_NOT_finite_fit_theorem=True,new16384_leaf_constructed=False,
        next_priority='Replace nonlinear residual/state history collectively,not repeat complete fixed integer-affine-root scans. A six-net-port inductive step still needs a width-independent invariant with coefficient and edge accounting. Root-aware composition now avoids a parent multiplier,but does not prove such a step.')
    atomic_json(target,report)
    text_target.write_text('\n'.join([
        'FINITE ROOT-FRONTIER CLOSEOUT -- 2026-10-24','',
        '4096 k=1:35 variables,0 auxiliaries,max|Q|=7,153 NNZ,119 couplers,L1=408.',
        '8192 k=1:39 variables,0 auxiliaries,max|Q|=26,274 NNZ,236 couplers,L1=2437.',
        'Both published with independent native/reversed integer cubes and all unit pairs.',
        '117 catalog entries;115 unrelated keys preserved;strict maxQ2/shared JSON unchanged.',
        'Lower-coefficient older alternatives remain archived;these are variable-first improvements.',
        '',
        'Complete finite Boolean integer-affine root census:262 at4096;392 at8192.',
        'Exact Walsh enumeration takes0.31s/2.82s here,but has exponential asymptotic storage.',
        '125 fixed-teacher exclusions independently replayed;NOT global leaf lower bounds.',
        'Fixed39 chart/canonical COPY coefficient interval18..26;NOT globally optimal26.',
        '',
        'Positive gate rule:t=sum(U)-2y,P=t(t-1)/2>=0 for integer inputs.',
        'AND2/Maj3 care gates need only their output state and no parent penalty multiplier.',
        'This does not automatically bound accumulated coefficients,edges,or native history.',
        '28 child roots have a one-Maj arithmetic cofactor identity modulo parent affine terms.',
        'Complete parallel one/two-root-gate scan and finite residual beam found no next carry.',
        'Beam rank10->8->6 is a heuristic observation,not an impossibility certificate.',
        '',
        'No uniform6r-C compiler,no16384 leaf,no new strict maxQ2 frontier,no hardware success claim.',
        'Goal ACTIVE:the native20/25-state history still needs collective replacement.',
        f'Local tests:{local};native54 passed,1 intentionally deselected live-DEFAULT test.',
        'All bounded native jobs finished and artifacts retrieved;swap disabled,no OOM kills.',
        'Known failed batches and corrections are retained in the JSON closeout.',
    ])+'\n')
    ledger_path=D/'campaign_ledger.json';ledger=read(ledger_path)
    ledger.update(last_updated='2026-10-24',latest_research_progress_artifact=target.name,
        latest_explicit_native_catalog_snapshot='round776/catalog_after_port_saving.json',
        latest_independent_proof_replay='round775/proof4096_35Q7.json',
        latest_catalog_promotion='round776/promotion4096_35Q7.json')
    ledger['complete_root_frontier_closeout']=dict(report=target.name,
        improved_catalog_keys=2,new_moduli=0,current4096='35variables,0aux,maxQ7',current8192='39variables,0aux,maxQ26',
        full_integer_affine_root_counts={'4096':262,'8192':392},exact_teacher_negatives_replayed=125,
        uniform_linear_sparse_maxQ2_compiler_proved=False,all_owned_jobs_terminal_and_results_local=True,
        next_priority=report['next_priority'])
    atomic_json(ledger_path,ledger)
    print(dict(report=target.as_posix(),catalog_gains=2,negative_replays=len(negatives),
        local_regression=local,native_regression=report['regressions']['native'],
        max_owned_RAM_cap_bytes=report['maximum_aggregate_owned_hard_RAM_bytes'],
        max_sampled_cgroup_bytes=report['maximum_sampled_cgroup_bytes']),flush=True)
    return report


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args();run()
