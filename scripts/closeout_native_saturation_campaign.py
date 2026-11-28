"""Preserve the exact integer-lattice correction and scoped native searches."""
from pathlib import Path
from datetime import datetime,timezone
from xml.etree import ElementTree
import argparse
import json
import sys
import zipfile

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.proof_streaming import file_sha256


def read(path):return json.loads(path.read_text())


def run(base):
    base=base.resolve();out=base/'round1238';out.mkdir(exist_ok=True)
    progress=base/'round1230_1237_progress.json';archive=base/'evidence1230_1237.zip';sources=out/'native_saturation_sources.zip'
    if any(p.exists()for p in(progress,archive,sources)):raise ValueError('immutable closeout already exists')
    campaigns={};wall=[]
    for n in range(1230,1238):
        s=read(base/f'round{n}/campaign_summary.json');manifest=read(base/f'round{n}_manifest.json')
        if s['status']not in('complete','stopped_wall_limit'):raise ValueError('campaign terminal state not observed')
        if s['status']=='complete'and(s['unstarted_jobs']or any(j['returncode']for j in s['jobs'])):raise ValueError('unexpected failed job')
        if int(s['limits']['memory.swap.max'])or sum(map(int,s['concurrent_owned_memory_caps'].values()))>134909212672:raise ValueError('unsafe resource budget')
        events=dict(line.split()for line in s['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill')):raise ValueError('unexpected OOM')
        if s['status']=='stopped_wall_limit':
            completed={j['name']for j in s['jobs']}
            wall.extend(dict(round=n,job=j['name'],classification='terminated_at_campaign_wall_limit_NOT_infeasibility')for j in manifest['jobs']if j['name']not in completed)
        campaigns[n]=s
    if wall!=[dict(round=1235,job='saturated_native475_energy_metric_w16',classification='terminated_at_campaign_wall_limit_NOT_infeasibility')]:raise ValueError('wall-limit accounting differs')
    saturation=read(base/'round1233/saturation.json');audit=read(base/'round1234/saturation.audit.json')
    if(audit['source_saturation_sha256']!=file_sha256(base/'round1233/saturation.json')or audit['status']!='native_full_integer_lattice_saturation_independently_proved'
       or audit['stored_old_basis_index']!=1<<293 or audit['full_basis_binary_rank']!=475 or saturation['stored_old_basis_index']!=1<<293):raise ValueError('independent saturation proof differs')
    history=read(base/'round1237/history.audit.json')
    if history['status']!='native_metric_complete_submitted_history_independently_replayed'or len(history['records'])!=10:raise ValueError('native history audit incomplete')
    for r in history['records']:
        if file_sha256(Path(r['file']))!=r['sha256']:raise ValueError('native history audit stale')
    current=read(base/'round1228/promotion.json');catalog=base/'round1228/catalog_after_metric_prime_gains.json'
    if file_sha256(catalog)!=current['new_main_sha256']:raise ValueError('current authoritative local snapshot changed')
    suites=list(ElementTree.parse(base/'round1237_regression.xml').getroot().iter('testsuite'))
    tests=sum(int(s.attrib['tests'])for s in suites)
    if tests!=78 or any(int(s.attrib.get(k,0))for s in suites for k in('errors','failures','skipped')):raise ValueError('regression record differs')
    repair_records=[r for r in history['records']if r['kind']=='repair'];rounding_records=[r for r in history['records']if r['kind']=='rounding']
    for folder in('round1231','round1232','round1236'):
        for p in(base/folder).glob('repair*.json'):
            if read(p).get('coefficients'):raise ValueError('new surviving point needs global proof before closeout')
    report=dict(format='cryptoqubo.native-integer-saturation-progress.v1',date=datetime.now(timezone.utc).isoformat(),goal_status='active',
        previous_goal_turn_classification='progress:three prime entries published at71:609,73:483,79:1955',
        this_goal_turn_classification='progress:full475-dimensional integer zero lattice constructed and independently proved;old rounding lattice index2^293measured exactly;all submitted complete primal vectors/counterexamples and monotone repair cuts replayed;no new leaf',
        production_catalog_improvements=0,new_moduli=0,uniform_linear_sparse_maxQ2_compiler_proved=False,
        current_main_catalog_SHA256=current['new_main_sha256'],companion_JSON_SHA256=current['companion_JSON_hashes'],production_catalogs_unchanged_this_turn=True,
        native_scope=dict(modulus=32768,native_core_bits=40,quadratic_coefficients=821,complete_good_graph_rows=2048,
                          rational_kernel_dimension=475,required_zero_rank=346,fixed_source_query=saturation.get('source_query',read(base/'round1147/kernel.json')['source_query']),
                          not_other_charts_or_all_modular_encodings=True),
        exact_integer_lattice_finding=dict(producer='round1233/saturation.json',independent_proof='round1234/saturation.audit.json',
            normalized_RREF_denominator=16,old_stored_integer_row_lattice_index=1<<293,index_log2=293,
            full_integer_basis_now_proved=True,rational_dimension_unchanged=True,
            independent_argument='RREF recovers every original equation;all cleared generators lie integrally inB;B has full row rank modulo2. Since16q lies inBfor every integral zero vectorq,four2-primitivity steps implyq lies inB.',
            scope_correction='Old integer-coordinate rounding/repair used a proper sublattice. The earlier physical-native-coefficient MIP was explicitly unrestricted and did NOT share this limitation. Its timeouts remain unresolved,not false infeasibility claims.',
            not_an_O_r_compiler_or_new_physical_variable_reduction=True),
        energy_metric_search=dict(original_basis_best_diagnostic_maxQ=103,full_integer_basis_best_diagnostic_maxQ=52,
            both_diagnostics_are_INVALID_NOT_catalog_entries=True,
            refreshed_numeric_LP_radii={w:read(base/f'round1235/native_w{w}.json').get('refreshed_numeric_radius')for w in(4,16)},
            radius2_or3_success_does_not_prove_global_positivity=True,
            best_point_audits=[dict(file=r['file'],diagnostic=r['audit'].get('best_point'))for r in rounding_records]),
        exact_history=dict(artifact='round1237/history.audit.json',records=len(history['records']),
            complete_repair_candidate_vectors=sum(r['audit']['candidates']for r in repair_records),
            independently_replayed_radius2_witnesses=sum(r['audit']['radius2_counterexamples']for r in repair_records),
            independently_replayed_radius3_witnesses=sum(r['audit']['radius3_counterexamples']for r in repair_records),
            earlier_rounding_radius2_vectors_not_archived=sum(r['audit'].get('earlier_R2_vectors_not_available_for_primal_replay',0)for r in rounding_records),
            all_retained_cut_words_rechecked_outside_fixed_good_graph=True,
            missing_rounding_primal_vectors_are_NOT_claimed_independently_replayed=True,
            no_native_candidate_reached_certified_global_positivity=True),
        runtime_config_replay=dict(round1231='12iterations,flat first128radius2cuts;current script reproduces this with --iterations12 --flat-prefix-cuts',
                                  round1232_and1236='48iterations,diverse512radius2cuts;all predecessor words preserved',
                                  current_sources_are_replay_capable_but_NOT_claimed_byte_identical_to_all_earlier_runtime_versions=True),
        wall_limited_jobs_preserved=wall,
        next_evidenced_attack=dict(
            architecture='Factorized all-radius-two native coefficient model in the certified full integer basis,not more tiny cut-by-cut local-box restarts.',
            identity='At required zeroz,gi(z)=(1-2zi)*(ai+sum_j bij*zj);Q(z xor ei xor ej)=gi+gj+bij*(1-2zi)*(1-2zj).',
            construction='Use81920OFFLINE shared gradient variables for2048zeros x40bits. Each of1597440two-flip inequalities then has only3nonzeros. These are coefficient-solver helpers,NOT physical QUBO auxiliaries.',
            integer_coordinates='The certified full basis allows475integer basis coordinates instead of821integer native coefficients plus475continuous coordinates. Preserve native q=B^Tz explicitly and prevent gradient-variable aggregation that would destroy sparsity.',
            safe_coordinate_bounds='The independent certificate storesU=16*H^-1 for free projectionH. From|q|<=C,|zj|<=floor(C*sum_i|Uij|/16),so no arbitrary radius box is needed.',
            status='Specified from audited identities but not implemented in this turn. All-radius2is necessary only;an integer point still needs radius3/global exact proof and physical COPY/decoder/unit coverage before promotion.'),
        regressions=dict(tests=tests,failures=0,artifact='round1237_regression.xml'),
        resources=dict(scientific_campaigns=len(campaigns),recorded_completed_jobs=sum(len(s['jobs'])for s in campaigns.values()),wall_limited_unrecorded_worker_jobs=len(wall),
            maximum_sampled_cgroup_bytes=max(s['peak_cgroup_bytes']for s in campaigns.values()),
            maximum_recorded_aggregate_owned_RAM_cap_bytes=max(sum(map(int,s['concurrent_owned_memory_caps'].values()))for s in campaigns.values()),
            minimum_system_available_bytes=min(s['minimum_system_available_bytes']for s in campaigns.values()),
            maximum_campaign_CPU_affinity=max(len(s['affinity'])for s in campaigns.values()),
            all_campaigns_terminal=True,all_swap_limits_zero=True,all_OOM_counters_zero=True,server='157.181.172.78',forbidden_80_never_used=True))
    atomic_json(progress,report);atomic_json(out/'resource_summaries.json',campaigns)
    with zipfile.ZipFile(sources,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for folder in('compiler','scripts','sat_qubo','tests'):
            for p in sorted((ROOT/folder).glob('*.py')):z.write(p,p.relative_to(ROOT).as_posix())
    paths=[p for n in range(1230,1238)for p in(base/f'round{n}').rglob('*')if p.is_file()]
    paths +=[base/f'round{n}_manifest.json'for n in range(1230,1239)]
    paths +=[progress,base/'round1237_regression.xml',sources,out/'resource_summaries.json']
    paths +=[base/path for path in('round1144/native.json','round1147/kernel.json','round1148/audit_kernel.json',
        'round1153/native.json','round1111/ratio.json','round1057/triangle88.npz','round948/carry8.json')]
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for p in sorted(set(paths)):z.write(p,p.relative_to(ROOT).as_posix())
    receipt=dict(archive=archive.name,archive_sha256=file_sha256(archive),archive_bytes=archive.stat().st_size,
        sources_sha256=file_sha256(sources),progress_sha256=file_sha256(progress),originals_preserved=True,
        production_catalog_improvements=0,full_native_integer_lattice_independently_proved=True,old_basis_index_log2=293)
    atomic_json(out/'archive_receipt.json',receipt);print(receipt,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);a=p.parse_args();run(a.base)
