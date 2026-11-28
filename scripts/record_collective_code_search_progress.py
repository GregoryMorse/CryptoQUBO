"""Audit collective code experiments and the actual strict catalog gain."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.certify_prime_zero_chart_floor import replay as replay_floor
from scripts.generate_qubo_mod_cache import cache_entry_score
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache


def run(directory,output):
    def read(name):return json.loads((directory/name).read_text())
    promotion=read('round952/promotion.json');digest=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest()
    if digest!=promotion['new_main_sha256']:raise ValueError('active catalog differs from reviewed publication')
    entries=load_modular_cache();entry=entries[32768,1,False];change=promotion['changes'][0]
    built=read('round948/proof32768.json');leaf=built['disjoint_leaf'];q=leaf['coefficients']
    if(cache_entry_score(entry)!=tuple(change['new_score']) or tuple(entry[6])!=tuple(q)
            or tuple(entry[2])!=tuple(leaf['left_basis']) or tuple(entry[3])!=tuple(leaf['right_basis'])
            or hashlib.sha256((directory/'round948/proof32768.json').read_bytes()).hexdigest()!=change['proof_sha256']):raise ValueError('catalog formula or proof identity differs')
    for name,digest_before in promotion['companion_JSON_unchanged'].items():
        if hashlib.sha256((DEFAULT_MODULAR_CACHE.parent/name).read_bytes()).hexdigest()!=digest_before:raise ValueError('companion JSON changed')
    previous=read('round857/independent32768.json');now=promotion['changes'][0]['independent_audit']
    first=[read('round941/'+name+'.json') for name in ('collective0124','collective0123','collective0134')]
    second=[json.loads(p.read_text()) for p in sorted((directory/'round943').glob('*.json')) if p.name!='campaign_summary.json']
    if len(second)!=6 or any(d.get('winning') for d in (*first,*second)):raise ValueError('positive carry must be separately composed and admitted')
    floor=read('round953/floor79.json');profile=read('round949/profile79.json')
    exact_floor=replay_floor(floor,profile,hashlib.sha256((directory/'round949/profile79.json').read_bytes()).hexdigest())
    source=read('round944/bank_profile.json');control=read('round945/control8.json');frontier=read('round946/any7.json')
    if not source['all_triples_scanned'] or control['functions']!=131094 or control['rank']!=224 or not control.get('candidate'):raise ValueError('full bank/control not verified')
    numeric=[]
    for p in (71,73,79):
        d=read(f'round949/lp{p}.json');a=next(a for a in d['attempts'] if a.get('status')=='lp_feasible')
        numeric.append(dict(modulus=p,old_maxQ=d['baseline_score'][0],numeric_LP_radius=max(map(abs,a['continuous_coefficients'])),integer_catalog_gain_NOT_claimed=True))
    recoveries=[dict(modulus=p,status=read(f'round951/p{p}.json')['status']) for p in (71,73)]
    resources=[];failures={947:'run-dependent timing metadata compared literally;canonical algebra binding corrected and verified in948',
        951:'prime79 exact checker cap guard64was too small;corrected4096guard and sparse dual replay verified in953;integer71/73jobs terminal without gains'}
    for number in (*range(940,952),953):
        d=read(f'round{number}/campaign_summary.json')
        if d['status']not in ('complete','complete_with_failed_jobs') or d.get('unstarted_jobs'):raise ValueError('campaign not terminal')
        if any(j['returncode'] for j in d['jobs']) and number not in failures:raise ValueError('unaccounted failed job')
        events={k:int(v) for k,v in (line.split() for line in d['final_memory_events'].splitlines())}
        if str(d['limits']['memory.swap.max'])!='0' or any(events.get(k,0) for k in ('max','oom','oom_kill')):raise ValueError('memory safety boundary crossed')
        resources.append(dict(round=number,status=d['status'],hard_RAM_bytes=int(d['limits']['memory.max']),peak_RAM_bytes=d['peak_cgroup_bytes'],
            CPUs=len(d['affinity']),swap_max=0,aggregate_owned_hard_caps=sum(map(int,d['concurrent_owned_memory_caps'].values())),
            minimum_host_available_bytes=d['minimum_system_available_bytes']))
    report=dict(format='cryptoqubo.collective-code-search-progress.v1',status='strict_small_catalog_gain_and_larger_search_diagnostics',
        catalog_improvements=1,new_moduli=0,catalog_entries=len(entries),main_catalog_sha256=digest,promotion='round952/promotion.json',
        actual_gain=dict(modulus=32768,variables=57,auxiliaries=0,maxQ=22,NNZ=401,L1=[previous['L1'],now['L1']],
            quadratic_terms=[previous['quadratic_terms'],now['quadratic_terms']],maximum_degree=[previous['max_degree'],now['max_degree']],
            all_unit_inverse_pairs=now['covered_unit_inverse_pairs'],strict_score_improvement=True),
        collective_four_to_three_screens=dict(full_rank_only_first_pass_LPs=sum(d['fixed_code_LPs'] for d in first),
            expanded_rank_deficient_and_symmetric_LPs=sum(d['fixed_code_LPs'] for d in second),
            linear_map_classes=51,rank_deficient_linear_classes=23,nonzero_phase_linear_classes=136,
            symmetric_popcount_codebook_classes=51,integer_positive_cells=0,
            complete_scheduled_family_NOT_claimed=True,numeric_infeasibility_NOT_exact_family_UNSAT=True),
        full_cross_window_bank=dict(functions=control['functions'],roots=source['roots'],rank=control['rank'],earlier_function_bank_rank=205,
            nonzero_linear_check_entries=control['check_nonzeros'],full_known_eight_output_code_integer_replayed=True,
            arbitrary_seven_output_status=frontier['status'],arbitrary_seven_output_seconds=frontier['seconds'],
            timeout_NOT_infeasibility=True,bank_file='round944/cross_root_bank.npz'),
        high_prime_LP_diagnostics=numeric,integer_recoveries=recoveries,prime79_exact_selected_chart_floor=exact_floor,
        prime79_scope='Current required zero representatives at these fixed radices ONLY. Other representatives or radices remain open;do not keep coefficient-polishing this teacher below2107.',
        corrected_failed_jobs=failures,resources=resources,
        all_owned_jobs_terminal_and_essential_results_local=True,uniform_linear_sparse_maxQ2_compiler_proved=False,
        next_priority='For prime79change raw semantic representatives or radices;the current selected chart has exact2107floor. For practical linear dyadic construction,try genuine history retirement/new nonlinear coordinates rather than more fixed-output recoding. The224-rank full root bank admits no seven-output conclusion from its short MIP timeout. No repeated cold search on exact-excluded three-to-two unions. Never.80;only.78/.111with aggregate RAM/CPU<=half,swap0.')
    atomic_json(output,report);print({k:report[k] for k in ('status','catalog_improvements','new_moduli','main_catalog_sha256')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--directory',type=Path,default=Path('research_results/compact_campaign_20261001'));p.add_argument('--output',type=Path,default=Path('research_results/compact_campaign_20261001/round940_953_progress.json'));a=p.parse_args();run(a.directory,a.output)
