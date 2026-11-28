"""Record the exact no-collapse result and the fully separated joint diagnostic."""
from pathlib import Path
import hashlib
import json
import re
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.verify_collective_alias_quotient import run as verify,scalar_features
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE
D=ROOT/'research_results/compact_campaign_20261001'


def run():
    prior=json.loads((D/'round639_647_progress.json').read_text())
    paths=[DEFAULT_MODULAR_CACHE,ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json',ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json']
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    if hashes!=prior['catalog_sha256']:raise ValueError('catalog changed during diagnostic campaigns')
    proof=verify(D/'round648/quotient8192.json',D/'round647/candidate03.master.json',
        D/'round636/dyadic8192_face_proof.json',D/'round649/quotient_local_proof.json')
    native=json.loads((D/'round649/quotient_proof.json').read_text())
    if native!=proof or proof['quotient_domain_sizes']!=[63]*8:raise ValueError('native/local exact quotient replay differs')
    master=json.loads((D/'round647/candidate03.master.json').read_text())
    released=sorted({w for a in master['representatives'] for w in (a,((1<<25)-1)^a)})
    quotient=json.loads((D/'round648/quotient8192.json').read_text())['quotient_certificate']
    features=scalar_features(released,25).astype(object);B=np.asarray(quotient['integer_reduced_rows'],dtype=object)
    residual=quotient['denominator']*features[:,quotient['free_columns']]-features[:,quotient['pivot_columns']]@B[:,quotient['free_columns']]
    direction=json.loads((D/'round637/collective8192.json').read_text())['native_quadratic_direction']['coefficients']
    energies=list(map(int,features@np.asarray(direction,dtype=object)))
    if not any(residual[0]) or any(list(row)!=list(residual[0]) for row in residual) or energies!=[16]*16:
        raise ValueError('released old zero rows do not have the claimed single exact common mode')
    normalization=dict(format='cryptoqubo.exact-collective-single-release-mode.v1',
        retained_zero_rank=148,full_old_zero_rank=149,released_words=released,
        shared_nonzero_quotient=list(map(int,residual[0])),old_release_direction_energies=energies,
        implication='Every quadratic annihilating the496retained zeros has IDENTICAL energy on all16released old words.',
        nonnegative_implication='Either all16remain zero,or all16become positive together;no proper subset can escape.',
        normalization_scope='E(released)>=1 can normalize any escaping positive-gap polynomial by rescaling; a fixed coefficient cap may exclude that rescaling.',
        QUBO_feasibility_or_uniform_compiler_NOT_claimed=True)
    atomic_json(D/'round649/single_release_mode_proof.json',normalization)
    first=json.loads((D/'round649/joint8192.json').read_text());second=json.loads((D/'round650/joint8192.json').read_text())
    audit=json.loads((D/'round651/incumbent_full_alias_audit.json').read_text());full=json.loads((D/'round652/joint8192.json').read_text())
    if (first['status']!='joint_search_unresolved_positive_incumbent' or second['status']!='joint_search_unresolved_positive_incumbent'
            or audit['numeric_complete_cube_audit']['assignments']!=1<<25 or audit['status']!='numeric_whole_cube_violated'
            or full.get('callback_error') or full.get('callback_unresolved') or full['status']!='joint_search_unresolved_positive_incumbent'):
        raise ValueError('joint/audit diagnostic differs from the reported outcome')
    checks=full['callback_records'];accepted=[r for r in checks if r['audit']['status']=='verified']
    rejected=[r for r in checks if r['audit']['status']=='violated']
    if len(accepted)!=1 or len(rejected)!=6 or any(r['audit']['assignments']!=1<<25 for r in checks):
        raise ValueError('not every reported MIPSOL point got the full cube separation')
    for row in rejected:
        if len(row['bad_words'])!=512 or any(type(w) is not int or not 0<=w<1<<25 for w in row['bad_words']):
            raise ValueError('bounded semantic row checkpoints missing')
    resources=[]
    for number in range(648,653):
        directory=D/f'round{number}';summary=json.loads((directory/'campaign_summary.json').read_text())
        if summary['status']!='complete' or summary['unstarted_jobs'] or any(j['returncode'] for j in summary['jobs']):
            raise ValueError('campaign incomplete or failed')
        if any(not (directory/(j['name']+'.log')).is_file() for j in summary['jobs']):raise ValueError('missing local log')
        hard=int(summary['limits']['memory.max']);aggregate=sum(map(int,summary['concurrent_owned_memory_caps'].values()))
        if (hard>8*2**30 or aggregate>269818425344//2 or len(summary['affinity'])>2
                or summary['limits']['memory.swap.max']!='0' or any(int(s.split()[1]) for s in summary['final_memory_events'].splitlines())):
            raise ValueError('resource safeguards failed')
        resources.append(dict(round=number,hard=hard,peak=summary['peak_cgroup_bytes']))
    next_priority=(
        'Do not repeat alias-equivalence collapse: exact rank148 quotient shows63distinct options in each of8groups. '
        'Do not use the relaxed joint positive incumbents:650failed the full cube,minimum energy-28.4528. '
        'The full-cube lazy architecture works:652accepted only the old globally-valid primal and rejected6overfit '
        'points using512semantic rows each;still no newQUBO. All callback coefficient/counterexample checkpoints are saved. '
        'NEW exact649/single_release_mode_proof.json:all16released old rows have an identical NONZERO quotient '
        'modulo496kept rows;fulloldrank149,kept148. Every retained-zero quadratic gives ALL16the same energy alpha. '
        'Thus either allremain zero or allescape together. Target alpha>=1 to leave the old face rather than '
        'another unmodified45secondjoint run. This is WLOG only up to coefficient rescaling in the unbounded '
        'escaping family;finite coefficient caps still restrict it. Construct and exactly audit a sound partial '
        'primal (lambda*Eold+D)/16 from the positive '
        'direction in637: choose lambda so all invalid energies are>=16 and all valid energies>=0 before division. '
        'Sourceoldzeros have nonnegativeD,so sufficiently large lambda exists;small useful lambda/coefficient cap '
        'needs the actual cube audit. It is only a partial encoding until missing unit-prefix witnesses exist. '
        'Any normalized joint search remains scoped and should use fullcube lazy separation plus preserved cuts, '
        'not surrogateSidon scores or unproved global bounds. Priority is still compact verified leaves and a '
        'state-retirement recurrence,not more tooling. Never.80;only.78/.111,strict aggregate RAM/CPU caps,swap0.')
    report=dict(format='cryptoqubo.collective-alias-quotient-joint-closeout.v1',date='2026-10-24',goal_status='active',
        previous_goal_turn_classification='progress: exact seven-chart exclusions and faster primal feasibility; no catalog gain',
        classification='progress: exact proposed quotient shortcut ruled out; joint sampled-point failure localized and full-cube separation validated',
        new_catalog_entries=0,catalogs_unchanged=True,catalog_sha256=hashes,
        exact_quotient=dict(rank=148,original=[63]*8,after=[63]*8,independent_native_and_local_replay=True,
            excluded_shortcut_ONLY=True,proof='round649/quotient_proof.json'),
        exact_single_release_mode=dict(proof='round649/single_release_mode_proof.json',
            all16_released_energies_identical=True,kept_rank=148,full_old_rank=149,
            proper_subset_escape_impossible_ONLY_while_retaining496_zeros=True),
        guarded_joint_probes=[dict(guard=d['coefficient_guard'],seconds=d['seconds'],records=[{k:v for k,v in r.items() if k!='numeric_incumbent'} for r in d['records']]) for d in (first,second)],
        relaxed_incumbent_whole_cube=dict(assignments=1<<25,status='violated',minimum_energy=audit['numeric_complete_cube_audit']['minimum_energy'],
            integer_candidates_recovered=len(audit['integer_points']),proof='round651/incumbent_full_alias_audit.json'),
        fully_separated_joint=dict(seconds=full['seconds'],accepted_numeric_incumbents=1,rejected_overfit_incumbents=6,
            all_seven_callback_cube_scans_complete=True,new_lazy_row_events=3072,
            solver_status=full['records'][-1]['numeric_status'],numeric_objective=full['records'][-1]['numeric_selected_energy'],
            numeric_lower_bound=full['records'][-1]['numeric_lower_bound'],NOT_infeasibility_or_new_formula=True,
            checkpoint='round652/joint8192.json'),
        verification=dict(native_full_regressions_passed=int(re.search(r'(\d+) passed',(D/'round650/native_full_collective_quotient_joint_and_cube_regressions.log').read_text()).group(1)),
            local_full_regressions_passed=43,local_solver_skips=2),
        resources=dict(server='157.181.172.78',forbidden_server_used=False,all_five_batches_terminal_and_results_local=True,
            max_CPUs=2,hard_cap=max(r['hard'] for r in resources),peak_RAM=max(r['peak'] for r in resources),
            no_campaign_swap=True,no_memory_events=True),next_priority=next_priority)
    atomic_json(D/'round648_652_progress.json',report)
    text=['EXACT ALIAS QUOTIENT AND JOINT DIAGNOSTIC -- 2026-10-24',
        'No catalog improvement;4096remains36Q6,8192remains42Q16;uniform linear sparse maxQ2 compiler unresolved.',
        'Exact independently replayed quotient:all63choices in each8groups remain distinct;the proposed collapse gives no reduction.',
        'Positive structural invariant:all16released old zeros have exactly one COMMON energy mode;kept rank148,fulloldrank149. No proper subset can leave zero while retaining the496others.',
        'Joint real/selector model at guards256/32timed out with objectives18/26;neither is infeasibility.',
        'Guard32relaxed point fails full2^25cube:min energy-28.4528;not a QUBO.',
        'Fullcube lazy separation rejects all6new overfit incumbents,512rows each;only oldglobal primal survives,objective127,bound0.',
        'All coefficient/selector/counterexample checkpoints from650/652 saved locally. All5batches terminal,max2CPUs,8GiBhard,swap0.',next_priority]
    (D/'round648_652_progress.txt').write_text('\n'.join(text)+'\n',encoding='utf-8')
    path=D/'campaign_ledger.json';ledger=json.loads(path.read_text())
    ledger.update(last_updated='2026-10-24',goal_status='active',latest_research_progress_artifact='round648_652_progress.json',
        latest_independent_proof_replay='round649/quotient_proof.json',latest_owned_running_campaigns=0,
        alias_quotient_joint_closeout=dict(report='round648_652_progress.json',new_catalog_entries=0,
            all_jobs_terminal_and_results_local=True,uniform_linear_compiler_proved=False),next_priority_after652=next_priority)
    atomic_json(path,ledger);print(dict(quotient_sizes=proof['quotient_domain_sizes'],new_catalog_entries=0,
        full_cube_rejected_incumbents=6,peak_RAM=report['resources']['peak_RAM'],goal='active'),flush=True);return report


if __name__=='__main__':run()
