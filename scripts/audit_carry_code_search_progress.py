"""Close out finite code/phase experiments without promoting an unproved leaf."""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_actual_carry_gate_union import run as prepare_union
from scripts.synthesize_promoted_carry_relation_cell import audit_cell
from scripts.search_relation_code_field_benders import replay_code_cut
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(directory,output):
    def read(name):return json.loads((directory/name).read_text())
    expected='96b2efe386f9dad7959a90e55cab8078ccfa6da5272b3c5be34528ca5b5d9ae2'
    catalog=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json';digest=hashlib.sha256(catalog.read_bytes()).hexdigest()
    if digest!=expected:raise ValueError('modular catalog changed; re-audit before closeout')
    source=directory/'round902/atoms7.json';prepared=prepare_union(source,output,(1,2,4),prepare_only=True)
    p=prepared['parity_particular'];care=sum(1<<x for x in prepared['actual_input_patterns'])
    controls=[read('round928/fixed3_control.json')['control_result'],
        read('round928/joint3_warm.json')['local_search'],
        read('round929/reuse_control.json')['control_result'],
        read('round929/reuse_control.json')['reused_model_permuted_control'],
        read('round931/control.json')['control_result'],read('round933/control.json')]
    for control in controls:
        if audit_cell(7,3,tuple(control['integer_cell']['coefficients']),p,care) is None:raise ValueError('known local control failed integer replay')
    cuts=0;cut_lengths=[]
    for name in ('code012','code124'):
        d=read('round934/'+name+'.json');n=d['inputs'];X=np.asarray([[p>>j&1 for j in range(n)] for p in range(1<<n)],dtype=np.int8)
        for cut in d['cuts']:
            replay_code_cut(X,cut);cuts+=1;cut_lengths.append(len(cut['rows']))
    exact=[]
    for name in ('round937/verified012.json','round937/verified124.json','round939/verified014.json'):
        d=read(name)
        if not d['RUP']['independent_RUP_replay'] or not d['complete_physical_phase_family_verified']:raise ValueError('missing independently checked negative')
        exact.append(d)
    extra=read('round938/code014.json');patterns=prepare_union(source,output,(0,1,4),prepare_only=True)['actual_input_patterns']
    X=np.asarray([[p>>j&1 for j in range(extra['inputs'])] for p in patterns],dtype=np.int8)
    for cut in extra['cuts']:
        replay_code_cut(X,cut);cuts+=1;cut_lengths.append(len(cut['rows']))
    resources=[]
    for number in range(928,940):
        d=read(f'round{number}/campaign_summary.json')
        if d['status']!='complete' or any(j['returncode'] for j in d['jobs']):raise ValueError('campaign not terminal successful')
        events={k:int(v) for k,v in (line.split() for line in d['final_memory_events'].splitlines())}
        if str(d['limits']['memory.swap.max'])!='0' or any(events.get(k,0) for k in ('oom','oom_kill','max')):
            raise ValueError('campaign hit memory safety boundary')
        resources.append(dict(round=number,status=d['status'],hard_RAM_bytes=int(d['limits']['memory.max']),
            measured_peak_bytes=d['peak_cgroup_bytes'],CPUs=len(d['affinity']),swap_max=0,
            aggregate_owned_hard_caps=sum(map(int,d['concurrent_owned_memory_caps'].values())),minimum_host_available_bytes=d['minimum_system_available_bytes']))
    leaf=[]
    for e in json.loads(catalog.read_text())['entries']:
        m=e['modulus']
        if m<1024 or m&(m-1) or e['relation']!='fixed_product' or e['target']!=1:continue
        leaf.append(dict(modulus=m,r=m.bit_length()-1,variables=e['left_bits']+e['right_bits']+len(e['auxiliary_one_sets']),maxQ=max(map(abs,e['coefficients']))))
    leaf.sort(key=lambda x:x['r']);steps=[dict(r=b['r'],port_increment=b['variables']-a['variables'],carry_outputs=b['variables']-a['variables']-2) for a,b in zip(leaf,leaf[1:])]
    probes=[read('round930/'+name+'.json') for name in ('LP012','LP124','LP014')]
    rewrites=[read('round932/'+name+'.json') for name in ('rewrite012','rewrite124','rewrite014')]
    report=dict(format='cryptoqubo.carry-code-search-progress.v1',status='three_exact_local_compression_boundaries_no_new_modular_leaf',
        main_modular_catalog_sha256=digest,new_modular_entries=0,main_modular_catalog_entries=len(json.loads(catalog.read_text())['entries']),
        uniform_linear_sparse_maxQ2_compiler_proved=False,known_integer_control_polynomials_replayed=len(controls),control_cube_assignments_checked=1024*len(controls),
        known_feasible_cold_joint_control=read('round928/joint3_cold.json')['status'],
        structured_fixed_code_LPs=sum(d['fixed_code_LPs'] for d in probes),structured_code_scope='Functions of three old gate outputs,all enumerated nonlinear phase directions;basic input-linear shifts not enumerated here.',
        LP_guided_code_restarts=sum(d['attempts'] for d in rewrites),LP_guided_steps=sum(d['LP_steps'] for d in rewrites),
        LP_guided_scope='All scheduled code restarts tested,including random per-pattern representatives and literal/nonlinear phase choices. Positive local minima are not infeasibility.',
        exact_Farkas_code_cuts_replayed=cuts,Farkas_core_rows_range=[min(cut_lengths),max(cut_lengths)],
        independent_local_UNSAT_certificates=exact,necessary_order_filter='For each present input edge and correct zero codes c0,c1,quadratic nonnegativity requires V(c1)<=V(c0),strict when parity differs. All17linear-potential weak orders,including tie faces,are retained independently on every input axis. No circuit/DAG restriction.',
        third_partial_domain_result={k:read('round938/code014.json').get(k) for k in ('status','complete_input_cube','field_LPs','quadratic_LPs','seconds')},
        current_dyadic_leaves=leaf,finite_lift_increments=steps,
        conditional_theorem_ledger=dict(exact_existing_lift_accounting='V(r+1)=V(r)+2+g(r),where g counts every newly allocated carry output;valid only for a verified balanced lift.',
            sufficient_amortized_condition='If for all R>=r0,sum(g(r),r=r0..R-1)<=4*(R-r0)+B,then V(R)<=6*R-C with C=6*r0-V(r0)-B.',
            sparsity_and_maxQ_NOT_implied='A separate bounded-incidence,coefficient-controlled native-state invariant is needed. Dense affine substitution,retained history,and shared-field accumulation are not free. Copy routing may retain asymptotic linearity while changing the6constant.',
            interface_NOT_omitted='The leaf theorem is a fixed-target modular verifier,not automatically a uniform variable-output multiplier or complete range-safe factorization compiler.'),
        resources=resources,all_owned_jobs_terminal_and_essential_results_local=True,
        next_priority='Stop unrestricted2-output joint search on the now-excluded012/124/014unions. Test larger coupled windows,new free nonlinear input coordinates,or collective history replacement. A constructor needs a closed inductive state invariant,not a finite count fit. Keep maxQ/sparsity/native interfaces independently accounted. Never.80;only.78/.111with aggregate hardRAM/CPU<=half,swap0.')
    atomic_json(output,report);print({k:report[k] for k in ('status','new_modular_entries','known_integer_control_polynomials_replayed','exact_Farkas_code_cuts_replayed')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--directory',type=Path,default=Path('research_results/compact_campaign_20261001'));p.add_argument('--output',type=Path,default=Path('research_results/compact_campaign_20261001/round928_939_progress.json'));a=p.parse_args();run(a.directory,a.output)
