"""Replay exact finite carry evidence and record the open compiler contract."""
from pathlib import Path
import argparse,collections,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.dyadic_lift_budget import counted_lift_prefix,periodic_six_port_contract
from compiler.quadratic_obstruction_gauge import transfer_certificate
from scripts.solve_streamed_carry_codebook import replay_dual,CareOutputOracle
from scripts.filter_projected_teacher_zero_closure import replay as replay_row
from scripts.repair_carry_with_domain_cone import verify_care_cell
from scripts.profile_composed_next_carry import run as replay_parent,composed_base_identity
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.modular_qubo import qubo_energy


def read(path):return json.loads(path.read_text())
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run(directory,output):
    catalog=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json';catalog_hash=digest(catalog)
    if catalog_hash!=digest(directory/'round859/catalog_after_composed_frontier.json'):
        raise ValueError('current catalog changed; rebase this finite closeout before recording')
    entries=read(catalog)['entries'];base_path=directory/'round860/pair_merges7.json';gauge_path=directory/'round864/literal_gauges7.json'
    base=read(base_path);gauges=read(gauge_path);transfer=read(directory/'round864/cubic_transfer.json')
    if transfer['base_source_sha256']!=digest(base_path)or transfer['gauge_source_sha256']!=digest(gauge_path):
        raise ValueError('source-bound finite negative and gauge records required')
    certificates={}
    for item in transfer['base_certificates']:
        if digest(ROOT/item['proof'])!=item['proof_sha256']:raise ValueError('base certificate file changed')
        i=item['base_case_index'];replay_dual(base,i,item['certificate']);certificates[i]=item['certificate']
    if set(certificates)!=set(range(28)):raise ValueError('all28base pair merges must have exact certificates')
    for i in transfer['exactly_transferred_negative_variants']:
        record=gauges['variants'][i];certificate=transfer_certificate(certificates[record['base_case_index']],
            record['xor_input_axis'],gauges['inputs']+record['xor_output_axis'])
        replay_dual(gauges,i,certificate)
    pilot=collections.Counter()
    for path in(directory/'round865').glob('*.json'):
        record=read(path);status=record.get('status')
        if status not in('exact_fixed_collective_teacher_zero_closure_infeasible','exact_fixed_teacher_conditional_QUBO_infeasible'):continue
        if record['source_sha256']!=digest(gauge_path):raise ValueError('pilot certificate source changed')
        i=record['case_index']
        if status=='exact_fixed_collective_teacher_zero_closure_infeasible':replay_row(gauges,i,record['certificate'])
        else:replay_dual(gauges,i,record['exact_infeasibility'])
        pilot[status]+=1
    saved=read(directory/'round867/exact889.json')
    if saved['source_sha256']!=digest(gauge_path):raise ValueError('conditional source changed')
    energy=verify_care_cell(CareOutputOracle(gauges,saved['case_index']),saved['integer_cell']['coefficients'])
    fresh=replay_parent(directory/'round810/proof39Q18_optimal.json',directory/'round848/root845.json',
        directory/'round849/proof16384_47a.json',directory/'round878_parent_preflight.json')
    if composed_base_identity(fresh['source_base'])!=composed_base_identity(gauges['parent_case']):raise ValueError('actual parent changed')
    n=gauges['inputs']+gauges['outputs'];P=restrict_coefficients(fresh['source_base']['seed'],
        tuple((i,0,1)for i in range(fresh['source_base']['width'])),n)
    def evaluate(q,word):return qubo_energy(q,tuple(word>>i&1 for i in range(n)))
    witnesses=read(directory/'round874/repair_witnesses889.json')
    if witnesses['conditional_sha256']!=digest(directory/'round867/exact889.json'):raise ValueError('negative cell source changed')
    for item in witnesses['probes']:
        p=evaluate(P,item['word']);c=evaluate(saved['integer_cell']['coefficients'],item['word'])
        if p!=item['parent_energy']or c!=item['cell_energy']or item['multiplier']*p+c!=item['combined_energy']or p<=0 or item['combined_energy']>=0:
            raise ValueError('exact negative off-parent witness failed')
    finite=[]
    for e in entries:
        if e['relation']!='fixed_product'or e['target']!=1 or e['modulus']not in(1024,2048,4096,8192,16384,32768):continue
        finite.append(dict(modulus=e['modulus'],bits=e['modulus'].bit_length()-1,
            variables=len(e['left_basis'])+len(e['right_basis'])+len(e['auxiliary_one_sets']),
            maxQ=max(map(abs,e['coefficients'])),NNZ=sum(bool(a)for a in e['coefficients'])))
    finite.sort(key=lambda e:e['modulus'])
    if [e['modulus']for e in finite]!=[1024,2048,4096,8192,16384,32768]:raise ValueError('six finite dyadic catalog records required')
    resources=[]
    for r in(861,863,865,867,869,871,873,874,875,876,877):
        path=directory/f'round{r}/campaign_summary.json'
        if not path.exists():continue
        item=read(path)
        if item['status']!='complete'or item['unstarted_jobs']or any(job['returncode']for job in item['jobs']):
            raise ValueError('completed local campaign results required')
        if item['limits']['memory.swap.max']!='0'or 'oom_kill 0'not in item['final_memory_events']:
            raise ValueError('no-swap/no-OOM campaign contract failed')
        resources.append(dict(round=r,hard_cap=int(item['limits']['memory.max']),peak=item['peak_cgroup_bytes'],
            available=item['minimum_system_available_bytes'],CPU_affinity_count=len(item['affinity'])))
    repairs={}
    for r,name in((875,'domain_cone889.json'),(876,'joint_global889.json'),(877,'joint_global889.json')):
        item=read(directory/f'round{r}'/name)
        repairs[str(r)]={k:item.get(k)for k in('status','numeric_physical_radius','physical_maxQ','seconds')}
    budget=periodic_six_port_contract(10,26,[4]);budget['average_ports_per_bit']=str(budget['average_ports_per_bit'])
    report=dict(format='cryptoqubo.actual-carry-compression-closeout.v1',status='finite_evidence_replayed_no_new_catalog_leaf',
        main_catalog_sha256=catalog_hash,main_catalog_entries=len(entries),catalog_unchanged_since_round859=True,
        published_dyadics=finite,actual_latest_lineage=counted_lift_prefix(13,39,[6,8]),
        exact_base_pair_merge_exclusions=len(certificates),exact_gauge_transfers=len(transfer['exactly_transferred_negative_variants']),
        exact_pilot_exclusion_replays=dict(pilot),conditional_seven_output_cell=dict(path='round867/exact889.json',
            sha256=digest(directory/'round867/exact889.json'),care_output_assignments_replayed=int(energy.size),
            cell_maxQ=saved['integer_cell']['maxQ'],prospective_ports=56,complete_modular_leaf_proved=False),
        exact_off_parent_negative_witnesses_replayed=len(witnesses['probes']),domain_cone_attempts=repairs,
        energy_oracle_benchmark=read(directory/'round869/factored_benchmark.json'),
        hypothetical_four_output_contract=budget,uniform_linear_compiler_proved=False,
        linear_sparsity_proved=False,uniform_maxQ2_family_proved=False,new_catalog_entries=0,
        targeted_tests_passed=22,resources=resources,all_completed_results_local=True,
        next_priority='A repeatable role/weight-defined collective state replacement or amortized transition cycle. Do not present7conditional outputs as a leaf, fit6r-C to unrelated points, repeat unchanged fixed-output repair, or infer infeasibility from LP deadlines. A uniform compiler needs semantic closure, bounded average carry-state cost, linear edge additions, and assembled coefficient control separately.')
    atomic_json(output,report)
    lines=['DYADIC COMPILER CONTRACT AND FINITE CARRY CHECKS -- 2026-10-25','',
        'Use r=log2(modulus),not the modulus itself. Current verified catalog:',
        *[f"n={e['modulus']} r={e['bits']} vars={e['variables']} maxQ={e['maxQ']} nnz={e['NNZ']}"for e in finite],
        '', 'No new complete leaf in rounds860-877;catalog remains119entries.',
        'The Q2 frontier did NOT advance.4096/8192areQ7/Q18,notQ2.',
        'Actual latest ancestry:8192:39 ->16384A:47 ->32768:57,not a6-port recurrence.',
        '', 'Verified conditional accounting:V(r+1)-V(r)=2+g_r.',
        'A repeating/amortized average g_r<=4 would give V(r)<=6r-C.',
        'Sufficient invariant:g_r-4<=Phi_r-Phi_(r+1),Phi>=0.',
        'Then C=6r0-V(r0)-Phi(r0). A finite cost fit is NOT this invariant.',
        'A hypothetical4-output family anchored at1024:26would give6r-34;',
        'neither cell existence nor repetition,linear sparsity,orQ2is proved.',
        '', 'New finite evidence:all28plain8->7pair-XORteachers exactly excluded.',
        '17single-input-XORgauge exclusions transferred and independently replayed.',
        '81fresh pilot exclusions replayed;none is a general7-output lower bound.',
        'One corrected7-output teacher has an exact conditional integer cell:',
        '262144care/output assignments;Q92;prospective56ports;NOT a leaf.',
        'Exact negative off-parent witnesses invalidate its uniform repair at1,2,4,8.',
        'Fixed-output domain cone optimized numerically to~813.21,not exact/useful.',
        'Joint domain-cone variants timed out without numeric incumbent;NOT UNSAT.',
        'No bad or partial formula was promoted to the catalog.',
        '', 'Exact factored energy oracle:~4.4ms for262144assignments;65x including setup.',
        'This is a care-domain accelerator,not a full40-bit cube scan.',
        '22targeted tests pass. Completed bounded server data retrieved locally.',
        'Only.78used;CPU/RAMcapped below half;campaign swap0,noOOM.',
        '', report['next_priority']]
    output.with_suffix('.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print({k:report[k]for k in('status','main_catalog_entries','exact_base_pair_merge_exclusions','exact_gauge_transfers','exact_pilot_exclusion_replays')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--directory',type=Path,default=ROOT/'research_results/compact_campaign_20261001')
    p.add_argument('--output',type=Path,default=ROOT/'research_results/compact_campaign_20261001/round860_878_progress.json')
    a=p.parse_args();run(a.directory,a.output)
