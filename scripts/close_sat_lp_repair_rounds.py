"""Independently audit rounds268..272 and record actual catalog replacements.

The additional Gray-code evaluator uses Python integers, incremental decoded
sums, and adjacency-list energy updates: no QUBO feature-matrix evaluator.
All exact Farkas clauses are independently replayed; partial/time-limited
results stay unresolved. Historical reports and incumbents are preserved.
"""
from pathlib import Path
import hashlib
import json
from math import gcd
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,score
from scripts.search_dyadic_sat_lp_any import verify_report
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from sat_qubo.modular_cache import load_modular_cache


def gray_energies(left,right,coefficients):
    width=len(left)+len(right)
    if not 1<=width<=20 or len(coefficients)!=width*(width+1)//2+1:
        raise ValueError('small complete audit and correct coefficient vector required')
    if any(type(c) is not int for c in coefficients):raise ValueError('Python integer coefficients required')
    neighbors=[[] for _ in range(width)];index=width
    for i in range(width):
        for j in range(i+1,width):
            coupling=coefficients[index];index+=1
            if coupling:neighbors[i].append((j,coupling));neighbors[j].append((i,coupling))
    word=0;energy=coefficients[-1];x=y=0
    yield word,energy,x,y
    for step in range(1,1<<width):
        mask=step&-step;bit=mask.bit_length()-1;direction=-1 if word&mask else 1
        slope=coefficients[bit]+sum(c for j,c in neighbors[bit] if word&(1<<j))
        energy+=direction*slope
        if bit<len(left):x+=direction*left[bit]
        else:y+=direction*right[bit-len(left)]
        word^=mask
        yield word,energy,x,y


def independent_product_audit(record):
    if record.get('auxiliary_bits',0) or record.get('left_offset',0) or record.get('right_offset',0):
        raise ValueError('this independent audit is disjoint aux0 with zero offsets')
    if record['target']!=1:raise ValueError('unit-target audit only')
    left,right=record['left_basis'],record['right_basis'];n=record['modulus']
    for basis in (left,right):
        sums=[0]
        for weight in basis:sums+= [(value+weight)%n for value in list(sums)]
        if set(sums)!=set(range(n)):raise ValueError('incomplete residue interface')
    covered=set();zero_states=0;minimum=None;invalid_minimum=None
    for word,energy,x,y in gray_energies(left,right,record['coefficients']):
        minimum=energy if minimum is None else min(minimum,energy)
        valid=(x*y)%n==1
        if energy<0 or (not valid and energy<1):raise ValueError('invalid Gray-code energy at word'+str(word))
        if not valid:invalid_minimum=energy if invalid_minimum is None else min(invalid_minimum,energy)
        if energy==0:covered.add((x%n,y%n));zero_states+=1
    expected={(a,pow(a,-1,n)) for a in range(n) if gcd(a,n)==1}
    if covered!=expected:raise ValueError('missing or invalid decoded inverse unit pair')
    return dict(independent_Python_integer_Gray_code_audit=True,assignments=1<<(len(left)+len(right)),
        covered_unit_pairs=len(covered),zero_states=zero_states,minimum_energy=minimum,
        minimum_invalid_energy=invalid_minimum)


def run():
    base=ROOT/'research_results/compact_campaign_20261001';campaigns={};replays={}
    portfolio=json.loads((base/'round264/parent512_portfolio.json').read_text())
    for number in range(268,273):
        folder=base/f'round{number}';summary=json.loads((folder/'campaign_summary.json').read_text())
        if summary['status']!='complete' or any(j['returncode'] for j in summary['jobs']):
            raise ValueError('all jobs must be successful terminal jobs and retrieved')
        events=dict(line.split() for line in summary['final_memory_events'].splitlines())
        if any(int(events.get(key,0)) for key in ('high','max','oom','oom_kill','oom_group_kill')):
            raise ValueError('unexpected memory pressure or OOM event')
        campaigns[str(number)]=summary
        if number in (268,269,271):
            rows=[]
            for path in sorted(folder.glob('*.json')):
                if path.name=='campaign_summary.json':continue
                record=json.loads(path.read_text())
                if path.name=='positive_control.json':
                    parent=compile_shared_inverse_leaf(512);source_name=path.name
                else:
                    index=int(path.name.split('_')[1]);parent=portfolio['representatives'][index]['certificate'];source_name=path.name
                source=json.loads((base/'round267'/source_name).read_text())
                replay=verify_report(parent,source,record)
                rows.append(dict(file=str(path.relative_to(ROOT)),status=record['status'],
                    stop_reason=record['stop_reason'],LPs_solved=record['LPs_solved'],seconds=record['seconds'],
                    certificate_methods={method:sum(c.get('recovery_method', 'legacy_rational')==method
                        for c in record['exact_Farkas_conflicts']) for method in
                        sorted({c.get('recovery_method','legacy_rational') for c in record['exact_Farkas_conflicts']})},
                    independent_replay=replay))
            replays[str(number)]=rows
    control=json.loads((base/'round272/positive_control.json').read_text())
    if control['status']!='positive_control_verified':raise ValueError('repair positive control failed')
    control_audit=independent_product_audit(control)
    before=load_modular_cache(base/'catalog_before_round272.json');current=load_modular_cache()
    if set(before)!=set(current):raise ValueError('unexpected catalog modulus additions/removals')
    changed={key for key in current if current[key]!=before[key]}
    if changed!={(61,1,False),(71,1,False)}:raise ValueError('unexpected catalog edits to reconcile')
    replacements=[]
    for name in ('prime61.json','prime71_wide.json'):
        record=json.loads((base/'round272'/name).read_text());key=(record['modulus'],1,False)
        if record['status']!='sat' or tuple(current[key][6])!=tuple(record['coefficients']):
            raise ValueError('verified candidate is not the published incumbent')
        audit=independent_product_audit(record)
        if score(current[key][6])>=score(before[key][6]):raise ValueError('published replacement is not lexicographically better')
        replacements.append(dict(modulus=key[0],target=1,total_variables=len(current[key][2])+len(current[key][3]),
            auxiliary_bits=0,before_score=score(before[key][6]),after_score=score(current[key][6]),independent_audit=audit,
            variable_optimality_proved=False,coefficient_optimality_proved=False))
    names=('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')
    sha={name:hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest() for name in names}
    prior=json.loads((base/'catalog_progress_round265_267.json').read_text())['public_catalog_SHA256']
    if any(sha[name]!=prior[name] for name in names[1:]):raise ValueError('unrelated catalogs changed externally')
    next_priority=(
        'Coefficient-neighborhood repair produced two real finite replacements (61Q74 and71Q3916), '
        'but fixed-transversal LP bounds53Q149/59Q79.945/61Q66.5/71Q1958.2 are not low-Q families. '
        'Do not repeat unseeded global coefficient polish on these same charts. Preserve both new integer seeds. '
        'For the compact dyadic ANY frontier, 8000 exactly-certified SAT-LP conflicts cost12-14seconds/lane '
        'but no closure: strengthen/minimize Farkas zero supports and resume saved sound clauses, '
        'rather than restart unchanged selectors or simply extend time limits. Test controls and replay '
        'all clauses; restrict negatives to fixed decoders/phase/domain, not global radices. '
        'A new14physical1024 leaf or collective state retirement is still needed for a useful width recurrence.')
    report=dict(format='cryptoqubo.SAT-LP-integral-repair-closeout.v1',goal_status='active',
        improved_catalog_entries=2,new_catalog_moduli=0,new_uniform_linear_family=False,
        replacements=replacements,positive_repair_control_audit=control_audit,
        exact_conflict_replays=replays,campaigns=campaigns,public_catalog_SHA256=sha,
        all_owned_campaigns_terminal=True,complete_results_and_logs_retrieved=True,
        maximum_sampled_owned_memory_bytes=max(s['peak_cgroup_bytes'] for s in campaigns.values()),
        minimum_system_available_bytes=min(s['minimum_system_available_bytes'] for s in campaigns.values()),
        per_campaign_memory_max_bytes=16*(1<<30),per_campaign_memory_high_bytes=12*(1<<30),swap_max_bytes=0,
        maximum_simultaneous_owned_hard_caps_bytes=32*(1<<30),per_campaign_affinity_cores=6,
        execution_server='157.181.172.78',forbidden_server_never_contacted='157.181.172.80',next_priority=next_priority)
    atomic_json(base/'catalog_progress_round268_272.json',report)
    path=base/'campaign_ledger.json';ledger=json.loads(path.read_text())
    ledger.update(round268_to272_closeout=report,next_priority_after272=next_priority,
        latest_state_compression_campaign_manifest='round271_manifest.json',
        latest_coefficient_repair_campaign_manifest='round272_manifest.json',
        current_main_JSON_SHA256=sha[names[0]],goal_status='active',latest_owned_running_campaigns=0)
    atomic_json(path,ledger)
    print(dict(improved_catalog_entries=2,new_catalog_moduli=0,replacements=replacements,
        all_campaigns_terminal=True,goal_status='active'),flush=True)


if __name__=='__main__':run()
