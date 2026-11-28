"""Symmetry-guided3->2 carry scout:8 encoder families, odd shared gauges.

The fixed single-output windows are exactly obstructed. Here use TWO fresh
count bits, P(S-2u-4v), with S(x)+S(!x)=7. An odd output gauge makes the
required parity even; both count bits can then be self-dual. LP first,
integer replay on ALL8192 parent rows. A positive requires leaf compilation.
"""
from pathlib import Path
import argparse
import itertools
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.quaternary_carry_fit import relaxed_fit,integer_fit,verify_form
from compiler.count_parity_symmetry import selfdual_three_state_encoders
from compiler.affine_count_circuit import literal
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():raise ValueError('fresh immutable joint-count scout required')
    source=ROOT/'research_results/compact_campaign_20261001/round1964/compact.json'
    if sha(source)!='ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
        raise ValueError('reviewed seven-state carry source changed')
    raw=json.loads(source.read_bytes())['records'][1]['candidate'];parent=raw['affine_port_lift']['parent']
    proof=verify_shared_leaf_certificate(parent);words=np.asarray(proof['all_zero_words'],dtype=np.uint64)
    n=parent['variables'];mask=(1<<n)-1
    if set(map(int,words))!={int(w)^mask for w in words}:raise ValueError('parent chart is not complement closed')
    B=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64);half=B[:,0]==0
    cells=raw['affine_port_lift']['cells'];columns=[]
    for cell in cells:
        total=np.zeros(len(B),dtype=np.int64)
        for j,p in enumerate(cell['inputs']):
            p=literal(p,cell['phase']>>j&1);values=np.full(len(B),p['constant'],dtype=np.int64)
            for i,v in p['terms']:values+=v*B[:,i]
            if np.any((values!=0)&(values!=1))or 2*p['constant']+sum(v for _,v in p['terms'])!=1:
                raise ValueError('source count input is not Boolean and self-dual')
            total+=values
        columns.append(total//2)
    groups=list(itertools.combinations(range(7),3))
    support=[{i for p in c['inputs']for i,_ in p['terms']}for c in cells]
    groups.sort(key=lambda g:(len(set.union(*(support[i]for i in g))),g))
    tables=selfdual_three_state_encoders();cases=[]
    for group in groups:
        frequency={i:sum(i in support[j]for j in group)for i in set.union(*(support[j]for j in group))}
        gauges=sorted(frequency,key=lambda i:(-frequency[i],i))[:3]
        for gauge in gauges:
            for table in tables:cases.append((group,gauge,table))
    report=dict(status='selfdual_two_output_count_scout_running',source_sha256=sha(source),
        source_variables=44,case_count=len(cases),encoder_families=list(tables),cases=[],winner=None,
        no_output_swap_symmetry_assumed=True,only_complement_both_outputs_pruned=True,
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report);start=time.monotonic();deadline=start+90;integer_calls=0
    import gurobipy as gp
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for group,gauge,table in cases:
            if time.monotonic()>=deadline:break
            state=sum(columns[i]<<j for j,i in enumerate(group));parity=sum(columns[i]for i in group)%2
            U=(table>>state)&1;V=U^parity^B[:,gauge];K=U+2*V
            result=relaxed_fit(B[half],K[half],seconds=.25,outputs=2,complement_sum=7)
            row=dict(group=list(group),odd_output_gauge_axis=gauge,encoder_table=table,LP=result);form=result['form']
            if form is None and result['status']=='LP_feasible_integer_recovery_needed'and integer_calls<8:
                decision=integer_fit(B[half],K[half],env,seconds=2,coefficient_cap=16,outputs=2,complement_sum=7)
                integer_calls+=1;row['integer_recovery']=decision;form=decision['form']
            if form is not None:
                if not verify_form(B,K,tuple(form),outputs=2)or 2*form[0]+sum(form[1:])!=7:
                    raise ValueError('joint count failed exact complete chart or complement-sum replay')
                row.update(form=form,status='exact3_to2_count_REQUIRES_compilation',predicted_physical_variables=43)
                report['winner']=row
            report['cases'].append(row)
            if len(report['cases'])%32==0:atomic_json(output,report)
            if report['winner']is not None:break
    report.update(status='finite_selfdual_two_output_count_scout_finished',seconds=time.monotonic()-start,
        integer_recovery_calls=integer_calls,all_proposed_cases_examined=len(report['cases'])==len(cases),
        negative_LP_screens_NOT_exact_infeasibility=True)
    atomic_json(output,report)
    print('SELFDUAL_TWO_OUTPUT',report['winner'],'cases',len(report['cases']),'of',len(cases),'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
