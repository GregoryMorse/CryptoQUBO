"""General3->2 relation cells on the actual two smallest ten-input cuts.

The one-count-root grammar is NOT imposed. First screen joint affine energy
differences with shared output coupling; then synthesize a general quadratic
nonnegative on all4096 local assignments. All128 self-dual4-input encoder
tables (old3states plus odd gauge), up to complement BOTH outputs, are allowed.
Any accepted cell still requires whole-leaf compilation and typed proof.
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
from compiler.promised_counter_cell import synthesize
from compiler.affine_count_circuit import literal
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def joint_difference_possible(B,codes):
    from scipy.optimize import linprog
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B));d=A.shape[1]
    U=codes&1;V=codes>>1;zero=np.zeros_like(A)
    inequalities=-np.vstack(((1-2*U[:,None])*np.column_stack((A,zero,V)),
                            (1-2*V[:,None])*np.column_stack((zero,A,U))))
    result=linprog(np.zeros(2*d+1),A_ub=inequalities,b_ub=-np.ones(2*len(B)),
        bounds=[(None,None)]*(2*d+1),method='highs',options={'threads':1,'time_limit':.15})
    return bool(result.success),int(result.status)


def run(output):
    if output.exists():raise ValueError('fresh immutable ten-input relation scout required')
    source=ROOT/'research_results/compact_campaign_20261001/round1964/compact.json'
    if sha(source)!='ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
        raise ValueError('reviewed carry source changed')
    child=json.loads(source.read_bytes())['records'][1]['candidate'];parent=child['affine_port_lift']['parent']
    proof=verify_shared_leaf_certificate(parent);words=np.asarray(proof['all_zero_words'],dtype=np.uint64)
    B=((words[:,None]>>np.arange(parent['variables'],dtype=np.uint64))&1).astype(np.int64)
    cells=child['affine_port_lift']['cells'];columns=[]
    for cell in cells:
        total=np.zeros(len(B),dtype=np.int64)
        for j,p in enumerate(cell['inputs']):
            p=literal(p,cell['phase']>>j&1);values=np.full(len(B),p['constant'],dtype=np.int64)
            for i,v in p['terms']:values+=v*B[:,i]
            if np.any((values!=0)&(values!=1)):raise ValueError('source input is not Boolean')
            total+=values
        columns.append(total//2)
    support=[{i for p in c['inputs']for i,_ in p['terms']}for c in cells]
    groups=[g for g in itertools.combinations(range(7),3)if len(set.union(*(support[i]for i in g)))==10]
    if groups!=[(0,2,3),(3,5,6)]:raise ValueError('reviewed smallest window census changed')
    tables=[t for t in range(1<<15)if all((t>>w&1)!=(t>>(w^15)&1)for w in range(16))]
    def table_key(t):
        deps=[any((t>>w&1)!=(t>>(w^(1<<i))&1)for w in range(16))for i in range(4)]
        return (not deps[3],sum(deps),t)
    tables.sort(key=table_key)
    report=dict(status='ten_input_general_joint_cell_scout_running',source_sha256=sha(source),groups=groups,
        encoder_families=len(tables),joint_difference_screens=0,screen_passes=0,full_cell_LP_attempts=0,
        joint_difference_status_counts={},
        full_local_cube_size=4096,records=[],winner=None,public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False,negative_screens_NOT_exact_UNSAT=True)
    start=time.monotonic();deadline=start+90
    for group in groups:
        axes=sorted(set.union(*(support[i]for i in group)));patterns=sum(B[:,i]<<j for j,i in enumerate(axes))
        values,chosen,inverse=np.unique(patterns,return_index=True,return_inverse=True)
        cutB=B[chosen][:,axes];state=sum(columns[i]<<j for j,i in enumerate(group));parity=sum(columns[i]for i in group)%2
        frequency={i:sum(i in support[j]for j in group)for i in axes}
        for gauge in sorted(axes,key=lambda i:(-frequency[i],i))[:3]:
            for table in tables:
                if time.monotonic()>=deadline or report['full_cell_LP_attempts']>=128:break
                U=(table>>(state+8*B[:,gauge]))&1;V=U^parity^B[:,gauge];codes=U+2*V
                if not np.array_equal(codes,codes[chosen][inverse]):raise ValueError('input cut does not determine output relation')
                possible,status=joint_difference_possible(cutB,codes[chosen]);report['joint_difference_screens']+=1
                report['joint_difference_status_counts'][str(status)]=report['joint_difference_status_counts'].get(str(status),0)+1
                if not possible:continue
                report['screen_passes']+=1;care={int(w):int(v)for w,v in zip(values,codes[chosen])}
                result=synthesize(10,care,seconds=.4,maximum_inputs=10);report['full_cell_LP_attempts']+=1
                row=dict(group=list(group),axes=axes,gauge_axis=gauge,encoder_table=table,
                    reachable_contexts=len(care),status=result['status'])
                if result['candidate']is not None:
                    row.update(cell=result['candidate'],status='exact_general3_to2_cell_REQUIRES_compilation',
                        predicted_physical_variables=43)
                    report['winner']=row
                report['records'].append(row);atomic_json(output,report)
                if report['winner']is not None:break
            if report['winner']is not None or time.monotonic()>=deadline:break
        if report['winner']is not None or time.monotonic()>=deadline:break
    report.update(status='finite_ten_input_general_joint_cell_scout_finished',seconds=time.monotonic()-start)
    atomic_json(output,report)
    print('TEN_INPUT_GENERAL_JOINT',report['winner'],'screens',report['joint_difference_screens'],
        'passes',report['screen_passes'],'fullLP',report['full_cell_LP_attempts'],'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
