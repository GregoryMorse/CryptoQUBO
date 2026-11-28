"""Replay interval inequalities with literal Python integer arithmetic."""
from pathlib import Path
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_all_retained_count import load_case,sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def verify(B,cut,truth=None):
    rows=cut['rows'];weights=cut['weights']
    if len(set(rows))!=len(rows)or len(rows)!=len(weights)or not rows:raise ValueError('malformed dependency')
    if any(type(w)is not int or not w for w in weights):raise ValueError('literal nonzero integer weights required')
    if any(sum(w*int(B[i,j])for i,w in zip(rows,weights))for j in range(B.shape[1])):raise ValueError('retained interval dependency failed exact annihilation')
    N=sum(-w for w in weights if w<0)
    if N!=cut['negative_weight_sum']:raise ValueError('interval capacity differs')
    if truth is not None and 2*sum(w*int(truth[i])for i,w in zip(rows,weights))<=N:raise ValueError('cut does not refute recorded phase')
    return True


def run(base,output):
    started=time.monotonic();args=(base/'round902/atoms7.json',base/'round970/root_problem.npz',base/'round948/carry8.json',base/'round1025/enriched_costs.npz',base/'round1026/mip.json')
    reports=[];frames={}
    for teacher,number in(('technology',1046),('published',1054)):
        _,A,N,minor,forms,old,_=load_case(*args,teacher=teacher);frames[teacher]=(A,N,minor,old);saved=json.loads((base/f'round{number}/portfolio.json').read_text());count=0
        for record in saved['queries']:
            mask=record['removed_mask'];retained=[j for j in range(len(forms))if not(mask>>j&1)];B=np.column_stack([A,old[:,retained]])
            truth=np.bitwise_xor.reduce(old[:,[j for j in range(len(forms))if mask>>j&1]],axis=1)
            if record['phase_kind']=='canonical':truth^=A@(N@truth[minor]%2)%2
            cut=record.get('exact_interval_cut')
            if cut is None:raise ValueError('portfolio contains an unverified rejection')
            verify(B,cut,truth);count+=1
        reports.append(dict(round=number,teacher=teacher,exact_phase_rejections_replayed=count,report_sha256=sha(base/f'round{number}/portfolio.json')))
    A,N,minor,old=frames['technology'];phase_reports=[]
    for mask in(96,160,9,3):
        path=base/f'round1047/mask{mask}.json';saved=json.loads(path.read_text());retained=[j for j in range(old.shape[1])if not(mask>>j&1)];B=np.column_stack([A,old[:,retained]])
        for record in saved['cuts']:verify(B,record['dependency'])
        phase_reports.append(dict(removed_mask=mask,universal_interval_cuts_replayed=len(saved['cuts']),status=saved['status'],checkpoint_sha256=sha(path),
            scope='Legacy technology teacher ONLY;not published teacher.'))
    result=dict(format='cryptoqubo.independent-retained-interval-cut-audit.v1',status='all_recorded_interval_cuts_integer_replayed',
        phase_portfolios=reports,phase_master_checkpoints=phase_reports,
        exact_integer_identity='B.T*w=0 and0<=B*c-2v<=1 imply2*w.v<=sum(-w_i for negativew_i).',
        no_LP_or_SAT_or_integer_solver_called=True,all_phase_master_statuses_unresolved_NOT_infeasibility=True,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(status=result['status'],portfolio_cuts=sum(r['exact_phase_rejections_replayed']for r in reports),master_cuts=sum(r['universal_interval_cuts_replayed']for r in phase_reports),seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.base,a.output)
