"""Run a bounded native four-cell join; independently replay any full-care gain.

This extends completed three-cell joins,not the general all-width compiler.
All positive programs still require native leaf composition before promotion.
"""
from pathlib import Path
import argparse
import hashlib
import json
import struct
import subprocess
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_weighted_carry_cell_code import verify_program


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def write_worker_input(path,q,costs,seed):
    if(q.dtype!=np.uint64 or q.ndim!=2 or q.shape[1]!=4 or len(q)>60000
            or len(costs)!=len(q)or not 5<=len(seed)<=12
            or len(set(seed))!=len(seed)or not np.isin(costs,(0,1,2)).all()
            or any(not 0<=i<len(q)or costs[i]!=1 for i in seed)):
        raise ValueError('bounded exact weighted code and distinct one-state seed required')
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('wb')as f:
        f.write(struct.pack('<III',0x51424a34,len(q),len(seed)))
        for row,cost in zip(q,costs):f.write(struct.pack('<4QI',*map(int,row),int(cost)))
        f.write(struct.pack('<'+'I'*len(seed),*seed))


def reconstruct_program(q,costs,seed,mask,new):
    if not 0<mask<1<<len(seed)or len(new)!=4 or any(type(i)is not int or not 0<=i<len(q)for i in new):
        raise ValueError('literal four-cell exchange indices required')
    selected=set(seed)
    for j,i in enumerate(seed):
        if mask>>j&1:selected.symmetric_difference_update((i,))
    for i in new:selected.symmetric_difference_update((i,))
    if not selected or int(costs[list(selected)].sum())>=int(costs[seed].sum()):
        raise ValueError('four-cell exchange is not a strict output-cost reduction')
    if not np.array_equal(np.bitwise_xor.reduce(q[list(selected)],axis=0),np.bitwise_xor.reduce(q[seed],axis=0)):
        raise ValueError('four-cell exchange fails the complete exact quotient')
    return sorted(selected)


def control_problem():
    # Four new cells jointly replace five independent old outputs.
    values=[1<<j for j in range(8)]+[1|(1<<8),2|(1<<8),4|(1<<9),8|16|(1<<9)]
    q=np.asarray([[v,0,0,0]for v in values],dtype=np.uint64)
    return q,np.ones(len(q),dtype=np.uint8),list(range(8))


def run(source,problem,carry,cost_bank,seed_report,worker,output,*,seconds=180,threads=2,mode='scalar-pairs',control=False,hash_bits=64,resume=None):
    started=time.monotonic()
    if not 1<=seconds<=600 or not 1<=threads<=4:raise ValueError('bounded join settings required')
    if control:q,costs,seed=control_problem();metadata=dict(control=True);bank=None
    else:
        saved=json.loads(seed_report.read_text());data=json.loads(source.read_text());known=json.loads(carry.read_text())
        with np.load(cost_bank,allow_pickle=False)as f:bank={k:f[k]for k in f.files if k!='metadata'};metadata=json.loads(str(f['metadata']))
        if (metadata['source_sha256']!=sha(source)or metadata['problem_sha256']!=sha(problem)
                or metadata['carry_sha256']!=sha(carry)or saved['technology_bank_sha256']!=sha(cost_bank)):
            raise ValueError('bound actual care,technology bank,and known seed required')
        q=bank['quotients'];costs=bank['costs'];seed=saved['known_seed_indices']
        with np.load(problem,allow_pickle=False)as f:A=f['A'];N=f['inverse'];minor=f['minor_rows']
        if not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64)):raise ValueError('unimodular minor changed')
        carry_bits=np.asarray(data['carry_bits'],dtype=np.int64)
        verify_program(A,N,minor,carry_bits,bank,seed)
    input_path=output.with_suffix('.input.bin');raw_path=output.with_suffix('.native.json')
    write_worker_input(input_path,q,costs,seed)
    resume_name='-';resumed={}
    if resume is not None:
        previous=json.loads(resume.read_text())
        if(previous['input_sha256']!=sha(input_path)or previous['native_report']['hash_bits']!=hash_bits
                or previous['native_report']['mode']!=mode):raise ValueError('resume must preserve exact input,hash,andpattern mode')
        resume_path=output.with_suffix('.resume.bin');traces=previous['native_report']['traces']
        with resume_path.open('wb')as f:
            f.write(struct.pack('<I',len(traces)))
            for trace in traces:
                name=trace['pattern'];length=int(np.sum(costs==(2 if name=='1122'else 1)))
                rows=list(range(length))if trace['complete']else trace.get('completed_outer_rows',[])
                if len(set(rows))!=len(rows)or any(type(i)is not int or not 0<=i<length for i in rows):raise ValueError('invalid resumed completed row list')
                flags=bytearray(length)
                for i in rows:flags[i]=1
                f.write(struct.pack('<II',int(name),length));f.write(flags);resumed[name]=len(rows)
        resume_name=str(resume_path)
    subprocess.run([str(worker),str(input_path),str(raw_path),str(seconds),str(threads),mode,str(hash_bits),resume_name],check=True,timeout=seconds+30)
    raw=json.loads(raw_path.read_text())
    result=dict(format='cryptoqubo.weighted-four-cell-exchange.v1',
        status='complete_four_cell_family_no_gain'if raw['complete']else'four_cell_family_unresolved_NOT_infeasibility',
        control=control,worker_sha256=sha(worker),input_sha256=sha(input_path),native_report=raw,
        known_output_cost=int(costs[seed].sum()),public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if resume is not None:result.update(resume_report_sha256=sha(resume),resumed_completed_outer_rows=resumed,
        old_partial_queries_without_row_checkpoints_NOT_reused=True)
    if not control:result.update(source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),technology_bank_sha256=sha(cost_bank))
    if raw['found']:
        chosen=reconstruct_program(q,costs,seed,raw['target_old_mask'],raw['new_indices'])
        result.update(status='verified_weighted_carry_program_REQUIRES_native_compilation',selected_technology_indices=chosen,best_cost=int(costs[chosen].sum()))
        if not control:
            result.update(source_metadata=metadata,parent_base=data['parent_base'],reference_sha256=known['reference_sha256'],
                parent_carry_sha256=known['parent_carry_sha256'],parent_proof_sha256=known['parent_proof_sha256'],
                **verify_program(A,N,minor,carry_bits,bank,chosen))
    if control and not raw['found']:raise ValueError('native four-cell positive control failed')
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','best_cost','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry','cost-bank','seed-report'):p.add_argument('--'+name,type=Path)
    for name in('worker','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=180);p.add_argument('--threads',type=int,default=2)
    p.add_argument('--mode',choices=('scalar-pairs','counter-pairs'),default='scalar-pairs')
    p.add_argument('--control',action='store_true');p.add_argument('--hash-bits',type=int,default=64)
    p.add_argument('--resume',type=Path)
    a=p.parse_args();run(a.source,a.problem,a.carry,a.cost_bank,a.seed_report,a.worker,a.output,
        seconds=a.seconds,threads=a.threads,mode=a.mode,control=a.control,hash_bits=a.hash_bits,resume=a.resume)
