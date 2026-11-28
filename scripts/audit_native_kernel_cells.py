"""Independent native active-cube/care audits and partial-cover comparison."""
from pathlib import Path
from itertools import combinations
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def energy(q,bits):
    n=bits.shape[1];E=np.full(len(bits),q[-1],dtype=np.int64)
    for i,v in enumerate(q[:n]):
        if v:E+=int(v)*bits[:,i]
    for(i,j),v in zip(combinations(range(n),2),q[n:-1]):
        if v:E+=int(v)*bits[:,i]*bits[:,j]
    return E


def run(kernel,checkpoint,result,partial,output):
    started=time.monotonic();saved=json.loads(result.read_text());source=json.loads(checkpoint.read_text());bank=json.loads(kernel.read_text());root=json.loads(partial.read_text())
    if(saved['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest()or saved['checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest()
            or source['kernel_sha256']!=saved['kernel_sha256']or saved['source_query']!=source['source_query']):raise ValueError('native cell source binding differs')
    n=source['core_variables'];words=source['complete_good_zero_words'];bits=np.asarray([[w>>i&1 for i in range(n)]for w in words],dtype=np.int64)
    wrong=bits.copy();wrong[:,-1]^=1;B=np.asarray(bank['basis'],dtype=np.int64);total=np.zeros(len(bits),dtype=bool);records=[]
    positions={ij:n+k for k,ij in enumerate(combinations(range(n),2))}
    for cell in saved['cells']:
        q=cell['native_coefficients'];axes=cell['active_axes'];small=cell['primitive_coefficients'];a=len(axes)
        if any(type(v)is not int for v in(*q,*small,*axes))or len(set(axes))!=a or any(not 0<=i<n for i in axes):raise ValueError('exact aligned native cell required')
        expected=[0]*(n*(n+1)//2+1);expected[-1]=small[-1]
        for i,v in zip(axes,small[:a]):expected[i]=v
        for(i,j),v in zip(combinations(axes,2),small[a:-1]):expected[positions[i,j]]=v
        if q!=expected:raise ValueError('cell has unaccounted off-support coefficients')
        p=cell['proposal']
        raw=B[p['row']]if p['kind']=='single_basis_row'else sum(int(v)*B[i]for i,v in zip(p['rows'],p['weights']))
        normalized=raw//gcd(*map(int,raw))
        if not(np.array_equal(q,normalized)or np.array_equal(q,-normalized)):raise ValueError('stored cell is not the claimed exact lattice proposal')
        cube=np.asarray([[w>>i&1 for i in range(a)]for w in range(1<<a)],dtype=np.int64);E=energy(small,cube)
        if np.min(E)<0 or np.any(energy(q,bits)):raise ValueError('native cell fails full active cube or complete required zero graph')
        bad=energy(q,wrong)
        if np.any(bad<0)or list(map(int,np.flatnonzero(bad)))!=cell['covered_wrong_rows']:raise ValueError('partial wrong-output coverage differs')
        total|=bad>0;records.append(dict(variables=a,native_maxQ=max(map(abs,q)),primitive_assignments_checked=len(E),covered_wrong_rows=int(np.sum(bad>0)),
                                      full_native_Boolean_nonnegativity_proved=True,wrong_row18_excluded=bool(bad[18]>0)))
    if list(map(int,np.flatnonzero(total)))!=saved['covered_wrong_rows']:raise ValueError('aggregate partial coverage differs')
    case=root['queries'][0]
    if any(case[k]!=source['source_query'][k]for k in('pair','phase_mask','retained_input_axes')):raise ValueError('old partial roots belong to another chart')
    D=np.column_stack([np.ones(len(bits),dtype=np.int64),bits[:,:-1]])
    old=np.zeros(len(bits),dtype=np.int64)
    for form in case['roots']:
        image=(1-2*bits[:,-1])*(D@np.asarray(form,dtype=np.int64))
        if np.any((image!=0)&(image!=1)):raise ValueError('old partial root premise changed')
        old+=image
    report=dict(status='native_partial_cells_independently_globally_verified',result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),cells=records,
                complete_good_rows=len(bits),new_cell_union_covered_rows=int(np.sum(total)),old_greedy_root_covered_rows=int(np.sum(old>0)),
                newly_covered_beyond_old_greedy_roots=int(np.sum(total&(old==0))),combined_covered_rows=int(np.sum(total|(old>0))),
                combined_remaining_rows=int(np.sum(~(total|(old>0)))),full_modular_leaf_NOT_proved=True,
                wrong_row18_still_uncovered=not bool(total[18]or old[18]),seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('kernel','checkpoint','result','partial','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.kernel,a.checkpoint,a.result,a.partial,a.output)
