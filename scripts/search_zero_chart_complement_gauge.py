"""Search certified zero-chart complement gauges without a full cube scan.

Keep both fixed offset bits unflipped and complement COPY partners together.
Move the affine offset into the first fixed radix digit. A full independent
proof-chain and exact coefficient/semantic transport audit is mandatory later.
Literal maxQ can improve;Ising field/coupler magnitudes and graph do NOT.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source_proof,output):
    started=time.monotonic();source=json.loads(source_proof.read_text());old=source['disjoint_leaf'];n=old['existing_variables'];m=old['modulus'];split=len(old['left_basis'])
    if (m,n)!=(32768,57)or old['auxiliary_bits']:raise ValueError('explicit finite57port zero-auxiliary source required')
    q=old['coefficients'];linear=np.asarray(q[:n],dtype=np.int64);J=np.zeros((n,n),dtype=np.int64)
    for(i,j),v in zip(combinations(range(n),2),q[n:-1]):J[i,j]=J[j,i]=v
    zeros=np.asarray(old['verification']['all_zero_words'],dtype=np.uint64)
    if len(zeros)!=m//2:raise ValueError('complete finite source zero proposal required')
    clear=np.uint64((1<<n)-1-(1<<0)-(1<<split));gauges=zeros&clear
    G=((gauges[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64);neighbors=G@J
    constants=q[-1]+G@linear+(G*neighbors).sum(axis=1)//2
    lin=(1-2*G)*(linear+neighbors);pair_cap=int(np.max(np.abs(J)));pair_nnz=int(np.count_nonzero(J)//2);pair_l1=int(np.abs(J).sum()//2)
    caps=np.maximum(np.maximum(np.abs(lin).max(axis=1),np.abs(constants)),pair_cap)
    nnz=(lin!=0).sum(axis=1)+pair_nnz+(constants!=0);l1=np.abs(lin).sum(axis=1)+pair_l1+np.abs(constants)
    at=min(range(len(gauges)),key=lambda j:(int(caps[j]),int(nnz[j]),int(l1[j]),int(gauges[j])));gauge=int(gauges[at])
    bits=[gauge>>i&1 for i in range(n)];newq=restrict_coefficients(q,[(i,b,1-2*b)for i,b in enumerate(bits)],n)
    bases=[]
    for start,basis in((0,old['left_basis']),(split,old['right_basis'])):
        offset=(basis[0]+sum(w*bits[start+j]for j,w in enumerate(basis)if j))%m
        bases.append([offset,*[(w*(1-2*bits[start+j]))%m for j,w in enumerate(basis)if j]])
    updated=dict(modulus=m,target=1,existing_variables=n,auxiliary_bits=0,left_basis=bases[0],right_basis=bases[1],
        coefficients=list(newq),copy_pairs=old['copy_pairs'],max_abs_coefficient=max(map(abs,newq)),
        nonzero_coefficients=sum(v!=0 for v in newq),coefficient_l1=sum(map(abs,newq)),
        verification=dict(status='coordinate_gauge_candidate_REQUIRES_independent_transport_proof',all_zero_words=sorted(int(w)^gauge for w in zeros)))
    result=dict(format='cryptoqubo.zero-chart-complement-gauge-candidate.v1',status='finite_gauge_candidate_REQUIRES_independent_transport_proof',
        source_proof_sha256=hashlib.sha256(source_proof.read_bytes()).hexdigest(),source_modulus=m,gauge_word=gauge,
        searched_zero_gauges=len(gauges),gauges_attaining_best_maxQ=int(np.sum(caps==caps[at])),
        invariant_max_abs_coupler=pair_cap,maxQ_optimal_over_ALL_complement_gauges_if_attains_coupler_bound=(int(caps[at])==pair_cap),
        NNZ_and_L1_tie_breaks_only_searched_zero_gauges_NOT_all_gauges=True,
        old_score=[max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q))],new_score=[max(map(abs,newq)),sum(v!=0 for v in newq),sum(map(abs,newq))],
        disjoint_leaf=updated,physical_Ising_magnitudes_and_graph_NOT_improved=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    if output.exists():raise ValueError('fresh immutable gauge candidate required')
    atomic_json(output,result);print({k:result[k]for k in('gauge_word','old_score','new_score','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-proof',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.source_proof,a.output)
