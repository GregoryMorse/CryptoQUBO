"""Independently prove a finite complement-gauge transport of the full leaf.

Replay the original composed proof chain,check every transformed coefficient
with scalar identities,prove decoder transport with fixed odd offset digits,
and regenerate ALL transformed zeros/unit inverse pairs. No2^57cube claim.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_composed_frontier_chain import run as replay_source
from scripts.polish_streaming_fixed_leaf import atomic_json


def verify_scalar_transport(oldq,newq,n,gauge):
    if (len(oldq)!=n*(n+1)//2+1 or len(newq)!=len(oldq)or any(type(v)is not int for v in(*oldq,*newq))
            or type(gauge)is not int or not 0<=gauge<1<<n):raise ValueError('literal full integer gauge coefficients required')
    bits=[gauge>>i&1 for i in range(n)];neighbors=[0]*n;constant=oldq[-1]+sum(a*b for a,b in zip(oldq[:n],bits));position=n
    for i,j in combinations(range(n),2):
        value=oldq[position];constant+=value*bits[i]*bits[j];neighbors[i]+=value*bits[j];neighbors[j]+=value*bits[i]
        if newq[position]!=(1-2*bits[i])*(1-2*bits[j])*value:raise ValueError('quadratic gauge identity failed')
        position+=1
    if constant!=newq[-1]or any(newq[i]!=(1-2*bits[i])*(oldq[i]+neighbors[i])for i in range(n)):
        raise ValueError('constant/linear gauge identity failed')
    return dict(all_scalar_coefficients_exactly_verified=True,Boolean_cube_bijection=True,full_cube_enumeration_NOT_required=True)


def run(reference,parent_carry,parent_proof,carry,source_proof,candidate,output):
    started=time.monotonic();inherited=replay_source(reference,parent_carry,parent_proof,carry,source_proof,output.with_suffix('.source-replay.json'))
    source=json.loads(source_proof.read_text());saved=json.loads(candidate.read_text());old=source['disjoint_leaf'];new=saved['disjoint_leaf']
    if saved['source_proof_sha256']!=hashlib.sha256(source_proof.read_bytes()).hexdigest():raise ValueError('source proof changed')
    n=old['existing_variables'];m=old['modulus'];split=len(old['left_basis']);gauge=saved['gauge_word'];bits=[gauge>>i&1 for i in range(n)]
    if((m,n)!=(32768,57)or new['existing_variables']!=n or new['modulus']!=m or new['target']!=1 or new['auxiliary_bits']
            or bits[0]or bits[split]or new['copy_pairs']!=old['copy_pairs']or any(bits[a]!=bits[b]for a,b in old['copy_pairs'])):
        raise ValueError('fixed offset digits and all COPY partner gauges must be preserved')
    identity=verify_scalar_transport(old['coefficients'],new['coefficients'],n,gauge)
    for start,name in((0,'left_basis'),(split,'right_basis')):
        before=old[name];after=new[name]
        if (len(after)!=len(before)or before[0]%2!=1 or after[0]%2!=1
                or any(w%2 for w in before[1:])or any(w%2 for w in after[1:])
                or any(type(w)is not int or not 0<w<m for w in after)):
            raise ValueError('explicit nonzero odd-offset/even-radix interface required')
        shift=sum(before[j]*bits[start+j]for j in range(1,len(before)))
        if after[0]!=(before[0]+shift)%m or any(after[j]!=((1-2*bits[start+j])*before[j])%m for j in range(1,len(before))):
            raise ValueError('affine decoder transport identity failed')
        residues={0}
        for w in after:residues|={(value+w)%m for value in tuple(residues)}
        if len(residues)!=m:raise ValueError('transported radix does not cover every residue')
    oldzeros=old['verification']['all_zero_words'];zeros=sorted({int(w)^gauge for w in oldzeros})
    if (len(zeros)!=inherited['actual_raw_zeroes']or zeros!=new['verification']['all_zero_words']
            or any(not(w&1 and w>>split&1)for w in zeros)):
        raise ValueError('complete transported zero set or fixed offset bits differ')
    words=np.asarray(zeros,dtype=np.uint64);energy=np.full(len(words),new['coefficients'][-1],dtype=np.int64)
    for i,v in enumerate(new['coefficients'][:n]):
        if v:energy+=v*((words>>np.uint64(i))&np.uint64(1)).astype(np.int64)
    for(i,j),v in zip(combinations(range(n),2),new['coefficients'][n:-1]):
        if v:energy+=v*(((words>>np.uint64(i))&(words>>np.uint64(j)))&np.uint64(1)).astype(np.int64)
    if np.any(energy):raise ValueError('transported zero has nonzero integer energy')
    decoded=[]
    for start,name in((0,'left_basis'),(split,'right_basis')):
        value=np.zeros(len(words),dtype=np.int64)
        for j,weight in enumerate(new[name]):value+=weight*((words>>np.uint64(start+j))&np.uint64(1)).astype(np.int64)
        decoded.append(value%m)
    pairs=set(zip(map(int,decoded[0]),map(int,decoded[1])))
    if pairs!={(x,pow(x,-1,m))for x in range(1,m,2)}:raise ValueError('transported leaf does not cover all unit inverse pairs exactly')
    def metrics(q):
        adj=[0]*n;degree=[0]*n;couplers=[]
        for(i,j),value in zip(combinations(range(n),2),q[n:-1]):
            if value:couplers.append(value);adj[i]+=value;adj[j]+=value;degree[i]+=1;degree[j]+=1
        fields=[2*q[i]+adj[i]for i in range(n)]
        return dict(maxQ=max(map(abs,q)),NNZ=sum(v!=0 for v in q),L1=sum(map(abs,q)),quadratic_terms=len(couplers),
            max_degree=max(degree),maxh=max(map(abs,fields))/4,maxJ=max(map(abs,couplers))/4),fields
    old_metrics,old_fields=metrics(old['coefficients']);new_metrics,new_fields=metrics(new['coefficients'])
    if any(new_fields[i]!=(1-2*bits[i])*old_fields[i]for i in range(n)):raise ValueError('exact Ising field gauge identity failed')
    if any(old_metrics[k]!=new_metrics[k]for k in('quadratic_terms','max_degree','maxh','maxJ')):raise ValueError('gauge changed an Ising range or graph invariant')
    bound=max(map(abs,old['coefficients'][n:-1]));optimal=new_metrics['maxQ']==bound
    report=dict(format='cryptoqubo.independent-finite-gauge-transport.v1',status='verified_exact_boolean_gauge_transport_of_composed_leaf',
        source_proof_sha256=hashlib.sha256(source_proof.read_bytes()).hexdigest(),candidate_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),
        source_fresh_independent_replay=inherited,gauge_word=gauge,modulus=m,variables=n,auxiliaries=0,**new_metrics,
        scalar_identity=identity,old_metrics=old_metrics,actual_raw_zeroes=len(zeros),covered_unit_inverse_pairs=len(pairs),
        decoder_relation_preserved_on_all_valid_assignments=True,decoder_relation_parity_argument='Odd fixed offset digit+all even ordinary digits forces both offset bits1forxy=1;there the two affine transport identities hold coefficientwise.',
        full_Boolean_cube_nonnegativity_and_complete_zero_set_inherited_by_bijection=True,
        all_COPY_and_offset_ports_counted=True,inherited_parent_penalty_multiplier=1,
        invariant_coupler_maxQ_lower_bound=bound,maxQ_optimal_within_ALL_bit_complement_gauges=optimal,
        NOT_global_formula_coefficient_optimality=True,physical_Ising_ranges_and_graph_NOT_improved=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print({k:report[k]for k in('status','maxQ','NNZ','L1','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','parent-carry','parent-proof','carry','source-proof','candidate','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.reference,a.parent_carry,a.parent_proof,a.carry,a.source_proof,a.candidate,a.output)
