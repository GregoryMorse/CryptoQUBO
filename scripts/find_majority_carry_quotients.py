"""Solver-free collective carry replacement by one majority coordinate.

For Boolean roots u,v,w, maj(u,v,w)=uv XOR uw XOR vw. Work modulo
the GF(2) span of existing parent coordinates, since all new carry outputs
have the same top dyadic weight. Linear fingerprints only shortlist; every
hit has an exact full-truth affine-phase witness. No leaf is promoted here.
"""
from pathlib import Path
from itertools import combinations
from math import comb
import argparse,hashlib,json,random,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.find_carry_product_quotients import Quotient,bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json


def fingerprint(word,positions):
    return sum(((word>>p)&1)<<i for i,p in enumerate(positions))


def search(A,old,forms,*,seconds=180,fingerprint_bits=64):
    started=time.monotonic();deadline=started+seconds
    if not 1<=fingerprint_bits<=64:raise ValueError('bounded linear fingerprint required')
    columns=[bit_column(A[:,i])for i in range(A.shape[1])];space=Quotient(columns)
    truth=[bit_column(old[:,i])for i in range(old.shape[1])];bank=[];seen=set()
    for raw in forms:
        form=list(map(int,raw));v=A@np.asarray(form,dtype=np.int64)
        if np.any((v!=0)&(v!=1)):raise ValueError('source root not Boolean')
        if np.all(v==v[0]):continue
        if v[0]:form=[1-form[0],*(-x for x in form[1:])];v=1-v
        word=bit_column(v)
        if word in seen:continue
        seen.add(word);bank.append(dict(form=form,truth=word))
    bank.sort(key=lambda b:(sum(map(abs,b['form'])),sum(x!=0 for x in b['form']),b['form']))
    positions=sorted(random.Random(1189).sample(range(len(A)),min(fingerprint_bits,len(A))))
    target={};subset_truth={}
    for mask in range(1,1<<len(truth)):
        if mask.bit_count()<2:continue
        word=0
        for i,t in enumerate(truth):
            if mask>>i&1:word^=t
        residual,_=space.reduce(word);h=fingerprint(residual,positions)
        target.setdefault(h,[]).append((mask,residual));subset_truth[mask]=word
    n=len(bank);pair_hash=np.zeros((n,n),dtype=np.uint64);pairs=0;complete=True
    for i,j in combinations(range(n),2):
        if pairs%2048==0 and time.monotonic()>=deadline:complete=False;break
        residual,_=space.reduce(bank[i]['truth']&bank[j]['truth'])
        h=fingerprint(residual,positions);pair_hash[i,j]=pair_hash[j,i]=h;pairs+=1
    keys=np.asarray(sorted(target),dtype=np.uint64);triples=hits=0;matches={}
    if complete and len(keys):
        for i in range(n-2):
            if time.monotonic()>=deadline:complete=False;break
            for j in range(i+1,n-1):
                hs=pair_hash[i,j]^pair_hash[i,j+1:]^pair_hash[j,j+1:]
                where=np.searchsorted(keys,hs);bounded=np.minimum(where,len(keys)-1)
                for offset in np.flatnonzero((where<len(keys))&(keys[bounded]==hs)):
                    k=j+1+int(offset);hits+=1
                    u,v,w=(bank[t]['truth']for t in(i,j,k));value=(u&v)^(u&w)^(v&w)
                    residual,_=space.reduce(value)
                    for mask,wanted in target[int(hs[offset])]:
                        if residual!=wanted:continue
                        rem,phase=space.reduce(subset_truth[mask]^value)
                        if rem:raise ValueError('fingerprint false positive accepted')
                        check=0
                        for axis,column in enumerate(columns):
                            if phase>>axis&1:check^=column
                        if check!=subset_truth[mask]^value:raise ValueError('phase witness failed complete truth replay')
                        score=sum(sum(map(abs,bank[t]['form']))for t in(i,j,k))
                        proposal=dict(removed_outputs=[t for t in range(len(truth))if mask>>t&1],
                            majority_forms=[bank[t]['form']for t in(i,j,k)],phase_mask=phase,
                            remaining_carry_states=len(truth)-mask.bit_count()+1,form_L1=score,
                            complete_parent_rows_verified=len(A))
                        if mask not in matches or score<matches[mask]['form_L1']:matches[mask]=proposal
                triples+=len(hs)
    complete=complete and pairs==comb(n,2)and triples==comb(n,3)
    result=dict(status='majority_carry_quotient_dictionary_complete'if complete else'bounded_majority_carry_search_NOT_infeasibility',
        parent_rows=len(A),parent_GF2_rank=len(space.rows),Boolean_affine_roots=n,
        pair_fingerprints=pairs,triple_candidates=triples,expected_triples=comb(n,3),
        linear_fingerprint_positions=positions,shortlisted_triples=hits,
        matches=sorted(matches.values(),key=lambda c:(c['remaining_carry_states'],c['form_L1'])),
        all_literal_complements_covered_modulo_parent_affine_phase=True,
        scope='One majority of three distinct saved Boolean-affine parent roots replacing at least two of eight old carry outputs, modulo existing parent linear phase. NOT arbitrary new coordinates or global QUBO infeasibility.',
        no_global_leaf_or_linear_compiler_proved=True,seconds=time.monotonic()-started)
    return result


def run(source,roots,output,seconds):
    if output.exists()or not 1<=seconds<=300:raise ValueError('fresh bounded majority probe required')
    R=json.loads(roots.read_text())
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];meta=json.loads(str(f['metadata']))
    if R['source_problem_sha256']!=meta['problem_sha256']:raise ValueError('source care and root bank differ')
    result=search(A,old,R['root_coefficients'],seconds=seconds)
    result.update(format='cryptoqubo.majority-carry-parity-quotients.v1',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),root_bank_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(result['status'],'triples',result['triple_candidates'],'matches',len(result['matches']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','roots','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=180);a=p.parse_args();run(a.source,a.roots,a.output,a.seconds)
