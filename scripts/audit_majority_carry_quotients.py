"""Independently enumerate full carry quotient words, without fingerprints.

This is a second, exact implementation of the restricted majority search.
It deliberately uses full Python bit strings and dictionary membership,
not the producer's uint64 shortlist or quotient implementation.
"""
from pathlib import Path
from itertools import combinations
from math import comb
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.proof_streaming import file_sha256
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,roots,report,output,seconds=240):
    started=time.monotonic();deadline=started+seconds;R=json.loads(report.read_text());B=json.loads(roots.read_text())
    if(R['source_problem_sha256']!=file_sha256(source)or R['root_bank_sha256']!=file_sha256(roots)
            or R['status']!='majority_carry_quotient_dictionary_complete'):raise ValueError('complete bound producer required')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old']
    def packed(v):return sum(int(x)<<j for j,x in enumerate(v))
    echelon={}
    for col in A.T:
        word=packed(col)
        while word:
            pivot=word.bit_length()-1
            if pivot not in echelon:echelon[pivot]=word;break
            word^=echelon[pivot]
    pivots=sorted(echelon,reverse=True)
    def quotient(word):
        for p in pivots:
            if word>>p&1:word^=echelon[p]
        return word
    features=set()
    for form in B['root_coefficients']:
        v=A@np.asarray(form,dtype=np.int64)
        if np.any((v!=0)&(v!=1)):raise ValueError('non-Boolean source root')
        if v[0]:v=1-v
        word=packed(v)
        if word:features.add(word)
    bank=sorted(features);n=len(bank);targets=set();oldwords=list(map(packed,old.T))
    for mask in range(1,1<<len(oldwords)):
        if mask.bit_count()<2:continue
        word=0
        for j,v in enumerate(oldwords):
            if mask>>j&1:word^=v
        targets.add(quotient(word))
    pairs=[[0]*n for _ in range(n)]
    for i,j in combinations(range(n),2):pairs[i][j]=pairs[j][i]=quotient(bank[i]&bank[j])
    triples=hits=0;complete=True
    for i in range(n-2):
        if time.monotonic()>=deadline:complete=False;break
        a=pairs[i]
        for j in range(i+1,n-1):
            b=pairs[j];c=a[j]
            for k in range(j+1,n):
                hits+=(c^a[k]^b[k])in targets
            triples+=n-j-1
    if n!=R['Boolean_affine_roots']:raise ValueError('independent root-bank size differs')
    if complete and(triples!=comb(n,3)or bool(hits)!=bool(R['matches'])):raise ValueError('independent majority enumeration differs')
    result=dict(status='restricted_majority_search_independently_replayed'if complete else'bounded_independent_audit_unresolved',
        report_sha256=file_sha256(report),full_word_dictionary_no_fingerprints=True,
        Boolean_affine_roots=n,exact_triples_enumerated=triples,target_quotient_classes=len(targets),matching_triples=hits,
        scope=R['scope'],no_global_QUBO_infeasibility_claim=True,seconds=time.monotonic()-started)
    atomic_json(output,result);print(result,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','roots','report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=240);a=p.parse_args();run(a.source,a.roots,a.report,a.output,a.seconds)
