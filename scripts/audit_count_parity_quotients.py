"""Replay the two-root count-parity neighborhood with full exact quotient words."""
from pathlib import Path
from itertools import combinations
from math import comb
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.proof_streaming import file_sha256
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,roots,report,output,seconds=180):
    started=time.monotonic();deadline=started+seconds;R=json.loads(report.read_text());B=json.loads(roots.read_text())
    if(not R['complete']or R['source_problem_sha256']!=file_sha256(source)or R['root_bank_sha256']!=file_sha256(roots)):
        raise ValueError('complete immutable producer required')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms']
    def packed(v):return int.from_bytes(np.packbits(np.asarray(v,dtype=np.uint8),bitorder='little').tobytes(),'little')
    echelon={}
    for col in A.T:
        word=packed(col)
        while word:
            p=word.bit_length()-1
            if p not in echelon:echelon[p]=word;break
            word^=echelon[p]
    pivots=sorted(echelon,reverse=True)
    def quotient(word):
        for p in pivots:
            if word>>p&1:word^=echelon[p]
        return word
    root_map={0:0}
    for raw in B['root_coefficients']:
        form=np.asarray(raw,dtype=np.int64);v=A@form
        if np.any((v!=0)&(v!=1)):raise ValueError('source root not Boolean')
        if v[0]:form=-form;form[0]+=1;v=1-v
        key=sum((int(x)&1)<<i for i,x in enumerate(form[1:]))
        if key in root_map and root_map[key]!=packed(v):raise ValueError('root parity collision is not a common truth column')
        root_map[key]=packed(v)
    items=sorted(root_map.items());n=len(items);seeds={0}
    for row in teacher:
        v=sum((int(x)&1)<<i for i,x in enumerate(row[1:]));seeds|={s^v for s in seeds}
    targets=set();old_words=[packed(c)for c in old.T]
    for mask in range(1,1<<len(old_words)):
        if mask.bit_count()<2:continue
        word=0
        for i,v in enumerate(old_words):
            if mask>>i&1:word^=v
        targets.add(quotient(word))
    pairs=[[0]*n for _ in range(n)]
    for i,j in combinations(range(n),2):pairs[i][j]=quotient(items[i][1]&items[j][1])
    queries=hits=0;complete=True;hit_masks=set()
    for seed in sorted(seeds):
        if time.monotonic()>=deadline:complete=False;break
        v=np.asarray([seed>>i&1 for i in range(A.shape[1]-1)],dtype=np.int64);counts=A[:,1:]@v
        q=quotient(packed((counts//2)&1));linear=packed(counts&1)
        cross=[quotient(linear&word)for _,word in items]
        for i,c in enumerate(cross):
            if(q^c)in targets:hits+=1;hit_masks.add(seed^items[i][0])
            queries+=1
        for i in range(n-1):
            a=q^cross[i];row=pairs[i]
            for j in range(i+1,n):
                if(a^cross[j]^row[j])in targets:hits+=1;hit_masks.add(seed^items[i][0]^items[j][0])
            queries+=n-i-1
    if n!=R['root_parity_classes']or len(seeds)!=R['seed_parity_span_size']:raise ValueError('independent dictionary sizes differ')
    if complete and(queries!=R['quotient_queries']or hit_masks!={p['odd_weight_mask']for p in R['candidates']}):raise ValueError('independent exact count-parity search differs')
    out=dict(status='count_parity_neighborhood_independently_replayed'if complete else'bounded_count_parity_audit_unresolved',
        report_sha256=file_sha256(report),full_word_exact_dictionary_no_fingerprints=True,complete=complete,
        expected_queries=len(seeds)*(n+comb(n,2)),exact_quotient_queries=queries,matching_queries=hits,
        distinct_matching_odd_weight_masks=len(hit_masks),scope=R['scope'],no_general_impossibility_or_compiler_claim=True,
        seconds=time.monotonic()-started)
    atomic_json(output,out);print(out,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','roots','report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=180);a=p.parse_args();run(a.source,a.roots,a.report,a.output,a.seconds)
