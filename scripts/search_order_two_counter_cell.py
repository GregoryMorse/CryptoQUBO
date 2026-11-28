"""Match a two-state popcount cell modulo a free affine decoder phase.

Search positive input subsets of size<=7. Count bit1/bit2 has a quadratic
consecutive-root encoding with at most two output/state bits. Sampled truth
rows only reject candidates; every hit receives complete exact table replay.
No QUBO for the whole arithmetic relation follows from the cell identity.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_order_two_cell_syndrome import span_basis,reduce_word
from scripts.polish_streaming_fixed_leaf import atomic_json


def parity_checks(columns,width):
    basis=span_basis(columns);rows={p:v for p,(v,_)in basis.items()}
    for p in sorted(rows):
        for q in rows:
            if q!=p and rows[q]>>p&1:rows[q]^=rows[p]
    checks=[]
    for i in range(width):
        if i not in rows:
            h=1<<i
            for p,v in rows.items():
                if v>>i&1:h^=1<<p
            checks.append(h)
    if any((h&v).bit_count()&1 for h in checks for v in columns):
        raise ValueError('sample affine parity-check matrix is invalid')
    return checks


def add_count(planes,value):
    a,b,c=planes;carry=a&value;next_carry=b&carry
    return a^value,b^carry,c^next_carry


def run(source,output,axes,seconds=45):
    if output.exists()or not 5<=seconds<=90:raise ValueError('fresh bounded counter-cell search required')
    start=time.monotonic();deadline=start+seconds;raw=source.read_bytes();d=json.loads(raw)
    W=d['required_core_zero_words'];n=d['core_bits'];axes=tuple(sorted(axes));kept=tuple(i for i in range(n)if i not in axes)
    if (len(kept)>40 or len(W)>4096 or len(axes)<2 or len(set(axes))!=len(axes)
            or any(not 0<=i<n for i in axes)):raise ValueError('bounded complete prefix table required')
    decoder=d['decoder'];m=decoder['modulus']
    joint=(decoder['left_weights'][axes[0]]%m,decoder['right_weights'][axes[0]]%m)
    if joint==(0,0)or any(2*v%m for v in joint)or any((decoder['left_weights'][i]%m,decoder['right_weights'][i]%m)!=joint for i in axes):
        raise ValueError('equal joint order-two columns required')
    pack=lambda a:int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
    bits=np.asarray([[(w>>i)&1 for i in kept]for w in W],dtype=np.uint8)
    C=[pack(bits[:,i])for i in range(len(kept))];full=(1<<len(W))-1
    T=pack(np.asarray([sum((w>>i)&1 for i in axes)&1 for w in W],dtype=np.uint8));basis=span_basis(C+[full])
    rng=np.random.default_rng(1359);positions=sorted(set(basis)|set(map(int,rng.choice(len(W),min(128,len(W)),replace=False))))
    restrict=lambda v:sum(((v>>j)&1)<<i for i,j in enumerate(positions))
    D=[restrict(v)for v in C];tfp=restrict(T);checks=parity_checks(D+[(1<<len(positions))-1],len(positions));rng.shuffle(checks)
    residual,phase=reduce_word(T,basis)
    winner=(dict(prefix_inputs=(),count_bit=None,affine_phase_prefix_bits=[i for i in range(len(kept))if phase>>i&1],
                 affine_phase_constant=(phase>>len(kept))&1,states=0)if residual==0 else None)
    visited=0;tested=0;full_hits=0;timed_out=False
    def check(subset,planes):
        nonlocal tested,full_hits,winner
        for bit in(1,2):
            if len(subset)<1<<bit:continue
            tested+=1;difference=planes[bit]^tfp
            if any((difference&h).bit_count()&1 for h in checks):continue
            full_hits+=1;actual=(0,0,0)
            for i in subset:actual=add_count(actual,C[i])
            residual,phase=reduce_word(actual[bit]^T,basis)
            if residual:continue
            for row,word in enumerate(W):
                count=sum(int(bits[row,i])for i in subset)
                affine=((phase>>len(kept))&1)^(sum(int(bits[row,i])for i in range(len(kept))if phase>>i&1)&1)
                if ((count>>bit)&1)^affine != (sum((word>>i)&1 for i in axes)&1):
                    raise ValueError('literal complete-table counter identity failed')
            winner=dict(prefix_inputs=subset,count_bit=bit,affine_phase_prefix_bits=[i for i in range(len(kept))if phase>>i&1],
                        affine_phase_constant=(phase>>len(kept))&1,states=1 if bit==1 and len(subset)<=3 else 2)
            return
    def visit(subset,next_index,planes):
        nonlocal visited,timed_out
        if winner is not None or timed_out:return
        visited+=1
        if visited%4096==0 and time.monotonic()>=deadline:timed_out=True;return
        if len(subset)>=2:check(subset,planes)
        if len(subset)==7 or winner is not None:return
        for i in range(next_index,len(C)):
            visit(subset+(i,),i+1,add_count(planes,D[i]))
            if winner is not None or timed_out:return
    visit((),0,(0,0,0))
    report=dict(format='cryptoqubo.order-two-counter-cell-search.v1',
        status='complete_table_counter_identity_verified_NOT_QUBO'if winner else
               'bounded_counter_search_unresolved'if timed_out else'positive_subset_counter_family_exhausted',
        source_sha256=hashlib.sha256(raw).hexdigest(),retained_prefix_axes=kept,replaced_axes=axes,
        subset_size_limit=7,count_bits_tested=[1,2],positive_input_subsets_only=True,
        complete_required_rows=len(W),subsets_visited=visited,counter_functions_tested=tested,
        sample_filter_hits=full_hits,exhausted=not timed_out and winner is None,
        winner=winner,whole_arithmetic_QUBO_or_uniform_compiler_NOT_claimed=True,
        public_catalog_mutated=False,seconds=time.monotonic()-start)
    atomic_json(output,report);print(report['status'],winner,visited,report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--axes',type=int,nargs='+',required=True);p.add_argument('--seconds',type=float,default=45)
    a=p.parse_args();run(a.source,a.output,tuple(a.axes),a.seconds)
