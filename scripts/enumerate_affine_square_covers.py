"""Exhaust affine output covers modulo independent digit complementations.

Any nonzero weight may be complemented into1..floor(m/2),adjusting the
affine offset. Sorted positive half-residue weights plus ALL offsets thus
cover arbitrary affine subset-sum decoders,including wrapped/repeated ones.
This enumerates covers,not quadratic feasibility.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import argparse,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def rotate(bits,shift,modulus):
    shift%=modulus;mask=(1<<modulus)-1
    return((bits<<shift)|(bits>>(modulus-shift)))&mask if shift else bits


def enumerate_covers(modulus,width,keep=64):
    start=time.monotonic();required={x*x%modulus for x in range(modulus)};need=sum(1<<v for v in required);out=[];tested=hits=0
    for basis in combinations_with_replacement(range(1,modulus//2+1),width):
        reachable=1
        for w in basis:reachable|=rotate(reachable,w,modulus)
        tested+=1
        if reachable.bit_count()<len(required):continue
        raw=[0]
        for w in basis:raw +=[(x+w)%modulus for x in raw]
        for offset in range(modulus):
            if rotate(reachable,offset,modulus)&need!=need:continue
            counts=[0]*modulus
            for x in raw:counts[(x+offset)%modulus]+=1
            score=(sum(counts[r]for r in required),-sum(counts[r]==1 for r in required),min(counts[r]for r in required),-sum(w*w for w in basis))
            out.append(dict(basis=list(basis),offset=offset,score=list(score),unique_quadratic_residues=sum(counts[r]==1 for r in required)))
            hits+=1
            if len(out)>keep*2:out=sorted(out,key=lambda x:(x['score'],x['basis'],-x['offset']),reverse=True)[:keep]
    return dict(modulus=modulus,output_width=width,quadratic_residues=sorted(required),canonical_weight_multisets=tested,affine_covers=hits,
        canonicalization='Independent literal complementations and coordinate permutations;all offsets retained. Zero weights excluded because they are pure auxiliary digits.',
        full_affine_nonzero_output_cover_space_enumerated=True,retained_best=sorted(out,key=lambda x:(x['score'],x['basis'],-x['offset']),reverse=True)[:keep],
        seconds=time.monotonic()-start,qubo_feasibility_NOT_proved=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    records=[enumerate_covers(m,w,keep=4096)for m,w in((13,3),(23,4),(29,4),(29,5),(31,4),(31,5),(37,5),(41,5))]
    atomic_json(a.output,dict(status='complete_affine_compressed_square_output_cover_census',records=records));print([(r['modulus'],r['output_width'],r['affine_covers'])for r in records],flush=True)
