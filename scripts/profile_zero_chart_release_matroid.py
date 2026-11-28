"""Exact minimal row releases of a fixed QUBO zero teacher,up to size three.

Let Z contain its required zero feature rows and H span ker(Z.T). Deleting
rows S lowers rank(Z) iff H[:,S] is dependent: rank(Z_withoutS)=rank(Z)-|S|
+rank(H[:,S]). Thus a new teacher that changes only S cannot improve ANY
objective over the old teacher unless S contains such a dependency. This is
a necessary face-release condition,not sufficient QUBO feasibility.
"""
from pathlib import Path
from itertools import combinations
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json,side_residues
from scripts.polish_free_representative_leaf import complete_unit_groups


def primitive_column(column):
    divisor=gcd(*column)
    if not divisor:return tuple(column)
    first=next(v for v in column if v);sign=1 if first>0 else -1
    return tuple(sign*v//divisor for v in column)


def minimal_releases(Z):
    Z=sp.Matrix(np.asarray(Z,dtype=np.int64).tolist());m=Z.rows
    H=DomainMatrix.from_Matrix(Z.T).convert_to(sp.ZZ).nullspace().to_Matrix()
    rank=DomainMatrix.from_Matrix(Z).convert_to(sp.QQ).rank()
    if H.rows!=m-rank or H*Z!=sp.zeros(H.rows,Z.cols):raise ValueError('left kernel dimensions or annihilation failed')
    if DomainMatrix.from_Matrix(H).convert_to(sp.QQ).rank()!=H.rows:raise ValueError('left kernel rows not independent')
    columns=[tuple(map(int,H[:,i])) for i in range(m)];canonical=[primitive_column(c) for c in columns]
    singles=[(i,) for i,c in enumerate(columns) if not any(c)];singleton={i for(i,)in singles}
    pairs=[(i,j) for i,j in combinations(range(m),2) if i not in singleton and j not in singleton and canonical[i]==canonical[j]]
    pair_set=set(pairs);triples=[]
    for i,j in combinations(range(m),2):
        if i in singleton or j in singleton or (i,j) in pair_set:continue
        a,b=columns[i],columns[j];pivots=None
        for p,q in combinations(range(H.rows),2):
            D=a[p]*b[q]-a[q]*b[p]
            if D:pivots=(p,q,D);break
        if pivots is None:raise ValueError('distinct projective columns should be independent')
        p,q,D=pivots
        for k in range(j+1,m):
            if k in singleton or (i,k) in pair_set or (j,k) in pair_set:continue
            c=columns[k];x=c[p]*b[q]-c[q]*b[p];y=a[p]*c[q]-a[q]*c[p]
            if all(D*v==x*u+y*w for v,u,w in zip(c,a,b)):triples.append((i,j,k))
    supports=singles+pairs+triples
    # Direct exact row ranks independently replay each reported deletion.
    replayed=supports[:64]
    for subset in replayed:
        keep=[i for i in range(m) if i not in subset]
        after=DomainMatrix.from_Matrix(Z[keep,:]).convert_to(sp.QQ).rank()
        if after!=rank-1:raise ValueError('minimal release failed direct exact deletion-rank replay')
    return dict(rank=int(rank),rows=m,left_kernel_dimension=H.rows,left_kernel=[list(map(int,H.row(i))) for i in range(H.rows)],
        singleton_releases=singles,pair_releases=pairs,triple_releases=triples,
        direct_exact_deletion_rank_replays=len(replayed),every_reported_release_directly_rank_replayed=len(replayed)==len(supports),
        all_support_dependencies_checked_exactly_in_full_left_kernel=True,all_release_supports_through_size3_enumerated=True,
        minimum_release_size=min(map(len,supports)) if supports else None,
        no_release_through3=not supports)


def run(profile_path,output,*,floor_path=None):
    started=time.monotonic();profile=json.loads(profile_path.read_text());words=profile['selected_words'];n=profile['variables'];_,Z=features(words,n)
    result=minimal_releases(Z);m=profile['modulus'];L,R=profile['left_basis'],profile['right_basis'];left,right=side_residues(L,m),side_residues(R,m)
    groups,semantics=complete_unit_groups(left,right,m);size_by_pair={pair:len(group) for pair,group in zip(semantics,groups)}
    pairs=[(int(left[w&((1<<len(L))-1)]),int(right[w>>len(L)])) for w in words]
    result.update(format='cryptoqubo.exact-zero-chart-release-matroid.v1',status='exact_necessary_zero_face_release_profile',
        modulus=m,variables=n,profile_sha256=hashlib.sha256(profile_path.read_bytes()).hexdigest(),semantic_pairs_by_row=pairs,
        raw_fibre_sizes_by_row=[size_by_pair[pair] for pair in pairs],necessary_condition_NOT_sufficient_QUBO_feasibility=True,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if floor_path:
        from scripts.certify_prime_zero_chart_floor import replay
        floor=json.loads(floor_path.read_text());replay(floor,profile,result['profile_sha256']);lookup={w:i for i,w in enumerate(words)}
        negative=[lookup[w] for w,a in floor['integer_certificate']['zero_word_weights'] if a<0]
        all_supports=[*result['singleton_releases'],*result['pair_releases'],*result['triple_releases']]
        result.update(coefficient_floor=floor['excluded_cap']+1,negative_dual_zero_rows=negative,
            releases_through3_meeting_negative_dual_support=[s for s in all_supports if set(s)&set(negative)])
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k) for k in ('modulus','rank','rows','left_kernel_dimension','minimum_release_size','no_release_through3','seconds')},
        {k:len(result[k]) for k in ('singleton_releases','pair_releases','triple_releases')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--profile',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--floor',type=Path);a=p.parse_args();run(a.profile,a.output,floor_path=a.floor)
