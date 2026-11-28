"""Exact diagnosis of one-zero releases that do not change a quadratic face.

Write E(s)=c+h.s+sum J_ij*s_i*s_j. Required zeros at both s and -s give
h.s=0. If remaining paired-zero spin rows span R^n, every feasible energy
has h=0. Then retaining the complement of a removed zero forces that zero
back automatically. This uses only the selected zero equalities; no LP,
coefficient cap, Sidon condition or unproved generic symmetry is needed.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))


def independent_rows_mod101(rows,width):
    if not 1<=width<=22 or len(rows)>128:raise ValueError('bounded spin-row rank certificate required')
    a=np.asarray(rows,dtype=np.int64).reshape((-1,width)).copy()%101
    labels=list(range(len(a)));chosen=[];rank=0
    for col in range(width):
        piv=np.flatnonzero(a[rank:,col])
        if not len(piv):continue
        k=rank+int(piv[0]);a[[rank,k]]=a[[k,rank]];labels[rank],labels[k]=labels[k],labels[rank]
        chosen.append(labels[rank]);a[rank]=a[rank]*pow(int(a[rank,col]),-1,101)%101
        for i in range(len(a)):
            if i!=rank:a[i]=(a[i]-int(a[i,col])*a[rank])%101
        rank+=1
        if rank==len(a):break
    return tuple(chosen)


def exact_determinant(rows):
    """Independent fraction-free integer elimination, not the modular rank."""
    a=[list(map(int,row)) for row in rows];n=len(a)
    if not n or any(len(row)!=n for row in a):raise ValueError('nonempty square integer matrix required')
    sign=1;denominator=1
    for k in range(n-1):
        if not a[k][k]:
            pivot=next((i for i in range(k+1,n) if a[i][k]),None)
            if pivot is None:return 0
            a[k],a[pivot]=a[pivot],a[k];sign=-sign
        value=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                numerator=a[i][j]*value-a[i][k]*a[k][j]
                if numerator%denominator:raise ArithmeticError('Bareiss exact division failed')
                a[i][j]=numerator//denominator
            a[i][k]=0
        denominator=value
    return sign*a[-1][-1]


def forced_removed_zeros(selected,width,removed):
    if not 1<=width<=22 or len(selected)>256:raise ValueError('bounded selected-zero chart required')
    selected=tuple(selected);removed=tuple(removed);mask=(1<<width)-1
    if (len(set(selected))!=len(selected) or not set(removed)<=set(selected)
            or any(type(w) is not int or not 0<=w<=mask for w in selected)):
        raise ValueError('distinct exact selected words and selected removals required')
    remain=set(selected)-set(removed);pairs=tuple(sorted(w for w in remain if w<(mask^w) and mask^w in remain))
    spin=lambda w:tuple(2*(w>>i&1)-1 for i in range(width))
    chosen=independent_rows_mod101([spin(w) for w in pairs],width)
    witness=tuple(pairs[i] for i in chosen);full=len(witness)==width
    forced=tuple(w for w in removed if full and mask^w in remain)
    proof=dict(width=width,removed=removed,paired_witness_words=witness,rank=len(witness),
        forced_removed_zeros=forced,all_real_quadratic_coefficients=True,coefficient_cap_used=False)
    if full:
        proof['integer_determinant']=exact_determinant([spin(w) for w in witness])
        if not proof['integer_determinant']:raise AssertionError('modular full rank did not imply an exact nonzero determinant')
    return proof


def replay_forcing(selected,proof):
    n=proof['width'];mask=(1<<n)-1;remaining=set(selected)-set(proof['removed'])
    if not 1<=n<=22 or not set(proof['removed'])<=set(selected):raise ValueError('selected removals required')
    witnesses=tuple(proof['paired_witness_words'])
    if (len(witnesses)!=n or len(set(witnesses))!=n
            or any(w not in remaining or mask^w not in remaining for w in witnesses)):
        raise ValueError('complete remaining complementary zero-pair witness required')
    rows=[tuple(2*(w>>i&1)-1 for i in range(n)) for w in witnesses]
    determinant=exact_determinant(rows)
    expected=tuple(w for w in proof['removed'] if mask^w in remaining)
    if not determinant or determinant!=proof['integer_determinant'] or expected!=tuple(proof['forced_removed_zeros']):
        raise ValueError('exact field-forcing determinant or forced words failed replay')
    return dict(forced_zero_words=expected,zero_Ising_fields_necessary=True,integer_determinant=determinant)


def validate_selected(entry,modulus,selected):
    """Scalar integer source-energy and semantic checks, without LP features."""
    from itertools import combinations
    from math import gcd
    L,R=entry[2],entry[3];n=len(L)+len(R);q=entry[6]
    if entry[7] or n>20 or len(q)!=n*(n+1)//2+1 or any(type(v) is not int for v in q):
        raise ValueError('bounded aux-free exact source required')
    pairs=tuple(combinations(range(n),2));seen=set()
    for word in selected:
        if type(word) is not int or not 0<=word<1<<n:raise ValueError('bounded exact selected words required')
        bits=tuple(word>>i&1 for i in range(n))
        energy=q[-1]+sum(c*x for c,x in zip(q[:n],bits))+sum(c*bits[i]*bits[j] for c,(i,j) in zip(q[n:-1],pairs))
        a=sum(c*x for c,x in zip(L,bits))%modulus
        b=sum(c*bits[len(L)+i] for i,c in enumerate(R))%modulus
        if energy or a*b%modulus!=1:raise ValueError('selected source zero or inverse pair failed scalar replay')
        seen.add(a)
    if len(selected)!=len(seen) or seen!={a for a in range(modulus) if gcd(a,modulus)==1}:
        raise ValueError('exactly one selected zero per unit fiber required')
    return n


def replay_census(data,cache):
    from sat_qubo.modular_cache import load_modular_cache
    if (data.get('format')!='cryptoqubo.complement-zero-redundancy-census.v1'
            or data['source_sha256']!=hashlib.sha256(cache.read_bytes()).hexdigest()):
        raise ValueError('recognized census and its exact frozen catalog required')
    entries=load_modular_cache(cache);count=0
    for record in data['records']:
        entry=entries[record['modulus'],1,False];selected=record['selected_zero_words']
        n=validate_selected(entry,record['modulus'],selected)
        if n!=record['width'] or [p['removed'] for p in record['proofs']]!=[[w] for w in selected]:
            raise ValueError('one aligned proof for every selected-zero release required')
        for word,proof in zip(selected,record['proofs']):
            if tuple(replay_forcing(selected,proof)['forced_zero_words'])!=(word,):
                raise ValueError('single release is not exactly forced by this witness')
            count+=1
    if count!=data['exact_single_release_obstructions']:raise ValueError('exact certificate census count mismatch')
    return dict(exact_single_release_obstructions_replayed=count,all_real_coefficients=True,
        no_coefficient_bound_or_general_radix_infeasibility_claimed=True)


def census(cache,moduli,output):
    from sat_qubo.modular_cache import load_modular_cache
    from scripts.polish_streaming_fixed_leaf import side_residues,atomic_json
    from scripts.regularize_modular_catalog_coefficients import chosen_semantic_zeros
    if not moduli or len(set(moduli))!=len(moduli) or any(not 2<=m<=127 for m in moduli):
        raise ValueError('distinct bounded moduli required')
    entries=load_modular_cache(cache);records=[]
    for m in moduli:
        entry=entries[m,1,False]
        selected=tuple(map(int,chosen_semantic_zeros(entry,side_residues(entry[2],m),side_residues(entry[3],m))))
        n=validate_selected(entry,m,selected)
        proofs=[forced_removed_zeros(selected,n,(w,)) for w in selected]
        records.append(dict(modulus=m,width=n,selected_zero_words=selected,proofs=proofs))
    data=dict(format='cryptoqubo.complement-zero-redundancy-census.v1',source=cache.as_posix(),
        source_sha256=hashlib.sha256(cache.read_bytes()).hexdigest(),records=records,
        exact_single_release_obstructions=sum(len(r['proofs']) for r in records),
        scope='Selected zero equalities only; removing both complementary rows is NOT proved feasible or infeasible.')
    # Normalize tuples exactly as on-disk JSON before the independent replay.
    data=json.loads(json.dumps(data));data['independent_replay']=replay_census(data,cache)
    atomic_json(output,data);print(data['independent_replay'],flush=True);return data


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--modulus',type=int,action='append');p.add_argument('--output',type=Path,required=True)
    p.add_argument('--replay',type=Path);a=p.parse_args()
    if a.replay:
        from scripts.polish_streaming_fixed_leaf import atomic_json
        result=replay_census(json.loads(a.replay.read_text()),a.cache);atomic_json(a.output,result);print(result,flush=True)
    else:census(a.cache,a.modulus or [53,71,79],a.output)
