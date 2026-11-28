"""Independent scalar-monomial and integer certificate replay for alias classes."""
from itertools import combinations
from pathlib import Path
from functools import reduce
from math import gcd
import argparse
import hashlib
import json
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def scalar_features(words,width):
    result=[]
    for word in words:
        if type(word) is not int or not 0<=word<1<<width:raise ValueError('bounded exact native word required')
        bits=[word>>i&1 for i in range(width)]
        result.append(bits+[bits[i]*bits[j] for i,j in combinations(range(width),2)]+[1])
    return np.asarray(result,dtype=np.int64).reshape((len(words),width*(width+1)//2+1))


def determinant_mod(matrix,prime=1009):
    rows=[list(map(lambda v:int(v)%prime,row)) for row in matrix];size=len(rows);value=1
    if any(len(row)!=size for row in rows):raise ValueError('square minor required')
    for i in range(size):
        hit=next((j for j in range(i,size) if rows[j][i]),None)
        if hit is None:return 0
        if hit!=i:rows[i],rows[hit]=rows[hit],rows[i];value=-value
        pivot=rows[i][i];value=value*pivot%prime;inverse=pow(pivot,-1,prime)
        for j in range(i+1,size):
            factor=rows[j][i]*inverse%prime
            rows[j]=[(a-factor*b)%prime for a,b in zip(rows[j],rows[i])]
    return value%prime


def canonical_zero_row(row):
    values=tuple(map(int,row));divisor=reduce(gcd,map(abs,values),0)
    if not divisor:return values
    divisor*=1 if next(v for v in values if v)>0 else -1
    return tuple(v//divisor for v in values)


def verify_quotient(kept,targets,certificate):
    K=np.asarray(kept,dtype=np.int64);F=np.asarray(targets,dtype=np.int64)
    chosen=certificate['independent_row_indices'];pivots=certificate['pivot_columns'];free=certificate['free_columns']
    denominator=certificate['denominator'];rank=certificate['exact_rank'];raw=certificate['integer_reduced_rows']
    if (type(rank) is not int or rank!=len(chosen) or rank!=len(pivots) or len(set(chosen))!=rank
            or len(set(pivots))!=rank or any(type(i) is not int or not 0<=i<len(K) for i in chosen)
            or any(type(i) is not int or not 0<=i<K.shape[1] for i in pivots)
            or list(free)!=[i for i in range(K.shape[1]) if i not in pivots]
            or type(denominator) is not int or denominator<=0 or denominator.bit_length()>512
            or len(raw)!=rank or any(len(row)!=K.shape[1] or any(type(v) is not int for v in row) for row in raw)):
        raise ValueError('invalid exact quotient schema')
    maximum=max((abs(v) for row in raw for v in row),default=0)
    entries=max(int(np.max(np.abs(K),initial=0)),int(np.max(np.abs(F),initial=0)))
    bound=max(entries*denominator,rank*entries*maximum)
    dtype=np.int64 if bound<1<<62 else object
    B=np.asarray(raw,dtype=dtype).reshape((rank,K.shape[1]));A=K[list(chosen)][:,pivots]
    determinant=determinant_mod(A.tolist())
    if not determinant or np.any(B[:,pivots]!=denominator*np.eye(rank,dtype=dtype)):
        raise ValueError('quotient row basis has no certified invertible minor')
    if np.any(K[:,pivots].astype(dtype)@B!=denominator*K.astype(dtype)):
        raise ValueError('integer basis does not reconstruct every retained zero row')
    residual=denominator*F[:,free].astype(dtype)-F[:,pivots].astype(dtype)@B[:,free]
    rows=[[int(v) for v in row] for row in residual]
    if rows!=certificate['quotients']:raise ValueError('target quotient rows differ')
    return rows,determinant


def run(source,master,face_proof,output):
    data=json.loads(source.read_text());m=json.loads(master.read_text());face=json.loads(face_proof.read_text())
    if (data['master_sha256']!=hashlib.sha256(master.read_bytes()).hexdigest()
            or data['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest()):
        raise ValueError('different frozen master/face')
    width=face['core_decoder']['width'];mask=(1<<width)-1
    fixed=sorted(set(face['zero_face']['selected_zero_words'])-{w for a in m['representatives'] for w in (a,mask^a)})
    if fixed!=data['fixed_zero_words']:raise ValueError('different retained equations')
    domains=m['domains'];words=[w for domain in domains for w in domain]
    rows,det=verify_quotient(scalar_features(fixed,width),scalar_features(words,width),data['quotient_certificate'])
    offset=0;sizes=[]
    if len(data['domain_groups'])!=len(domains):raise ValueError('omitted alias group')
    for domain,reported in zip(domains,data['domain_groups']):
        classes={};literal={}
        for word,row in zip(domain,rows[offset:offset+len(domain)]):
            classes.setdefault(canonical_zero_row(row),[]).append(word);literal.setdefault(tuple(row),[]).append(word)
        forced=[w for key,group in classes.items() if not any(key) for w in group]
        if (reported['zero_equivalence_classes']!=list(classes.values())
                or reported['literal_energy_classes']!=list(literal.values()) or reported['forced_zero_words']!=forced):
            raise ValueError('alias equivalence class was omitted or over-merged')
        sizes.append(len(classes));offset+=len(domain)
    if sizes!=data['quotient_domain_sizes']:raise ValueError('incorrect quotient census')
    result=dict(format='cryptoqubo.independent-alias-quotient.v1',status='exact_zero_equivalence_classes_verified',
        rank=data['quotient_certificate']['exact_rank'],integer_minor_determinant_mod1009=det,
        all_retained_rows_reconstructed=True,all_target_rows_recomputed=True,
        original_domain_sizes=list(map(len,domains)),quotient_domain_sizes=sizes,
        QUBO_feasibility_and_uniform_compiler_NOT_claimed=True)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','master','face-proof','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.master,a.face_proof,a.output)
