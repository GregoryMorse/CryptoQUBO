"""Exact alias zero-equivalence modulo the retained quadratic zero rows.

Two native feature rows with proportional nonzero quotient vectors impose
the same ZERO equation, not necessarily the same energy or Boolean function.
All quotient calculations are rational, with integer reconstruction checks.
No QUBO feasibility or uniform compiler follows from a quotient census.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
from functools import reduce
from math import gcd,lcm
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.diagnose_quadratic_zero_face import modular_pivots
from scripts.polish_streaming_fixed_leaf import features,atomic_json


def primitive_key(row):
    values=tuple(map(int,row));divisor=reduce(gcd,map(abs,values),0)
    if not divisor:return values
    sign=1 if next(v for v in values if v)>0 else -1
    return tuple(sign*v//divisor for v in values)


def exact_row_quotient(kept,targets):
    import sympy as sp
    K=np.asarray(kept,dtype=np.int64);F=np.asarray(targets,dtype=np.int64)
    if (K.ndim!=2 or F.ndim!=2 or K.shape[1]!=F.shape[1] or max(K.shape)>512
            or len(F)>4096 or max(np.max(np.abs(K),initial=0),np.max(np.abs(F),initial=0))>16):
        raise ValueError('bounded small integral feature matrices required')
    chosen=modular_pivots(K.T);independent=K[list(chosen)]
    R,pivots=sp.Matrix(independent.tolist()).rref()
    if len(pivots)!=len(chosen):raise AssertionError('modular independent minor lost rational rank')
    denominator=lcm(*(int(v.q) for v in R)) if R.rows else 1
    if denominator.bit_length()>512:raise ValueError('quotient rational height guard reached')
    integers=[[int(v*denominator) for v in R.row(i)] for i in range(R.rows)]
    maximum=max((abs(v) for row in integers for v in row),default=0)
    # A proven product-sum bound, not an assumption that integer BLAS is exact.
    bound=max(denominator*16,16*len(chosen)*maximum)
    dtype=np.int64 if bound<1<<62 else object
    B=np.asarray(integers,dtype=dtype).reshape((len(chosen),K.shape[1]));A=K[:,list(pivots)].astype(dtype)
    if np.any(A@B!=denominator*K.astype(dtype)):
        raise ValueError('modular rows omitted a rationally independent kept equation')
    free=tuple(i for i in range(K.shape[1]) if i not in pivots)
    residue=denominator*F[:,list(free)].astype(dtype)-F[:,list(pivots)].astype(dtype)@B[:,list(free)]
    return dict(independent_row_indices=chosen,pivot_columns=pivots,free_columns=free,
        denominator=denominator,integer_reduced_rows=integers,exact_rank=len(chosen),
        quotients=[[int(v) for v in row] for row in residue])


def run(master,face_proof,output):
    started=time.monotonic();data=json.loads(master.read_text());face=json.loads(face_proof.read_text())
    if data['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest():raise ValueError('different frozen face')
    base=face['core_decoder'];mask=(1<<base['width'])-1
    fixed=sorted(set(face['zero_face']['selected_zero_words'])-{w for a in data['representatives'] for w in (a,mask^a)})
    words=[w for domain in data['domains'] for w in domain];_,K=features(fixed,base['width']);_,F=features(words,base['width'])
    quotient=exact_row_quotient(K,F);offset=0;groups=[]
    for domain in data['domains']:
        classes={};literal_classes={}
        for w,row in zip(domain,quotient['quotients'][offset:offset+len(domain)]):
            classes.setdefault(primitive_key(row),[]).append(w);literal_classes.setdefault(tuple(row),[]).append(w)
        groups.append(dict(zero_equivalence_classes=list(classes.values()),literal_energy_classes=list(literal_classes.values()),
            forced_zero_words=[w for key,group in classes.items() if not any(key) for w in group]))
        offset+=len(domain)
    result=dict(format='cryptoqubo.collective-alias-exact-quotient.v1',status='exact_quotient_census_ONLY',
        master=master.as_posix(),master_sha256=hashlib.sha256(master.read_bytes()).hexdigest(),
        source_face_sha256=data['source_face_sha256'],fixed_zero_words=fixed,domain_groups=groups,
        original_domain_sizes=list(map(len,data['domains'])),quotient_domain_sizes=[len(g['zero_equivalence_classes']) for g in groups],
        literal_energy_domain_sizes=[len(g['literal_energy_classes']) for g in groups],
        quotient_certificate=quotient,seconds=time.monotonic()-started,public_catalog_mutated=False,
        no_general_leaf_infeasibility_or_uniform_compiler_claim=True)
    atomic_json(output,result);print({k:result[k] for k in ('status','seconds','original_domain_sizes','quotient_domain_sizes','literal_energy_domain_sizes')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('master','face-proof','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.master,a.face_proof,a.output)
