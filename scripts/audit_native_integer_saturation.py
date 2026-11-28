"""Independent saturation proof without replaying prime-congruence lifting.

Verify RREF recovery and integer containment of cleared generators. Prove
the proposed basis is2-primitive by full row rank modulo2. Since D=16and
D times EVERY integral zero vector lies in the proposed lattice, repeated
2-primitivity proves saturation. No producer congruence routine is imported.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_full_native_coefficients import design
from scripts.polish_streaming_fixed_leaf import atomic_json


def binary_rank(rows):
    pivots={}
    for row in rows:
        bits=sum((int(v)&1)<<i for i,v in enumerate(row))
        while bits:
            pivot=bits.bit_length()-1
            if pivot not in pivots:pivots[pivot]=bits;break
            bits^=pivots[pivot]
    return len(pivots),sorted(pivots)


def run(kernel,saturation,output):
    from flint import fmpz_mat
    began=time.monotonic();raw=saturation.read_bytes();s=json.loads(raw);k=json.loads(kernel.read_text())
    if s['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest()or s['status']!='full_native_integer_zero_lattice_constructed_and_old_index_exactly_verified':
        raise ValueError('complete source-bound saturation result required')
    Z=design(k['complete_good_zero_words'],40);B=np.asarray(s['full_integer_basis'],dtype=np.int64)
    old=np.asarray(k['basis'],dtype=np.int64);R=np.asarray(s['integer_reduced_rows'],dtype=np.int64)
    D=s['RREF_denominator'];pivots=s['pivot_columns'];free=[j for j in range(821)if j not in pivots]
    if D!=16 or B.shape!=(475,821)or len(pivots)!=346:raise ValueError('explicit reviewed native dyadic denominator16scope')
    if(np.any(Z@B.T)or np.any(Z@old.T)or not np.array_equal(R[:,pivots],D*np.eye(346,dtype=np.int64))
       or np.any(Z[:,pivots]@R!=D*Z)or int(fmpz_mat(Z[:,pivots].tolist()).rank())!=346):raise ValueError('independent RREF/kernel checks failed')
    N=np.zeros((821,475),dtype=np.int64)
    for i,col in enumerate(free):N[col,i]=D
    for i,col in enumerate(pivots):N[col]=-R[i,free]
    H=B[:,free];aug=np.c_[H,D*np.eye(475,dtype=np.int64)]
    right,den,rank=fmpz_mat(aug.tolist()).rref();den=int(den)
    if int(rank)!=475:raise ValueError('proposed free-coordinate basis singular')
    entries=[[int(right[i,475+j])for j in range(475)]for i in range(475)]
    if any(v%den for row in entries for v in row):raise ValueError('proposed lattice does not contain every cleared RREF generator')
    U=[[v//den for v in row]for row in entries]
    if fmpz_mat(U)*fmpz_mat(B.tolist())!=fmpz_mat(N.T.tolist()):raise ValueError('integer generator containment failed exact replay')
    rank2,columns=binary_rank(B)
    if rank2!=475:raise ValueError('basis is not2-primitive;independent saturation proof fails')
    full_volume=abs(int(fmpz_mat(H.tolist()).det()));old_volume=abs(int(fmpz_mat(old[:,free].tolist()).det()))
    if old_volume%full_volume:raise ValueError('old lattice index not integral')
    index=old_volume//full_volume
    if index!=s['stored_old_basis_index']:raise ValueError('independent original-basis index differs')
    report=dict(status='native_full_integer_lattice_saturation_independently_proved',source_saturation_sha256=hashlib.sha256(raw).hexdigest(),
        kernel_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),integer_basis_rows=475,native_coefficients=821,
        all2048_zero_rows_replayed=True,RREF_denominator=16,cleared_generators_integrally_contained=True,
        integer_generator_containment_coordinates=U,full_basis_binary_rank=rank2,binary_pivot_columns=columns,
        saturation_argument='For every integral kernel q,16q is an integer combination of the cleared RREF generators,all inB. If2v is inB,full row rank ofB modulo2forces all combination coefficients even,hence v inB. Repeat four times.',
        stored_old_basis_index=index,stored_old_basis_index_is_power_of_two=not(index&(index-1)),
        stored_old_basis_index_log2=index.bit_length()-1 if not(index&(index-1))else None,
        no_congruence_lifting_producer_imported=True,integer_feasibility_or_global_positivity_NOT_claimed=True,
        seconds=time.monotonic()-began)
    atomic_json(output,report);print(report['status'],'oldindexlog2',report['stored_old_basis_index_log2'],'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('kernel','saturation','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.kernel,a.saturation,a.output)
