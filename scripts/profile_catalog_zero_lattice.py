"""Audit one compact cached leaf and profile its exact coefficient lattice.

Use one ACTUAL cached zero per arithmetic unit pair,not every redundant
valid code. The verified incumbent proves feasibility before coefficient
polish. This script never changes a catalog or treats a profile as a QUBO.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import side_residues,separate,features,atomic_json,score
from scripts.probe_collective_rechart_teacher import exact_zero_parameterization


def run(catalog,modulus,output):
    started=time.monotonic();entry=load_modular_cache(catalog)[modulus,1,False]
    if entry[7]or entry[4]or not 2<=entry[0]+entry[1]<=20:raise ValueError('finite20-variable zero-auxiliary product leaf required')
    L,R=tuple(entry[2]),tuple(entry[3]);n=len(L)+len(R);left,right=side_residues(L,modulus),side_residues(R,modulus)
    q=tuple(entry[6]);selected={}
    for lw,rw,unused in entry[5]:
        if unused:raise ValueError('product cache has an unexpected output word')
        pair=int(left[lw]),int(right[rw]);word=int(lw)|(int(rw)<<len(L))
        if pair[0]*pair[1]%modulus!=1:raise ValueError('invalid cached witness arithmetic')
        if pair not in selected or (word.bit_count(),word)<(selected[pair].bit_count(),selected[pair]):selected[pair]=word
    expected={(x,pow(x,-1,modulus))for x in range(1,modulus)if __import__('math').gcd(x,modulus)==1}
    if set(selected)!=expected:raise ValueError('cached unit witness interface incomplete')
    _,audit=separate(q,left,right,modulus,1,exact=True)
    if audit['status']!='verified':raise ValueError('cached incumbent failed whole-cube integer audit')
    _,Z=features(sorted(selected.values()),n)
    if np.any(Z.astype(np.int64)@np.asarray(q,dtype=np.int64)):raise ValueError('cached selected words not exact zeros')
    _,summary,proof=exact_zero_parameterization(Z)
    D=proof['denominator'];report=dict(format='cryptoqubo.catalog-zero-lattice-profile.v1',
        status='cached_integer_leaf_and_full_rational_zero_kernel_verified',
        catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),modulus=modulus,k=1,
        left_basis=L,right_basis=R,variables=n,auxiliary_bits=0,baseline_score=score(q),
        selected_words=sorted(selected.values()),source_coefficients=q,source_integer_cube_audit=audit,
        source_actual_boolean_assignments=1<<n,exact_zero_parameterization=summary,
        exact_zero_kernel_proof=proof,dyadic_denominator_supported=(D>0 and D<=256 and not D&(D-1)),
        physical_coefficient_shift=[0]*len(q),
        already_disjoint_ports_NOT_the_high_orbit_COPY_adapter=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print(dict(modulus=modulus,variables=n,old_maxQ=max(map(abs,q)),denominator=D,
        rank=summary['exact_zero_rank'],free=summary['free_real_coefficients'],seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--catalog',type=Path,required=True)
    p.add_argument('--modulus',type=int,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.catalog,a.modulus,a.output)
