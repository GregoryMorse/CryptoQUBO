"""Exact affine dependencies of complete verified catalog zero sets.

Rank is a statement about a specific source zero set, not a lower bound on
all inverse encodings. Integer reconstructions can be eliminated by literal
quadratic substitution plus nonnegative T(T-1) domain penalties.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,inverse_leaf_fingerprint,verify_shared_leaf)
from scripts.polish_streaming_fixed_leaf import atomic_json


def elimination_data(parent):
    audit=verify_shared_leaf(parent);n=parent['variables']
    bits=((np.asarray(audit['all_zero_words'],dtype=np.int64)[:,None]>>np.arange(n))&1)
    B=sp.Matrix(np.column_stack((np.ones(len(bits),dtype=np.int64),bits)))
    columns=list(B.rref()[1]);r=len(columns)-1
    result=dict(modulus=parent['modulus'],variables=n,affine_rank_including_constant=r+1,
        removable_coordinates=n-r,source_fingerprint=inverse_leaf_fingerprint(parent),
        complete_source_zeros=len(bits),source_parent=parent,
        status='no_affine_coordinate_dependency_in_this_source')
    if r==n:return result
    if columns[0]!=0:raise AssertionError('constant column must be in the selected basis')
    basis=B[:,columns];rows=list(basis.T.rref()[1]);inverse=basis[rows,:].inv()
    U=inverse*B[rows,:]
    if basis*U!=B:raise AssertionError('affine reconstruction does not cover every source zero')
    denominator=int(sp.ilcm(*[v.q for v in U]))
    result.update(status='integer_affine_elimination_ready'if denominator==1 else'rational_affine_dependency',
        retained_source_coordinates=[i-1 for i in columns[1:]],pivot_rows=rows,
        reconstruction_denominator=denominator,
        reconstruction_numerators=np.asarray(U*denominator,dtype=np.int64).T[1:].tolist())
    return result


def run(output):
    if output.exists():raise ValueError('fresh immutable affine-dependency census required')
    started=time.monotonic();seen=set();records=[]
    for path in(SHARED_CATALOG,SHARED_MAXQ2_CATALOG):
        data=json.loads(path.read_bytes())
        for parent in [*data['entries'],*data.get('coefficient_frontier_variants',[])]:
            identity=inverse_leaf_fingerprint(parent)
            if identity in seen:continue
            seen.add(identity);record=elimination_data(parent);records.append(record)
            atomic_json(output,dict(status='in_progress',records=records))
            print(record['modulus'],record['variables'],record['removable_coordinates'],record['status'],flush=True)
    atomic_json(output,dict(status='exact_affine_source_dependency_census_complete',records=records,
        source_catalog_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output)
