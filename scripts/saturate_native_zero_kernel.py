"""Determine whether the saved475-direction native lattice misses integer QUBOs."""
from pathlib import Path
from math import gcd
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.native_integer_zero_lattice import from_rref
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.recover_dyadic_zero_lattice import exact_determinant


def run(kernel,output):
    from flint import fmpz_mat
    began=time.monotonic();raw=kernel.read_bytes();k=json.loads(raw)
    if output.exists()or k['core_variables']!=40 or not k['basis_proof']['full_rational_quadratic_zero_space_proved']:raise ValueError('fresh reviewed native40 rational kernel required')
    _,Z=features(k['complete_good_zero_words'],40);Z=Z.astype(np.int64)
    old=np.asarray(k['basis'],dtype=np.int64);indices=k['basis_proof']['independent_zero_rows']
    report=dict(status='native_integer_saturation_RREF_in_progress',kernel_sha256=hashlib.sha256(raw).hexdigest(),
                source_problem_sha256=k['source_problem_sha256'],carry_sha256=k['carry_sha256'],core_variables=40,
                integer_feasibility_or_global_positivity_NOT_claimed=True)
    atomic_json(output,report)
    R,D,rank=fmpz_mat(Z[indices].tolist()).rref();D=int(D);rank=int(rank)
    entries=[[int(R[i,j])for j in range(Z.shape[1])]for i in range(rank)]
    common=abs(D)
    for row in entries:
        for value in row:common=gcd(common,value)
    D//=common;entries=[[v//common for v in row]for row in entries]
    if D<0:D=-D;entries=[[-v for v in row]for row in entries]
    pivots=[next(i for i,v in enumerate(row)if v)for row in entries]
    if rank!=346 or len(pivots)+len(old)!=821 or int(fmpz_mat(Z[:,pivots].tolist()).rank())!=rank:
        raise ValueError('rational rank/free parameter count changed')
    report.update(status='native_RREF_complete_preparing_integer_congruences',RREF_denominator=D,
                  integer_reduced_rows=entries,pivot_columns=pivots,seconds=time.monotonic()-began)
    atomic_json(output,report)
    try:B,proof=from_rref(Z,entries,D,pivots)
    except ValueError as error:
        report.update(status='bounded_native_integer_saturation_unresolved_NOT_infeasibility',reason=str(error),seconds=time.monotonic()-began)
        atomic_json(output,report);print(report['status'],D,str(error),flush=True);return
    free=proof['free_columns'];old_volume=abs(exact_determinant(old[:,free].tolist()));full_volume=proof['free_coordinate_lattice_index']
    if np.any(Z@old.T)or not old_volume or old_volume%full_volume:raise ValueError('old basis is not contained in the claimed full integer kernel')
    index=old_volume//full_volume
    report.update(status='full_native_integer_zero_lattice_constructed_and_old_index_exactly_verified',
        full_integer_kernel_proof=proof,full_integer_basis=B.tolist(),stored_old_basis_index=index,
        old_integer_basis_was_complete=index==1,old_free_projection_determinant=old_volume,
        seconds=time.monotonic()-began)
    atomic_json(output,report);print(report['status'],'D',D,'oldindex',index,'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--kernel',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.kernel,a.output)
