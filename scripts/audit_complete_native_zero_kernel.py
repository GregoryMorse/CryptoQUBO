"""Independent exact all-zero replay and two rational-rank checks via FLINT."""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(checkpoint,kernel,output):
    from flint import fmpz_mat
    started=time.monotonic();saved=json.loads(kernel.read_text());prior=json.loads(checkpoint.read_text())
    if saved['checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest():raise ValueError('kernel checkpoint changed')
    for key in('source_problem_sha256','carry_sha256','source_query','core_variables','complete_good_zero_words','complete_conditional_wrong_words'):
        if saved[key]!=prior[key]:raise ValueError('kernel source truth binding differs')
    if saved['initial_invalid_words']!=prior['invalid_words']:raise ValueError('kernel lost saved witnesses')
    n=saved['core_variables'];words=saved['complete_good_zero_words'];bits=np.asarray([[w>>i&1 for i in range(n)]for w in words],dtype=np.int64)
    Z=np.column_stack([bits,*(bits[:,i]*bits[:,j]for i,j in combinations(range(n),2)),np.ones(len(bits),dtype=np.int64)])
    B=np.asarray(saved['basis'],dtype=np.int64);indices=saved['basis_proof']['independent_zero_rows']
    if any(type(i)is not int or not 0<=i<len(Z)for i in indices)or len(set(indices))!=len(indices):raise ValueError('invalid rank minor rows')
    if np.any(Z@B.T):raise ValueError('kernel does not vanish on every original good row')
    zero_rank=fmpz_mat(Z[indices].tolist()).rank();basis_rank=fmpz_mat(B.tolist()).rank()
    if zero_rank!=len(indices)or basis_rank!=len(B)or zero_rank+basis_rank!=Z.shape[1]:raise ValueError('independent rational dimension equality failed')
    report=dict(status='full_native_rational_zero_space_independently_proved',kernel_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),
                complete_zero_rows=len(Z),all_quadratic_coefficients=Z.shape[1],zero_rank=zero_rank,full_kernel_dimension=basis_rank,
                all_zero_annihilation_exact=True,rational_space_complete=True,integer_lattice_saturation_NOT_claimed=True,
                seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('checkpoint','kernel','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.checkpoint,a.kernel,a.output)
