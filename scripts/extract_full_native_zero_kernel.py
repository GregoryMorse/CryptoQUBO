"""Exact full rational native zero space,not a saturated integer lattice.

FLINT proposes integer kernel columns;complete integer annihilation and
two independently computed modular ranks prove rational completeness.
"""
from pathlib import Path
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.recover_sparse_conditional_lattice import independent_rows_mod_prime


def extract(Z):
    from flint import fmpz_mat
    from fpylll import IntegerMatrix,LLL
    Z=np.asarray(Z,dtype=np.int64)
    if Z.shape[1]>821 or len(Z)>4096 or np.max(abs(Z),initial=0)>1:raise ValueError('bounded binary native zero equations required')
    exact=fmpz_mat(Z.tolist());kernel,k=exact.nullspace();rows=[]
    for j in range(k):
        row=[int(kernel[i,j])for i in range(Z.shape[1])];divisor=gcd(*row)
        rows.append([v//divisor for v in row])
    if not rows:raise ValueError('no quadratic zero relations')
    matrix=IntegerMatrix.from_matrix(rows);LLL.reduction(matrix,delta=.75,method='proved')
    B=[[int(matrix[i,j])for j in range(matrix.ncols)]for i in range(matrix.nrows)]
    if max(abs(v)for row in B for v in row)>10**7:raise ValueError('verified reduced integer basis height exceeds safe native arithmetic')
    B=np.asarray(B,dtype=np.int64)
    if np.any(Z@B.T):raise ValueError('a full-kernel proposal fails an original exact zero equation')
    independent_zero=independent_rows_mod_prime(Z);independent_basis=independent_rows_mod_prime(B)
    if len(independent_zero)+len(B)!=Z.shape[1]or len(independent_basis)!=len(B):raise ValueError('modular dimension/independence proof incomplete')
    return B,dict(full_coefficients=Z.shape[1],independent_zero_rows=independent_zero,zero_rank=len(independent_zero),
                  kernel_dimension=len(B),basis_rank_mod_prime=len(independent_basis),all_original_zero_rows_annihilated_exactly=True,
                  full_rational_quadratic_zero_space_proved=True,saturated_integer_lattice_NOT_claimed=True)


def run(checkpoint,output):
    import flint
    started=time.monotonic();saved=json.loads(checkpoint.read_text())
    if output.exists():raise ValueError('fresh exact kernel artifact required')
    n=saved['core_variables'];zeros=saved['complete_good_zero_words'];_,Z=features(np.asarray(zeros,dtype=np.uint64),n)
    B,proof=extract(Z)
    report=dict(format='cryptoqubo.full-rational-native-zero-space.v1',status='exact_full_rational_zero_space_ready',
                checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),source_problem_sha256=saved['source_problem_sha256'],
                carry_sha256=saved['carry_sha256'],source_query=saved['source_query'],core_variables=n,
                complete_good_zero_words=zeros,complete_conditional_wrong_words=saved['complete_conditional_wrong_words'],
                initial_invalid_words=saved['invalid_words'],basis=B.tolist(),basis_proof=proof,flint_version=flint.__version__,
                public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print(report['status'],'rank',proof['zero_rank'],'full dimension',len(B),'basis height',int(np.max(abs(B))),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--checkpoint',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.checkpoint,a.output)
