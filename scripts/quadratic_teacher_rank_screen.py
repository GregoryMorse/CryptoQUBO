"""Coefficient-free sufficient rejection of an entire nonlinear zero teacher.

Old parent care S has exact quadratic-feature rank R and affine rank A.
On S times b independent Boolean bits,the quadratic rank is
R+b*A+binomial(b,2). If a proposed output teacher already has that many
independent feature rows,every quadratic vanishing there vanishes on ALL
parent-care/output codes. It therefore cannot separate even one wrong code.

Ranks below that bound are INCONCLUSIVE,not feasible. A modular nonsingular
minor proves independence over Q. Exact parent-kernel annihilation supplies
the separate rational upper bound;no numerical rank or LP status is trusted.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.recover_dyadic_zero_lattice import full_dyadic_kernel

PRIME=65521


def modular_rank_certificate(matrix,*,stop_rank=None,prime=PRIME):
    raw=np.asarray(matrix)
    if (raw.ndim!=2 or raw.shape[0]>2048 or raw.shape[1]>1024 or not np.issubdtype(raw.dtype,np.integer)
            or np.max(np.abs(raw),initial=0)>10**6 or prime!=PRIME):raise ValueError('bounded exact modular feature matrix required')
    A=raw.astype(np.int64,copy=True)%prime;labels=np.arange(len(A));rows=[];columns=[];rank=0
    for j in range(A.shape[1]):
        hit=np.flatnonzero(A[rank:,j])
        if not len(hit):continue
        i=rank+int(hit[0])
        if i!=rank:A[[rank,i]]=A[[i,rank]];labels[[rank,i]]=labels[[i,rank]]
        pivot=int(A[rank,j]);A[rank,j:]=A[rank,j:]*pow(pivot,-1,prime)%prime
        if rank+1<len(A):
            factors=A[rank+1:,j].copy()
            A[rank+1:,j+1:]=(A[rank+1:,j+1:]-factors[:,None]*A[rank,j+1:])%prime
            A[rank+1:,j]=0
        rows.append(int(labels[rank]));columns.append(j);rank+=1
        if rank==len(A)or stop_rank is not None and rank>=stop_rank:break
    # rows are the selected ORIGINAL rows in pivot order,so the minor's sign
    # is not the sign of swaps in the full rectangular matrix. Replay that
    # minor independently before using any saved determinant value.
    return dict(rank=rank,row_indices=rows,column_indices=columns,prime=prime,
        independence_over_Q_proved_by_modular_minor=True)


def verify_rank_minor(matrix,certificate):
    rows=certificate['row_indices'];cols=certificate['column_indices'];r=certificate['rank'];A=np.asarray(matrix)
    if len(rows)!=r or len(cols)!=r or len(set(rows))!=r or len(set(cols))!=r:
        raise ValueError('distinct complete modular minor indices required')
    if any(type(i)is not int or not 0<=i<len(A)for i in rows)or any(type(i)is not int or not 0<=i<A.shape[1]for i in cols):
        raise ValueError('rank minor outside its literal feature matrix')
    check=modular_rank_certificate(A[np.ix_(rows,cols)])
    if check['rank']!=r:raise ValueError('claimed rational independence minor is singular modulo prime')
    return r


def parent_upper_bound(words,width,free_bits):
    if not 1<=width<=25 or not 1<=free_bits<=7 or len(words)>512:raise ValueError('bounded parent tensor feature rank required')
    bits,Z=features(words,width);B,kernel=full_dyadic_kernel(Z.astype(np.int64))
    exact_rank=kernel['exact_zero_parameterization']['exact_zero_rank'];nf=Z.shape[1]
    lower=modular_rank_certificate(Z);affine=np.column_stack((bits,np.ones(len(bits),dtype=np.int8)))
    ar=modular_rank_certificate(affine)
    if lower['rank']!=exact_rank or ar['rank']!=width+1 or len(B)!=nf-exact_rank:
        raise ValueError('exact parent quadratic rank or full affine rank not verified')
    verify_rank_minor(Z,lower);verify_rank_minor(affine,ar)
    if np.any(Z.astype(np.int64)@B.T):raise ValueError('parent zero kernel does not annihilate every old care row')
    # The exact kernel constructor separately proves its row rank via its
    # nonsingular free-coordinate congruence lattice;keep that proof explicit.
    total=exact_rank+free_bits*ar['rank']+free_bits*(free_bits-1)//2
    return dict(parent_width=width,parent_words=list(words),independent_free_bits=free_bits,
        parent_quadratic_rank=exact_rank,parent_affine_rank=ar['rank'],total_quadratic_rank=total,
        parent_quadratic_rank_minor=lower,parent_affine_rank_minor=ar,
        exact_parent_kernel=B.tolist(),exact_parent_kernel_proof=kernel,
        tensor_rank_formula='R+b*A+binomial(b,2)',rational_upper_bound_NOT_just_a_modular_lower_bound=True)


def screen_teacher(words,width,upper):
    parent_width=upper['parent_width'];parents=set(upper['parent_words']);mask=(1<<parent_width)-1
    if (width!=parent_width+upper['independent_free_bits']or upper['independent_free_bits']<2
            or len(words)!=2*len(parents)or len({w&((1<<(parent_width+1))-1)for w in words})!=len(words)
            or any(type(w)is not int or not 0<=w<1<<width or w&mask not in parents for w in words)):
        raise ValueError('one output code per actual parent times promoted input is required')
    _,Z=features(words,width);minor=modular_rank_certificate(Z,stop_rank=upper['total_quadratic_rank'])
    if minor['rank']>upper['total_quadratic_rank']:raise ValueError('teacher is not a subset of the proved tensor care domain')
    rejected=minor['rank']==upper['total_quadratic_rank']
    return dict(status='exact_full_relative_rank_teacher_infeasible'if rejected else 'rank_screen_inconclusive_NOT_feasible',
        modular_teacher_rank=minor['rank'],proved_all_code_care_rank=upper['total_quadratic_rank'],
        rank_minor=minor,all_wrong_output_words_forced_zero_if_rejected=rejected,
        global_leaf_or_other_teacher_infeasibility_NOT_claimed=True)


def run(source,output):
    started=time.monotonic();data=json.loads(source.read_text());parent=data['parent_case'];n=parent['width']
    actual=tuple(w|(u<<n)for w in parent['selected']for u in (0,1))
    if tuple(data['input_words'])!=actual:raise ValueError('a complete parent times promoted-bit care chart is required')
    upper=parent_upper_bound(parent['selected'],n,1+data['outputs']);records=[]
    for i,variant in enumerate(data['variants']):
        teacher=[w+(c<<data['inputs'])for w,c in zip(data['input_words'],variant['output_codes'])]
        result=screen_teacher(teacher,data['inputs']+data['outputs'],upper);records.append(dict(case_index=i,**result))
    report=dict(format='cryptoqubo.relative-quadratic-teacher-rank.v1',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        exact_parent_tensor_upper_bound=upper,cases=records,
        exact_rejections=sum(r['status']=='exact_full_relative_rank_teacher_infeasible'for r in records),
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print(dict(exact_rejections=report['exact_rejections'],cases=len(records),
        all_code_rank=upper['total_quadratic_rank'],seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source,a.output)
