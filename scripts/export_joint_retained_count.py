"""Exact finite all-phase model for one count using ALL retained states.

For Boolean coordinates b and even constant coefficient c0,
 floor(S/2)=choose(S,2)=sum odd(ci)odd(cj)bi*bj + sum bit1(ci)bi
 modulo2,up to a constant. Modulo the original parent-affine functions only
the retained-state linear terms remain. Count values0..3 on a nonsingular
minor bound every coefficient exactly,including rational-minor cases.
"""
from pathlib import Path
from itertools import combinations
from functools import reduce
from math import lcm
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_all_retained_count import load_case,design,sha
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json


def exact_minor(B):
    import sympy as sp
    basis={};rows=[]
    for i,row in enumerate(B):
        value=sum((int(v)&1)<<j for j,v in enumerate(row))
        while value:
            p=value.bit_length()-1
            if p not in basis:basis[p]=value;rows.append(i);break
            value^=basis[p]
        if len(rows)==B.shape[1]:break
    if len(rows)!=B.shape[1]:raise ValueError('count basis not full GF2rank;no infeasibility claimed')
    inverse=sp.Matrix(B[rows].tolist()).inv(method='DM');D=lcm(*(int(v.q)for v in inverse));M=[[int(D*v)for v in row]for row in inverse.tolist()]
    if D>1<<30 or max(sum(abs(v)for v in row)for row in M)>1<<44:raise ValueError('exact arithmetic height guard,not infeasibility')
    M=np.asarray(M,dtype=np.int64);C=B@M
    if not np.array_equal(M@B[rows],D*np.eye(len(M),dtype=np.int64)):raise ValueError('rational minor inverse identity failed')
    low=np.asarray([-(3*sum(-int(v)for v in row if v<0)//D)for row in M],dtype=np.int64)
    high=np.asarray([3*sum(int(v)for v in row if v>0)//D for row in M],dtype=np.int64)
    return np.asarray(rows,dtype=np.int64),M,D,C,low,high


def run(source,problem,carry,technology,seed_report,output,*,removed_mask,teacher='published'):
    started=time.monotonic();data,A,N,minor,forms,old,bits=load_case(source,problem,carry,technology,seed_report,teacher=teacher)
    B0,retained=design(A,old,removed_mask)
    # Literal zero columns can be omitted without changing any integer form.
    active=np.flatnonzero(np.any(B0!=0,axis=0));B=B0[:,active]
    if active[0]!=0:raise ValueError('constant coordinate unexpectedly absent')
    rows,M,D,C,low,high=exact_minor(B)
    affine=BinarySpan(bit_column(A[:,j])for j in range(A.shape[1]));columns=[bit_column(B[:,j])for j in range(1,B.shape[1])]
    quadratic=[affine.reduce(columns[i]&columns[j])[0]for i,j in combinations(range(len(columns)),2)]
    kept_axes=[j for j,column in enumerate(active)if column>=A.shape[1]]
    linear=[affine.reduce(bit_column(B[:,j]))[0]for j in kept_axes]
    target=affine.reduce(bit_column(np.bitwise_xor.reduce(old[:,[j for j in range(old.shape[1])if removed_mask>>j&1]],axis=1)))[0]
    space=BinarySpan([*quadratic,*linear]);pivots=sorted(space.basis)
    if space.reduce(target)[0]:raise ValueError('known target outside full retained quadratic space')
    pack=lambda value:[(sum((value>>p&1)<<i for i,p in enumerate(pivots))>>(64*k))&((1<<64)-1)for k in range((len(pivots)+63)//64)]
    if len(BinarySpan(sum((v[0]>>p&1)<<i for i,p in enumerate(pivots))for v in space.basis.values()).basis)!=len(pivots):raise ValueError('full geometry projection not injective')
    metadata=dict(format='cryptoqubo.exact-all-phase-retained-count-problem.v1',control=bool(data.get('control',False)),
        retained_teacher=data['retained_teacher'],retained_teacher_forms_sha256=data['retained_teacher_forms_sha256'],
        source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),technology_bank_sha256=sha(technology),
        removed_mask=removed_mask,retained_teacher_indices=retained,parent_columns=A.shape[1],coefficient_columns=B.shape[1],
        quadratic_dimension=len(pivots),minor_denominator=D,all_physical_affine_phases_eliminated_exactly=True,
        coefficient_bounds_derived_from_full_count_range_NOT_guessed=True,constant_even_by_S_to_3_minus_S_complement_symmetry=True,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True,exist_ok=True)
    if output.exists():raise ValueError('fresh immutable joint-count problem required')
    np.savez_compressed(output,A=A,parent_inverse=N,parent_minor=minor,teacher_forms=forms,old=old,carry=bits,Bfull=B0,
        active_columns=active,count_minor=rows,inverse_numerator=M,denominator=np.asarray(D),C_numerator=C,
        coefficient_low=low,coefficient_high=high,retained_coefficient_axes=np.asarray(kept_axes,dtype=np.int64),
        quadratic=np.asarray([pack(v)for v in quadratic],dtype=np.uint64).reshape(len(quadratic),(len(pivots)+63)//64),
        linear=np.asarray([pack(v)for v in linear],dtype=np.uint64).reshape(len(linear),(len(pivots)+63)//64),
        target=np.asarray(pack(target),dtype=np.uint64),metadata=np.asarray(json.dumps(metadata)))
    report=dict(format='cryptoqubo.exact-all-phase-retained-count-export.v1',status='exact_finite_all_phase_count_problem_exported',
        problem_sha256=sha(output),metadata=metadata,seconds=time.monotonic()-started)
    atomic_json(output.with_suffix('.export.json'),report);print(dict(columns=B.shape[1],rank=len(pivots),D=D,seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry','technology','seed-report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--removed-mask',type=int,required=True);p.add_argument('--teacher',default='published');a=p.parse_args();run(a.source,a.problem,a.carry,a.technology,a.seed_report,a.output,removed_mask=a.removed_mask,teacher=a.teacher)
