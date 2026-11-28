"""Audit a higher carry-bit cell and distinguish it from existing cells.

Rebuild its globally nonnegative integer-root polynomial and entire parent
care function. If its function is outside the FULL affine-quadratic truth
space,construct an exact GF2 moment separator. A working coefficient4cell
can instead be an ordinary majority in another guise;that is not new ground.
"""
from itertools import combinations
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from compiler.affine_root_qubo import adjacent_root_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json


def quadratic_space_separator(A,values):
    N=len(A);n=A.shape[1]-1;columns=[(1<<N)-1,*(bit_column(A[:,i])for i in range(1,n+1))]
    columns.extend(bit_column(A[:,i]&A[:,j])for i,j in combinations(range(1,n+1),2))
    span=BinarySpan(columns);target=bit_column(values);rem,_=span.reduce(target)
    if not rem:return None,dict(inside_full_affine_quadratic_space=True,full_space_rank=len(span.basis))
    pivot=rem.bit_length()-1;witness=0
    for i in range(N):
        if span.reduce(1<<i)[0]>>pivot&1:witness|=1<<i
    if any((witness&col).bit_count()%2 for col in columns)or (witness&target).bit_count()%2!=1:raise ValueError('exact quadratic moment separator failed')
    return witness,dict(inside_full_affine_quadratic_space=False,full_space_rank=len(span.basis),
        separating_care_rows=[i for i in range(N)if witness>>i&1],all_affine_quadratic_moments_cancel_mod2=True,output_moment_mod2=1)


def run(source,problem,candidate,output,*,old_bank=None):
    data=json.loads(source.read_text());saved=json.loads(candidate.read_text())
    if saved['status']!='higher_carry_cell_verified_on_parent_REQUIRES_carry_program'or saved['source_problem_sha256']!=hashlib.sha256(problem.read_bytes()).hexdigest():raise ValueError('source-bound exact higher cell required')
    with np.load(problem,allow_pickle=False)as f:A=f['A'];inverse=f['inverse'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
    n=data['inputs'];words=data['input_words'];fresh=np.asarray([[1,*(w>>i&1 for i in range(n))]for w in words],dtype=np.int64)
    if meta['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or not np.array_equal(A,fresh):raise ValueError('fresh full care matrix differs')
    coeff=saved['integer_affine_form']
    if len(coeff)!=n+1 or any(type(v)is not int for v in coeff)or sum(map(abs,coeff))>=1<<20:raise ValueError('bounded literal integer count form required')
    S=A@np.asarray(coeff,dtype=np.int64)
    if np.any(~np.isin(S,[0,1,4,5])):raise ValueError('higher cell leaves required count domain on actual care')
    y=S//4
    if tuple(map(int,y))!=tuple(saved['actual_output_values']):raise ValueError('submitted higher-cell truth function differs')
    q=adjacent_root_penalty(coeff[0],(*coeff[1:],-4));witness,geometry=quadratic_space_separator(A,y)
    result=dict(format='cryptoqubo.independently-audited-higher-carry-cell.v1',status='higher_cell_valid_functional_scope_audited_NOT_a_modular_leaf',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),candidate_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),
        actual_care_rows=len(A),integer_affine_form=coeff,output_coefficient=-4,coefficients=q,maxQ=max(map(abs,q)),NNZ=sum(v!=0 for v in q),
        global_nonnegativity_by_integer_adjacent_root_identity=True,unique_output_on_entire_actual_care=True,
        real_affine_output=bool(np.array_equal(A@(inverse@y[minor]),y)),geometry=geometry,
        not_a_modular_carry_encoding=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if old_bank is not None:
        affine=BinarySpan(((1<<len(A))-1,*(bit_column(A[:,j])for j in range(1,n+1))));target=affine.reduce(bit_column(y))[0]
        with np.load(old_bank,allow_pickle=False)as f:Q=f['quotients']
        chunks=Q.shape[1];packed=np.asarray([(target>>(64*j))&((1<<64)-1)for j in range(chunks)],dtype=np.uint64)
        indices=np.flatnonzero(np.all(Q==packed,axis=1));result['already_in_existing_root_AND_MAJ_bank']=bool(len(indices));result['existing_bank_matches']=list(map(int,indices[:8]))
    atomic_json(output,result);print(dict(status=result['status'],outside_full_quadratic_space=not geometry['inside_full_affine_quadratic_space'],known_bank=result.get('already_in_existing_root_AND_MAJ_bank'),maxQ=result['maxQ']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','candidate','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--old-bank',type=Path);a=p.parse_args();run(a.source,a.problem,a.candidate,a.output,old_bank=a.old_bank)
