"""Targeted integer-affine Boolean completion for a known pair-root input.

For U+V-z to be Boolean,V MUST equal z wherever U!=z. The trivial V=1-U
always works but covers nothing. All other affine completions lie in the
exact nullspace of those forced rows. Full rank excludes a nontrivial
partner;nullity1is searched completely over integers. Higher nullity uses
an explicitly bounded heuristic,never a general infeasibility claim.
"""
from pathlib import Path
from itertools import product
import argparse,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.quadratic_teacher_rank_screen import modular_rank_certificate
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.compile_pair_root_cover_cell import pair_cover
from scripts.polish_streaming_fixed_leaf import atomic_json


def integer_nullspace(A):
    from sympy import Matrix
    cert=modular_rank_certificate(A);n=A.shape[1];r=cert['rank']
    if r==n:return (),cert
    selected=Matrix(A[cert['row_indices']].tolist());vectors=[]
    for v in selected.nullspace():
        D=math.lcm(*(int(a.q)for a in v));row=[int(a*D)for a in v];g=math.gcd(*row);row=tuple(a//g for a in row)
        if sum(map(abs,row))>=2**40:raise ValueError('finite exact affine-kernel height guard reached')
        vectors.append(row)
    K=np.asarray(vectors,dtype=np.int64)
    if len(vectors)!=n-r or np.any(A@K.T):raise ValueError('selected modular minor did not yield the full rational nullspace')
    return tuple(vectors),cert


def run(source,pool,output,*,start=0,stop=None,seconds=85):
    if not 10<=seconds<=150:raise ValueError('bounded10..150second completion probe required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());saved=json.loads(pool.read_text());index=saved['case_index']
    if saved['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('actual codebook and known root pool differ')
    record,_,_=care_geometry(data,index);prefix=saved['prefix_words'];roots=saved['root_functions'];Z=saved['target_output_column'];n=39
    expected=tuple(w+((c&63)<<33)for w,c in zip(data['input_words'],record['output_codes']))
    if tuple(prefix)!=expected or Z!=sum((c>>6&1)<<i for i,c in enumerate(record['output_codes'])):
        raise ValueError('complete actual retained-gate care and target required')
    stop=len(roots)if stop is None else stop
    if not 0<=start<stop<=len(roots):raise ValueError('explicit finite root interval required')
    A=np.asarray([[1,*(w>>j&1 for j in range(n))]for w in prefix],dtype=np.int64);universe=(1<<len(prefix))-1
    old={min(v,universe^v)for v,_ in roots};new={};cases=[];tested=0;covered=0
    for root_index in range(start,stop):
        value,(constant,row)=roots[root_index]
        if(len(row)!=n or any(type(v)is not int for v in(constant,*row))or sum(abs(v)for v in(constant,*row))>=2**40
                or not np.array_equal(A@np.asarray((constant,*row),dtype=np.int64),
                    np.asarray([value>>i&1 for i in range(len(prefix))],dtype=np.int64))):
            raise ValueError('known input root does not exactly match every actual care row')
        for phase in(0,1):
            if time.monotonic()>=deadline:break
            U=value^(universe if phase else 0);c=1-constant if phase else constant;coeff=tuple(-a for a in row)if phase else tuple(row)
            mismatch=U^Z;forced=[i for i in range(len(prefix))if mismatch>>i&1]
            if not forced:raise ValueError('target unexpectedly is an existing affine coordinate;handle elimination explicitly')
            K,minor=integer_nullspace(A[forced]);d=len(K);tested+=1
            item=dict(root_index=root_index,literal_phase=phase,forced_rows=len(forced),rank=minor['rank'],nullity=d,
                modular_minor_rows=[forced[i]for i in minor['row_indices']],modular_minor_columns=minor['column_indices'])
            if not d:item['status']='unique_complement_partner_covers_no_rows';cases.append(item);continue
            if d>6:item['status']='higher_nullity_NOT_searched';cases.append(item);continue
            basis=np.asarray(K,dtype=np.int64);columns=A@basis.T
            baseline=np.asarray([1-(U>>i&1)for i in range(len(prefix))],dtype=np.int64)
            domain=range(-2,3)if d<=4 else range(-1,2)
            choices=np.asarray([t for t in product(domain,repeat=d)if any(t)],dtype=np.int64).T
            values=baseline[:,None]+columns@choices;valid=np.flatnonzero(np.all((values>=0)&(values<=1),axis=0));accepted=0
            for j in valid:
                t=choices[:,int(j)];F=t@basis;vcoeff=np.asarray((1-c,*(-a for a in coeff)),dtype=np.int64)+F
                truth=values[:,int(j)];V=sum(int(a)<<i for i,a in enumerate(truth));cover=pair_cover(U,V,Z,universe)
                if not cover:continue
                if not np.array_equal(A@vcoeff,truth):raise ValueError('new Boolean root failed full exact affine replay')
                form=(int(vcoeff[0]),tuple(map(int,vcoeff[1:])));canonical=V
                if universe^canonical<canonical:canonical^=universe;form=(1-form[0],tuple(-a for a in form[1]))
                if canonical not in old:
                    quality=sum(abs(a)for a in(form[0],*form[1]))
                    if canonical not in new or quality<sum(abs(a)for a in(new[canonical][0],*new[canonical][1])):new[canonical]=form
                covered|=cover;accepted+=1
            item.update(status='bounded_partner_completions_checked',complete_integer_partner_search=d==1,
                rational_kernel_basis=K,coefficient_choices=len(choices.T),valid_Boolean_completions=int(len(valid)),useful_pair_completions=accepted)
            cases.append(item)
        if time.monotonic()>=deadline:break
    report=dict(format='cryptoqubo.targeted-pair-root-partner-completion.v1',status='bounded_exact_partner_completions_replayed',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),pool_sha256=hashlib.sha256(pool.read_bytes()).hexdigest(),case_index=index,
        requested_root_interval=(start,stop),tested_signed_known_roots=tested,complete_requested_interval=tested==2*(stop-start),
        known_roots=len(roots),new_root_functions=sorted(new.items()),new_roots=len(new),new_pair_cover_rows=covered.bit_count(),
        new_pair_cover_union=covered,cases=cases,
        full_rank_or_nullity1_cases_are_exact_scope_results=True,higher_nullity_bounded_search_NOT_complete=True,
        general_QUBO_or_arbitrary_pair_root_infeasibility_NOT_claimed=True,public_catalog_mutated=False,
        uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print({k:report[k]for k in('status','tested_signed_known_roots','new_roots','new_pair_cover_rows','complete_requested_interval','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','pool','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--start',type=int,default=0);p.add_argument('--stop',type=int);p.add_argument('--seconds',type=float,default=85)
    a=p.parse_args();run(a.source,a.pool,a.output,start=a.start,stop=a.stop,seconds=a.seconds)
