"""Complete exact affine-root recognition in selected low-rank truth cosets.

A fixed exact invertible real-affine minor determines the ONLY possible
affine lift of any proposed Boolean truth vector. Integer division and full
care replay accept/reject it without MILP. Enumerate low-rank rowspace shifts
of known root functions, not arbitrary coefficient vectors. Completeness is
only for these finite truth cosets, not every possible Boolean root.
"""
from pathlib import Path
import argparse,hashlib,json,math,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_affine_root_product_carry import prepare_inputs
from scripts.probe_carry_quadratic_rank import gate_bank_for_rowspace,rank
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json


def independent_rows(A,prime=65521):
    """Stream a tall bounded care matrix; the old helper caps columns512."""
    if A.ndim!=2 or A.shape[0]>4096 or A.shape[1]>64:raise ValueError('bounded tall affine matrix required')
    basis={};selected=[]
    for i,row in enumerate(A):
        values=[int(v)%prime for v in row]
        for pivot in range(len(values)):
            if not values[pivot]:continue
            if pivot in basis:
                factor=values[pivot];values=[(a-factor*b)%prime for a,b in zip(values,basis[pivot])]
            else:
                inverse=pow(values[pivot],-1,prime);basis[pivot]=[(v*inverse)%prime for v in values];selected.append(i);break
        if len(selected)==A.shape[1]:break
    return tuple(selected)


def exact_affine_minor(words,width):
    from sympy import Matrix
    A=np.asarray([[1,*(w>>i&1 for i in range(width))] for w in words],dtype=np.int64)
    chosen=independent_rows(A)
    if len(chosen)!=width+1:raise ValueError('full real-affine rank required for unique-root recognition')
    minor=A[list(chosen)];inverse=Matrix(minor.tolist()).inv();D=math.lcm(*(int(v.q) for v in inverse))
    numerator=np.asarray([[int(v*D) for v in inverse.row(i)] for i in range(width+1)],dtype=np.int64)
    if (max(abs(int(v)) for v in numerator.flat)*(width+1)>=2**50 or D>=2**40
            or not np.array_equal(numerator@minor,D*np.eye(width+1,dtype=np.int64))):
        raise ValueError('safe exact affine-minor replay failed')
    return A,chosen,numerator,D


def fit_functions(words,width,functions,*,deadline=None):
    A,chosen,numerator,D=exact_affine_minor(words,width);tests=tuple(range(0,len(words),max(1,len(words)//64)))
    forms=[];columns=[];tested=0;integer_minor=0;partial_passes=0
    mask=(1<<len(words))-1
    for start in range(0,len(functions),256):
        if deadline is not None and time.monotonic()>=deadline:break
        batch=functions[start:start+256]
        B=np.asarray([[v>>i&1 for i in chosen] for v in batch],dtype=np.int64).T
        coefficients=numerator@B;valid=np.flatnonzero(np.all(coefficients%D==0,axis=0));tested+=len(batch);integer_minor+=len(valid)
        if not len(valid):continue
        coefficients=coefficients[:,valid]//D;truth=[batch[int(i)] for i in valid]
        Btest=np.asarray([[v>>i&1 for i in tests] for v in truth],dtype=np.int64).T
        good=np.flatnonzero(np.all(A[list(tests)]@coefficients==Btest,axis=0));partial_passes+=len(good)
        for i in good:
            c=tuple(map(int,coefficients[:,int(i)]));v=truth[int(i)]
            if max(map(abs,c))*(width+1)>=2**50:raise ValueError('unsafe exact affine root height')
            expected=np.asarray([v>>j&1 for j in range(len(words))],dtype=np.int64)
            if not np.array_equal(A@np.asarray(c,dtype=np.int64),expected):continue
            first=(c[0],c[1:]);other=(1-c[0],tuple(-a for a in c[1:]))
            if other<first:first=other;v^=mask
            forms.append(first);columns.append(v)
    return forms,columns,dict(tested=tested,proposed=len(functions),complete=tested==len(functions),
        integer_minor_solutions=integer_minor,partial_row_survivors=partial_passes,full_exact_roots=len(forms),
        exact_minor_rows=chosen,exact_inverse_numerator=numerator.tolist(),exact_inverse_denominator=D,
        every_candidate_has_unique_real_affine_lift=True,numeric_solver_used=False)


def run(reference,geometry,library,rank_report,output,*,seconds=100):
    if not 10<=seconds<=150:raise ValueError('finite exact root-recognition budget required')
    started=time.monotonic();deadline=started+seconds;saved=json.loads(rank_report.read_text())
    if saved['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest():raise ValueError('rank source differs')
    source,base,g,roots,columns=prepare_inputs(reference,geometry,library,saved['case_index']);rows=saved['best_alternating_matrix_rows']
    R=BinarySpan(tuple(rows));vectors=tuple(R.basis[p][0] for p in sorted(R.basis));r=len(vectors);mask=(1<<len(g['words']))-1
    if r>10:raise ValueError('finite rank10 truth-coset guard reached')
    truth_vectors=[]
    for vector in vectors:
        value=0
        for i,col in enumerate(g['columns']):
            if vector>>i&1:value^=col
        truth_vectors.append(value)
    span=BinarySpan((mask,*truth_vectors));anchors=sorted({span.reduce(col)[0] for col in columns})
    shifts=[0]
    for value in truth_vectors:shifts.extend([v^value for v in tuple(shifts)])
    candidates=sorted({min(anchor^v,mask^anchor^v) for anchor in anchors for v in shifts})
    if len(candidates)>200000:raise ValueError('finite200000 exact truth-function guard exceeded')
    new,new_columns,audit=fit_functions(g['words'],len(g['columns']),candidates,deadline=deadline)
    known=set(roots);added=[]
    for form,col in zip(new,new_columns):
        if form in known:continue
        known.add(form);roots.append(form);columns.append(col);added.append(form)
    bank,target,profile=gate_bank_for_rowspace(rows,roots);remainder,_=BinarySpan(tuple(bank)).reduce(target)
    report=dict(format='cryptoqubo.rank-aligned-root-expansion.v1',status='exact_finite_root_cosets_recognized' if audit['complete'] else 'finite_root_recognition_partial',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),rank_report_sha256=hashlib.sha256(rank_report.read_bytes()).hexdigest(),
        case_index=saved['case_index'],rank=r,root_coset_anchors=len(anchors),truth_coset_dimension=len(vectors),
        recognition=audit,root_functions=roots,root_truth_columns=columns,new_root_functions=added,new_root_count=len(added),
        all_new_inputs_existing_affine_functions_no_new_states=True,
        expanded_gate_profile=profile,expanded_gate_span_contains_form=not bool(remainder),
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope='Only rowspace+constant truth cosets intersecting the prior finite root pool;not all Boolean affine roots',
        seconds=time.monotonic()-started)
    atomic_json(output,report);print(dict(status=report['status'],proposed=len(candidates),added=len(added),profile=profile,
        gate_span_contains_form=not bool(remainder),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','geometry','library','rank-report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=100);a=p.parse_args();run(a.reference,a.geometry,a.library,a.rank_report,a.output,seconds=a.seconds)
