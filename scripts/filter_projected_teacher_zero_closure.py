"""Exact single-wrong-row rejection of a proposed collective zero teacher.

Finite-field row coordinates only propose a dependency. Every rejection is
an independently replayed INTEGER equality between actual quadratic feature
rows. No modular-rank deficiency,timeout,or absence of a witness is feasible.
The filter targets a necessary condition for the actual QUBO,not Sidonness.
"""
from pathlib import Path
from itertools import combinations,islice
import argparse,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.quadratic_teacher_rank_screen import modular_rank_certificate,PRIME
from scripts.synthesize_projected_rank_carry_cells import care_geometry


def inverse_mod(matrix,prime=PRIME):
    raw=np.asarray(matrix,dtype=np.int64)
    if raw.ndim!=2 or raw.shape[0]!=raw.shape[1]or not 0<len(raw)<=1024 or prime!=PRIME:
        raise ValueError('bounded square matrix over the fixed prime required')
    n=len(raw);A=np.concatenate((raw%prime,np.eye(n,dtype=np.int64)),axis=1)
    for col in range(n):
        hits=np.flatnonzero(A[col:,col])
        if not len(hits):raise ValueError('selected modular minor is singular')
        i=col+int(hits[0]);A[[col,i]]=A[[i,col]];A[col]=A[col]*pow(int(A[col,col]),-1,prime)%prime
        factors=A[:,col].copy();factors[col]=0;A=(A-factors[:,None]*A[col])%prime
    answer=A[:,n:]
    if np.any((raw@answer-np.eye(n,dtype=np.int64))%prime):raise ValueError('modular inverse failed exact replay')
    return answer


def feature_word(word,width):
    bits=[word>>i&1 for i in range(width)]
    return [*bits,*(bits[i]*bits[j]for i,j in combinations(range(width),2)),1]


def replay(source,index,certificate):
    _,teacher,target=care_geometry(source,index);inputs=source['inputs'];width=inputs+source['outputs']
    bad=certificate['wrong_word'];D=certificate['positive_wrong_weight'];terms=certificate['zero_word_weights']
    if (type(D)is not int or D<=0 or D.bit_length()>512 or type(bad)is not int or not 0<=bad<1<<width
            or bad&((1<<inputs)-1)not in target
            or (bad>>inputs).bit_count()%2==target[bad&((1<<inputs)-1)]
            or len({w for w,_ in terms})!=len(terms)
            or any(type(a)is not int or abs(a).bit_length()>512 or w not in teacher for w,a in terms)):
        raise ValueError('actual teacher zeros and a strictly wrong output word required')
    total=[-D*v for v in feature_word(bad,width)]
    for word,weight in terms:
        for j,value in enumerate(feature_word(word,width)):
            if value:total[j]+=weight
    if any(total):raise ValueError('integer quadratic row cancellation failed')
    return dict(status='exact_fixed_teacher_wrong_word_forced_zero',positive_integer_gap=D,
        all_quadratic_moments_cancel_exactly=True,only_actual_teacher_zeros_used=True,
        general_leaf_or_other_teacher_infeasibility_NOT_claimed=True)


def exact_relation(independent,pivots,target_row,zero_words,wrong_word):
    import sympy as sp
    from sympy import ZZ
    from sympy.polys.matrices import DomainMatrix
    M=DomainMatrix.from_Matrix(sp.Matrix(independent[:,pivots].T.tolist())).convert_to(ZZ)
    rhs=DomainMatrix.from_Matrix(sp.Matrix(target_row[list(pivots)].tolist())).convert_to(ZZ)
    numerator,denominator=M.solve_den(rhs);a=[int(v)for v in numerator.to_Matrix()];D=int(denominator)
    if D<0:D=-D;a=[-v for v in a]
    common=math.gcd(D,*a);D//=common;a=[v//common for v in a]
    if max([D.bit_length(),*(abs(v).bit_length()for v in a)])>512:
        raise ValueError('finite exact dependency-height guard reached')
    total=[-D*int(v)for v in target_row]
    for coefficient,row in zip(a,independent):
        if coefficient:
            for j,v in enumerate(row):
                if v:total[j]+=coefficient
    if any(total):return None
    return dict(wrong_word=wrong_word,positive_wrong_weight=D,
        zero_word_weights=[(int(w),v)for w,v in zip(zero_words,a)if v])


def run(source,index,output,*,seconds=30,maximum_wrong_words=None):
    if not 1<=seconds<=60:raise ValueError('finite exact zero-closure budget required')
    if maximum_wrong_words is not None and(type(maximum_wrong_words)is not int or not 1<=maximum_wrong_words<=262144):
        raise ValueError('bounded positive wrong-word probe limit required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text())
    _,teacher,target=care_geometry(data,index);width=data['inputs']+data['outputs'];zero_words=sorted(teacher)
    known_positive=False
    if data.get('identity_positive_control'):
        from scripts.compile_conditional_promoted_carry import audit_affine_root_care
        audit_affine_root_care(tuple(data['known_integer_coefficients']),data['inputs'],data['outputs'],
            data['known_nonnegative_root_sum'],tuple(target.items()))
        known_positive=True
    _,Z=features(zero_words,width);Z=Z.astype(np.int64);minor=modular_rank_certificate(Z)
    rows=minor['row_indices'];pivots=tuple(minor['column_indices']);independent=Z[rows];inverse=inverse_mod(independent[:,pivots])
    report=dict(format='cryptoqubo.exact-projected-teacher-zero-closure.v1',status='zero_closure_inconclusive_NOT_feasible',
        complete=False,
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_index=index,source_format=data['format'],
        teacher_rows=len(Z),feature_columns=Z.shape[1],modular_rank=minor['rank'],wrong_words_tested=0,
        modular_candidates=0,exact_candidates_tested=0,finite_field_membership_NOT_used_as_a_proof=True,
        maximum_wrong_word_probe=maximum_wrong_words,all_wrong_words_checked=False,
        known_positive_control_gate_certificate_freshly_checked=known_positive,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save();wrong=(w+(code<<data['inputs'])for w in data['input_words']for code in range(1<<data['outputs'])
        if code.bit_count()%2!=target[w])
    if maximum_wrong_words is not None:wrong=islice(wrong,maximum_wrong_words)
    done=False
    while True:
        if time.monotonic()>=deadline:report['status']='zero_closure_deadline_NOT_infeasibility';break
        words=list(islice(wrong,128))
        if not words:
            report['all_wrong_words_checked']=maximum_wrong_words is None or maximum_wrong_words>=len(target)*(1<<(data['outputs']-1))
            break
        _,F=features(words,width);F=F.astype(np.int64)
        coordinates=(F[:,pivots]@inverse)%PRIME;remainder=(coordinates@independent-F)%PRIME
        report['wrong_words_tested']+=len(words)
        for j in np.flatnonzero(~np.any(remainder,axis=1)):
            report['modular_candidates']+=1
            if time.monotonic()>=deadline:report['status']='zero_closure_deadline_NOT_infeasibility';done=True;break
            certificate=exact_relation(independent,pivots,F[j],tuple(zero_words[i]for i in rows),int(words[j]))
            report['exact_candidates_tested']+=1
            if certificate is not None:
                if known_positive:raise ValueError('exact negative contradicts freshly verified positive gate certificate')
                checked=replay(data,index,certificate)
                report.update(status='exact_fixed_collective_teacher_zero_closure_infeasible',
                    certificate=certificate,independent_replay=checked);done=True;break
            if report['exact_candidates_tested']>=4:
                report['status']='finite_modular_proposals_unresolved_NOT_infeasibility';done=True;break
        if done:break
    report['complete']=True
    save();print({k:report[k]for k in('status','modular_rank','wrong_words_tested','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument('--case-index',type=int);group.add_argument('--case-indices')
    p.add_argument('--output',type=Path);p.add_argument('--output-directory',type=Path)
    p.add_argument('--seconds',type=float,default=30);p.add_argument('--maximum-wrong-words',type=int);a=p.parse_args()
    if a.case_indices is not None:
        indices=tuple(map(int,a.case_indices.split(',')))
        if a.output_directory is None or len(indices)>16 or len(set(indices))!=len(indices):
            p.error('bounded distinct batch indices and output directory required')
        for i in indices:
            destination=a.output_directory/f'case{i}.json'
            if destination.exists():raise ValueError('refusing to overwrite a previous case;use a fresh campaign directory')
            run(a.source,i,destination,seconds=a.seconds,maximum_wrong_words=a.maximum_wrong_words)
    elif a.output is not None:run(a.source,a.case_index,a.output,seconds=a.seconds,maximum_wrong_words=a.maximum_wrong_words)
    else:p.error('single-case output required')
