"""Construct a two-output count from signed old counts plus retained bit shifts.

S = constant + sum epsilon_i*S_i + sum beta_j*u_j,epsilon=-1/0/1,
beta=-4/-2/0/2/4. Only removed count forms S_i are combined;retainedu_j
are computed once. All offsets giving complete-care range0..7are tested.
This is a finite solver-free construction grammar,not all count encodings.
"""
from pathlib import Path
from itertools import product
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_all_retained_count import load_case,design,sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


def verify_counter(A,N,minor,carry,forms,mask,form):
    old=A@forms.T//2;B,retained=design(A,old,mask);S=B@form
    if np.any((S<0)|(S>7)):raise ValueError('constructed count leaves full care0..7')
    u=(S//2)&1;v=S//4;outputs=[old[:,j]for j in retained]+[u,v]
    if len(outputs)>=len(forms):raise ValueError('constructed counter does not strictly save states')
    residual=np.bitwise_xor.reduce(np.asarray(outputs,dtype=np.int64),axis=0)^carry;phase=N@residual[minor]%2
    if not np.array_equal(A@phase%2,residual):raise ValueError('constructed counter loses exact arithmetic carry')
    inputs=A.shape[1]-1;width=inputs+len(outputs);q=[0]*(width*(width+1)//2+1);terms=[]
    for at,j in enumerate(retained):terms.append((int(forms[j,0]),list(map(int,forms[j,1:])),[(at,-2)]))
    terms.append((int(form[0]),list(map(int,form[1:A.shape[1]])),[(j,int(c))for j,c in enumerate(form[A.shape[1]:])if c]+[(len(retained),-2),(len(retained)+1,-4)]))
    equations=[]
    for c,row,axes in terms:
        full=[*row,*([0]*len(outputs))]
        for axis,value in axes:full[inputs+axis]+=value
        q=[a+b for a,b in zip(q,adjacent_root_penalty(c,full))];equations.append(dict(constant=c,input_coefficients=row,output_terms=axes))
    return dict(outputs=len(outputs),new_joint_count=list(map(int,form)),retained_teacher_indices=retained,removed_mask=mask,
        physical_affine_phase=list(map(int,phase)),integer_equation_terms=equations,integer_cell=dict(coefficients=q),
        all_actual_care_ranges_and_carry_parity_verified=True,global_nonnegativity_by_integer_adjacent_root_identities=True,both_new_states_counted=True)


def run(source,problem,carry,technology,seed_report,output,*,removed_mask=88,seconds=60):
    started=time.monotonic();data,A,N,minor,forms,old,carry_bits=load_case(source,problem,carry,technology,seed_report)
    B,retained=design(A,old,removed_mask);removed=[j for j in range(len(forms))if removed_mask>>j&1]
    if not 3<=len(removed)<=4 or len(retained)>5:raise ValueError('bounded3/4state signed-count window required')
    beta=np.asarray(list(product((-4,-2,0,2,4),repeat=len(retained))),dtype=np.int16)
    shifts=old[:,retained].astype(np.int16)@beta.T;teacher_counts=A@forms[removed].T
    result=dict(format='cryptoqubo.retained-signed-count-grammar.v1',status='signed_count_grammar_unresolved_NOT_infeasibility',
        source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),technology_bank_sha256=sha(technology),
        retained_teacher=data['retained_teacher'],retained_teacher_forms_sha256=data['retained_teacher_forms_sha256'],removed_mask=removed_mask,
        base_patterns=0,count_candidates_range_tested=0,count_candidates_with_range_at_most7=0,offset_candidates_checked=0,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    target=np.bitwise_xor.reduce(old[:,removed],axis=1);gain=None;complete=True
    for signs in product((-1,0,1),repeat=len(removed)):
        if time.monotonic()-started>=seconds:complete=False;break
        base=teacher_counts@np.asarray(signs,dtype=np.int16);raw=shifts+base.astype(np.int16)[:,None];lo=raw.min(axis=0);hi=raw.max(axis=0)
        eligible=np.flatnonzero(hi-lo<=7);result['base_patterns']+=1;result['count_candidates_range_tested']+=len(beta);result['count_candidates_with_range_at_most7']+=len(eligible)
        for off in range(8):
            selected=eligible[off<=7-hi[eligible]+lo[eligible]]
            for start in range(0,len(selected),128):
                ids=selected[start:start+128];constant=-lo[ids].astype(np.int64)+off;S=raw[:,ids].astype(np.int64)+constant
                h=((S//2)&1)^((S//4)&1);residual=h^target[:,None];phase=N@residual[minor]%2
                valid=np.all(A@phase%2==residual,axis=0);result['offset_candidates_checked']+=len(ids)
                if np.any(valid):
                    at=int(np.flatnonzero(valid)[0]);index=int(ids[at]);form=np.r_[np.asarray(signs,dtype=np.int64)@forms[removed],beta[index].astype(np.int64)];form[0]+=int(constant[at])
                    gain=verify_counter(A,N,minor,carry_bits,forms,removed_mask,form)
                    gain.update(signed_removed_counts=list(signs),retained_bit_shift_coefficients=list(map(int,beta[index])),count_offset=int(constant[at]));break
            if gain is not None:break
        if gain is not None:break
    if gain is not None:result.update(status='verified_constructed_retained_counter_REQUIRES_native_composition',**gain)
    elif complete:result['status']='complete_signed_count_plus_retained_shift_grammar_no_gain'
    result.update(complete_generated_grammar=complete and gain is None,seconds=time.monotonic()-started);atomic_json(output,result)
    print({k:result.get(k)for k in('status','count_candidates_range_tested','offset_candidates_checked','outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry','technology','seed-report','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--removed-mask',type=int,default=88);p.add_argument('--seconds',type=float,default=60)
    a=p.parse_args();run(a.source,a.problem,a.carry,a.technology,a.seed_report,a.output,removed_mask=a.removed_mask,seconds=a.seconds)
