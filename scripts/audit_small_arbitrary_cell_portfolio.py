"""Independent phase-dimension and exact Farkas audit of small cell portfolios."""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_full_retained_fanout_bank import echelon,remainder,column
from scripts.audit_joint_retained_problems import source_case,audit
from scripts.search_all_retained_count import published_teacher_forms
from scripts.probe_conditioned_parent_quadratic_lift import verify_integer_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def rank(vectors):return len(echelon(vectors))


def run(base,source,carry,report,output):
    started=time.monotonic();saved=json.loads(report.read_text())
    if(saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or saved['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()):raise ValueError('small-cell sources changed')
    with np.load(source,allow_pickle=False)as f:a={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    known=json.loads(carry.read_text());A=a['A'];forms=published_teacher_forms(known,A.shape[1])
    if not np.array_equal(forms,a['teacher_forms'])or not np.array_equal(A@forms.T//2,a['old']):raise ValueError('literal gate truth differs')
    if meta.get('source_ancestor_sha256'):
        ancestor=base/'round1057/triangle88.npz'
        if hashlib.sha256(ancestor.read_bytes()).hexdigest()!=meta['source_ancestor_sha256']:raise ValueError('prefix ancestry changed')
        case=source_case(base);audit(ancestor,case);prefix=case['A'][:,:A.shape[1]]
        _,ix=np.unique(prefix,axis=0,return_index=True)
        if not np.array_equal(A,prefix[np.sort(ix)]):raise ValueError('projected parent care differs from literal source')
    elif not meta.get('control'):audit(source,source_case(base))
    physical=[column(A[:,j])for j in range(A.shape[1])];parent=echelon(physical);details=[];proofs=0
    for w in saved['windows']:
        pair=w['pair'];kept=[j for j in range(len(forms))if j not in pair]
        native=A if w.get('extra_retained_control')is None else np.column_stack([A,a['old'][:,kept]])
        F=np.asarray(w['input_forms'],dtype=np.int64);V=native@F.T
        if np.any((V!=0)&(V!=1))or V.shape[1]!=w['inputs']:raise ValueError('input substitution is not Boolean on literal care')
        patterns=sum(V[:,j].astype(np.int64)<<j for j in range(V.shape[1]));observed=sorted(set(map(int,patterns)));n=V.shape[1]
        if observed!=w['observed_patterns']:raise ValueError('observed input domain differs')
        root_truths={column(V[:,j])for j in range(n)};full=(1<<len(A))-1
        for j in pair:
            for c,row in known['cells'][j]['forms']:
                truth=column(A@np.asarray([c,*row],dtype=np.int64))
                if truth not in(0,full)and truth not in root_truths and(full^truth)not in root_truths:raise ValueError('input union omits a literal gate input')
        onehot=[column(patterns==p)for p in observed]
        dimension=rank(physical)+len(observed)-rank([*physical,*onehot]);basis=w['anchored_phase_basis'];phase_columns=[]
        for b in basis:
            if b&1 or b<0 or b>=1<<len(observed):raise ValueError('bad complement-normalized phase')
            code={p:b>>j&1 for j,p in enumerate(observed)};v=column([code[int(p)]for p in patterns])
            if remainder(v,parent):raise ValueError('local phase is not parent-affine')
            phase_columns.append(v)
        if(rank(phase_columns)!=len(basis)or rank([full,*phase_columns])!=dimension
                or w['parent_affine_local_phase_rank']!=dimension or w['full_phase_count_modulo_output_complement']!=1<<len(basis)):
            raise ValueError('local phase family is incomplete or redundant')
        old_target=np.bitwise_xor.reduce(a['old'][:,pair],axis=1);reps=[int(np.flatnonzero(patterns==p)[0])for p in observed]
        if any(np.any(old_target[patterns==p]!=old_target[i])for p,i in zip(observed,reps)):raise ValueError('carry target is not a local function')
        words=list(range(1<<(n+1)));pairs=list(combinations(range(n+1),2))
        X=np.asarray([[*(word>>j&1 for j in range(n+1)),*((word>>i&1)*(word>>j&1)for i,j in pairs),1]for word in words],dtype=np.int64)
        codes=[]
        for q in w['queries']:
            if q['LP_status']!=3 or not q.get('exact_exclusion'):raise ValueError('audit expects exact excluded cells;positive/numerical case needs its own replay')
            code=q['phase_code'];codes.append(code);phase=0
            for j,b in enumerate(basis):
                if code>>j&1:phase^=b
            target=old_target[reps]^np.asarray([phase>>j&1 for j in range(len(observed))],dtype=np.int64)
            good=[p+(int(t)<<n)for p,t in zip(observed,target)];wrong=[p+((1-int(t))<<n)for p,t in zip(observed,target)]
            rhs=np.zeros(len(X)+1,dtype=np.int64);rhs[wrong]=1;matrix=np.vstack([X,X[good].sum(axis=0,dtype=np.int64)])
            proof=q['exact_exclusion'];rows=proof['rows'];weights=proof['weights']
            if len(set(rows))!=len(rows)or any(not 0<=i<=len(X)for i in rows):raise ValueError('invalid Farkas support')
            if not verify_integer_farkas(matrix[rows],rhs[rows],sum(i<len(X)for i in rows),weights):raise ValueError('small-cell exclusion failed exact integer replay')
            proofs+=1
        if len(set(codes))!=len(codes):raise ValueError('duplicate phase query')
        if w['complete']and codes!=list(range(1<<len(basis))):raise ValueError('complete phase scan has gaps')
        details.append(dict(pair=pair,extra_retained_control=w.get('extra_retained_control'),inputs=n,
            complete_phase_rank=dimension,exact_exclusions=len(codes),complete=w['complete']))
    result=dict(format='cryptoqubo.independent-small-arbitrary-cell-portfolio.v1',
        status='all_submitted_small_cell_Farkas_exclusions_and_phase_dimensions_replayed',windows=details,
        exact_exclusions=proofs,all_complete=all(w['complete']for w in details),
        arbitrary_quadratic_NOT_counter_restriction=True,all_parent_affine_local_phases_verified=True,
        global_native_or_larger_cell_infeasibility_NOT_claimed=True,
        report_sha256=hashlib.sha256(report.read_bytes()).hexdigest(),public_modular_catalog_mutated=False,
        uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print({k:result[k]for k in('status','exact_exclusions','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('base','source','carry','report','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.base,a.source,a.carry,a.report,a.output)
