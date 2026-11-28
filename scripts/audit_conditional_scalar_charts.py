"""Independently replay actual-care graph certificates and exact LP trades.

Rebuild monomial columns directly,not with the searcher's feature routine.
No numerical infeasibility or conditional positivity flag is accepted as a
global certificate. This audit does not replace the native composition gate.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def audit_trade(matrix,rhs,good,proof):
    equality=matrix[good].sum(axis=0,dtype=np.int64);nr=len(matrix)
    weights=proof['weights'];indices=[i for i,_ in weights]
    if len(set(indices))!=len(indices)or any(type(i)is not int or not 0<=i<=nr or type(w)is not int or not w or(i<nr and w>0)for i,w in weights):raise ValueError('invalid exact GE/equality dual signs or indices')
    total=[0]*matrix.shape[1];bound=0
    for i,w in weights:
        row=matrix[i]if i<nr else equality
        for j,v in enumerate(row):total[j]+=w*int(v)
        if i<nr:bound+=w*int(rhs[i])
    if any(total)or bound>=0 or bound!=proof['exact_right_hand_sum']:raise ValueError('exact dual does not annihilate every monomial with negative RHS')
    return True


def run(source,carry,result,output,roots=None):
    started=time.monotonic();saved=json.loads(result.read_text());known=json.loads(carry.read_text())
    if(saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or saved['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()):raise ValueError('audit source or teacher changed')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms'];meta=json.loads(str(f['metadata']))
    manual=[]
    for cell in known['cells']:
        pieces=[cell['form']]if cell['kind']=='integer_count_0_to_3'else cell['forms']
        manual.append([sum(c for c,_ in pieces),*(sum(row[j]for _,row in pieces)for j in range(A.shape[1]-1))])
    if not np.array_equal(teacher,manual)or not np.array_equal(A@teacher.T//2,old):raise ValueError('literal teacher truth differs')
    D=None
    if roots:
        bank=json.loads(roots.read_text())
        if(saved['root_bank_sha256']!=hashlib.sha256(roots.read_bytes()).hexdigest()
                or bank['source_problem_sha256']!=meta['problem_sha256']):raise ValueError('dictionary binding differs')
        forms=[np.r_[1,np.zeros(A.shape[1]-1,dtype=np.int64)]]
        for row in bank['root_coefficients']:
            values=A@np.asarray(row,dtype=np.int64)
            if np.any((values!=0)&(values!=1)):raise ValueError('dictionary root is not Boolean')
            if np.any(values!=values[0]):forms.append(np.asarray(row,dtype=np.int64))
        D=np.asarray(forms).T
    positive=negative=numeric=0
    for entry in saved['queries']:
        pair=entry['pair'];phase=np.asarray([entry['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
        target=np.bitwise_xor.reduce(old[:,pair],axis=1)^(A@phase%2)
        if D is not None:inputs=A@D[:,entry['dictionary_indices']]
        else:
            kept=entry['retained_input_axes'];inputs=np.column_stack([A[:,1:],old[:,kept]])if kept else A[:,1:]
        n=inputs.shape[1];words=inputs@np.asarray([1<<j for j in range(n)],dtype=np.int64)
        if entry.get('full_primitive_cube_nonnegative'):
            domain=np.arange(1<<(n+1),dtype=np.int64);good=words+(target<<n);bad=words+((1-target)<<n)
        else:
            domain=np.repeat(words,2)+np.tile([0,1<<n],len(words));good=2*np.arange(len(words))+target;bad=2*np.arange(len(words))+1-target
        bits=((domain[:,None]>>np.arange(n+1))&1).astype(np.int64)
        matrix=np.column_stack([bits,*(bits[:,i]*bits[:,j]for i,j in combinations(range(n+1),2)),np.ones(len(bits),dtype=np.int64)])
        rhs=np.zeros(len(matrix),dtype=np.int64);rhs[bad]=1
        if entry.get('coefficients'):
            q=entry['coefficients']
            if any(type(v)is not int for v in q)or sum(map(abs,q))>=1<<60:raise ValueError('unsafe or noninteger coefficient vector')
            energy=matrix@np.asarray(q,dtype=np.int64)
            if np.any(energy<0)or np.any(energy[good])or np.any(energy[bad]<1):raise ValueError('integer graph failed exact independent monomial replay')
            lower=sum(min(0,v)for v in q)
            if lower!=entry['global_Boolean_energy_lower_bound']or 1-lower!=entry['sufficient_gap_one_parent_multiplier']:raise ValueError('coefficientwise global lower bound differs')
            positive+=1
        elif entry.get('farkas'):
            audit_trade(matrix,rhs,good,entry['farkas']);negative+=1
        else:numeric+=1
    report=dict(status='all_submitted_exact_conditional_graphs_and_trades_replayed',
                source_problem_sha256=saved['source_problem_sha256'],result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),
                exact_integer_graphs=positive,exact_Farkas_exclusions=negative,unresolved_or_numerical_only=numeric,
                complete_native_leaf_proof_NOT_claimed=True,seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','result','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--roots',type=Path);a=p.parse_args();run(a.source,a.carry,a.result,a.output,a.roots)
