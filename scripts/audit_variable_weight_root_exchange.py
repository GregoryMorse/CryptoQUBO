"""Exact independent replay of the single free-output-weight root portfolio."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_conditional_scalar_charts import audit_trade
from scripts.verify_seeded_frontier_composition import polynomial,root_penalty_scalar


def run(source,carry,result,output):
    started=time.monotonic();saved=json.loads(result.read_text());known=json.loads(carry.read_text())
    if(saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or saved['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()):raise ValueError('source binding changed')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms']
    manual=[]
    for cell in known['cells']:
        pieces=[cell['form']]if cell['kind']=='integer_count_0_to_3'else cell['forms']
        manual.append([sum(c for c,_ in pieces),*(sum(row[i]for _,row in pieces)for i in range(A.shape[1]-1))])
    if not np.array_equal(manual,teacher)or not np.array_equal(A@teacher.T//2,old):raise ValueError('teacher truth changed')
    positive=negative=unknown=0
    for query in saved['queries']:
        kept=query['retained_input_axes'];pair=query['pair'];B=np.column_stack([A,old[:,kept]])
        phi=np.asarray([query['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
        h=np.bitwise_xor.reduce(old[:,pair],axis=1)^(A@phi%2)
        if query.get('coefficients'):
            c=query['input_form'];a=query['output_weight'];t=B@np.asarray(c,dtype=np.int64)-a*h
            if a<2 or np.any((t!=0)&(t!=1)):raise ValueError('root does not encode the complete desired graph')
            if polynomial(query['coefficients'],B.shape[1])!=root_penalty_scalar(c[0],(*c[1:],-a)):raise ValueError('adjacent-root polynomial identity differs')
            if np.any((t+a*(2*h-1)==0)|(t+a*(2*h-1)==1)):raise ValueError('wrong output is not excluded')
            positive+=1
        elif query.get('farkas'):
            F=np.column_stack([B,-h]);row=np.r_[np.zeros(B.shape[1],dtype=np.int64),1]
            matrix=np.vstack([F,-F,row]);rhs=np.r_[np.zeros(len(B),dtype=np.int64),-np.ones(len(B),dtype=np.int64),2]
            if any(i>=len(matrix)or w>0 for i,w in query['farkas']['weights']):raise ValueError('all root constraints are GE inequalities')
            audit_trade(matrix,rhs,np.asarray([],dtype=np.int64),query['farkas']);negative+=1
        else:unknown+=1
    report=dict(status='all_submitted_variable_weight_root_certificates_independently_replayed',
                result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),integer_roots=positive,
                exact_Farkas_exclusions=negative,unresolved_or_numerical_only=unknown,
                scope='One integer adjacent-root penalty with arbitrary output weight>=2 at the submitted fixed targets;NOT all QUBOs or all affine phases.',
                seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','result','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.carry,a.result,a.output)
