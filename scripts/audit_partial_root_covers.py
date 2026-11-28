"""Independent partial-root cover and arbitrary-root-count obstruction audit."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_conditional_scalar_charts import audit_trade
from scripts.verify_seeded_frontier_composition import root_penalty_scalar,polynomial,add
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,carry,result,output):
    started=time.monotonic();saved=json.loads(result.read_text());known=json.loads(carry.read_text())
    if(saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or saved['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()):raise ValueError('source or teacher changed')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms']
    forms=[]
    for cell in known['cells']:
        pieces=[cell['form']]if cell['kind']=='integer_count_0_to_3'else cell['forms']
        forms.append([sum(c for c,_ in pieces),*(sum(row[i]for _,row in pieces)for i in range(A.shape[1]-1))])
    if not np.array_equal(forms,teacher)or not np.array_equal(A@teacher.T//2,old):raise ValueError('literal truth differs')
    positive=negative=unresolved=0;cases=[]
    for record in saved['queries']:
        kept=record['retained_input_axes'];B=np.column_stack([A,old[:,kept]])
        phi=np.asarray([record['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
        h=np.bitwise_xor.reduce(old[:,record['pair']],axis=1)^(A@phi%2);D=(1-2*h[:,None])*B
        coverage=np.zeros(len(B),dtype=np.int64);total={}
        for form in record['roots']:
            if len(form)!=B.shape[1]or any(type(v)is not int for v in form):raise ValueError('exact aligned partial root required')
            image=D@np.asarray(form,dtype=np.int64)
            if np.any((image!=0)&(image!=1)):raise ValueError('partial root is not Boolean/signed-aligned on every care row')
            coverage+=image
            for mask,v in root_penalty_scalar(form[0],(*form[1:],1)).items():add(total,mask,v)
        if int(np.sum(coverage==0))!=record['remaining_uncovered']:raise ValueError('partial root coverage count differs')
        case=dict(phase_mask=record['phase_mask'],partial_roots=len(record['roots']),covered_rows=int(np.sum(coverage>0)))
        if record.get('coefficients'):
            if np.any(coverage<1)or polynomial(record['coefficients'],B.shape[1])!=total:raise ValueError('full root-cover scalar polynomial identity or coverage failed')
            positive+=1;case['global_cell_by_integer_root_sum']=True
        elif record.get('farkas'):
            row=record['obstruction_row'];F=np.vstack([D,-D,D[row]]);rhs=np.r_[np.zeros(len(B),dtype=np.int64),-np.ones(len(B),dtype=np.int64),1]
            proof=record['farkas']
            if any(i>=len(F)or w>0 for i,w in proof['weights']):raise ValueError('all root-cover constraints are GE inequalities')
            audit_trade(F,rhs,np.asarray([],dtype=np.int64),proof);negative+=1
            case.update(exact_any_root_count_obstruction=True,obstruction_care_row=row)
        else:unresolved+=1
        cases.append(case)
    report=dict(status='all_partial_root_cover_certificates_independently_replayed',result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),
                globally_nonnegative_cells=positive,exact_unit_output_root_cover_obstructions=negative,unresolved=unresolved,cases=cases,
                scope='Only sums of integer-affine adjacent-root penalties with unit output coefficient on the specified fixed charts;NOT arbitrary QUBOs or other charts.',
                seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','result','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.carry,a.result,a.output)
