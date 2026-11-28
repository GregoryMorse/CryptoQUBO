"""Independent complete window census and integer dual-certificate replay.

The scope is the literal saved feature bank, not every possible affine chart.
No numerical solver or producer feature-expansion helper is used here.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_conditional_scalar_charts import audit_trade
from scripts.polish_streaming_fixed_leaf import atomic_json


def monomials(width):
    bits=((np.arange(1<<width,dtype=np.int64)[:,None]>>np.arange(width))&1)
    return np.column_stack([bits,*(bits[:,i]*bits[:,j]for i,j in combinations(range(width),2)),np.ones(len(bits),dtype=np.int64)])


def run(source,carry,partial,roots,result,output):
    started=time.monotonic();saved=json.loads(result.read_text());known=json.loads(carry.read_text());prior=json.loads(partial.read_text());bank=json.loads(roots.read_text())
    for name,path in(('source_problem_sha256',source),('carry_sha256',carry),('partial_root_report_sha256',partial),('root_bank_sha256',roots)):
        if saved[name]!=hashlib.sha256(path.read_bytes()).hexdigest():raise ValueError('window source binding differs')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms'];meta=json.loads(str(f['metadata']))
    literal=[]
    for cell in known['cells']:
        pieces=[cell['form']]if cell['kind']=='integer_count_0_to_3'else cell['forms']
        literal.append([sum(c for c,_ in pieces),*(sum(row[i]for _,row in pieces)for i in range(A.shape[1]-1))])
    if not np.array_equal(literal,teacher)or not np.array_equal(A@teacher.T//2,old)or bank['source_problem_sha256']!=meta['problem_sha256']:
        raise ValueError('literal teacher or coordinate bank differs')
    case=prior['queries'][0]
    for key in('pair','phase_mask','retained_input_axes'):
        if saved[key]!=case[key]:raise ValueError('phase or retained coordinates changed')
    if saved['target_care_row']!=case['obstruction_row']:raise ValueError('wrong obstruction row')
    phi=np.asarray([saved['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
    h=(old[:,saved['pair'][0]]^old[:,saved['pair'][1]])^(A@phi%2)
    native=np.column_stack([A[:,1:],old[:,saved['retained_input_axes']],h]);wrong=native.copy();wrong[:,-1]^=1
    D=np.column_stack([np.ones(len(native),dtype=np.int64),native]);W=np.column_stack([np.ones(len(native),dtype=np.int64),wrong])
    forms=np.asarray([f['form']for f in saved['feature_bank']],dtype=np.int64)
    if forms.shape[1]!=D.shape[1]:raise ValueError('feature dimension mismatch')
    good=D@forms.T;bad=W@forms.T;target=saved['target_care_row'];arity=saved['arity']
    if np.any((good!=0)&(good!=1))or np.any((bad[target]!=0)&(bad[target]!=1)):raise ValueError('local Boolean pattern undefined')
    signatures={(tuple(good[:,i]),tuple(bad[:,i]))for i in range(len(forms))}
    if len(signatures)!=len(forms):raise ValueError('redundant literal feature functions')
    queries={tuple(v['axes']):v for v in saved['queries']}
    if len(queries)!=len(saved['queries']):raise ValueError('repeated queried window')
    cube=monomials(arity);weights=np.asarray([1<<i for i in range(arity)],dtype=np.int64)
    information=density=queried=exact=positive=unresolved=0
    complete=saved['status']=='all_selected_feature_windows_complete_NOT_other_charts_or_larger_cells'
    total=0
    for axes in combinations(range(len(forms)),arity):
        total+=1
        if total>saved['windows_checked']:break
        observed=tuple(map(int,np.unique(good[:,axes]@weights)));word=int(bad[target,list(axes)]@weights)
        if word in observed:information+=1;continue
        if len(observed)>(1<<arity)-(1<<(arity-2)):density+=1;continue
        entry=queries.get(axes)
        if entry is None:raise ValueError('eligible window missing from census')
        queried+=1
        if observed!=tuple(entry['observed_good_patterns'])or word!=entry['wrong_pattern']:raise ValueError('local good/wrong patterns differ')
        rhs=np.zeros(len(cube),dtype=np.int64);rhs[word]=1
        if entry.get('farkas'):
            audit_trade(cube,rhs,np.asarray(observed,dtype=np.int64),entry['farkas']);exact+=1
        elif entry.get('coefficients'):
            q=entry['coefficients']
            if len(q)!=cube.shape[1]or any(type(v)is not int for v in q)or sum(map(abs,q))>=1<<60:raise ValueError('exact bounded primitive coefficients required')
            energy=cube@np.asarray(q,dtype=np.int64)
            if np.any(energy<0)or np.any(energy[list(observed)])or energy[word]<1:raise ValueError('invalid partial primitive')
            positive+=1
        else:unresolved+=1
    if(queried!=len(queries)or information!=saved['information_blocked']or density!=saved['quadratic_support_density_blocked']
            or(complete and saved['windows_checked']!=sum(1 for _ in combinations(range(len(forms)),arity)))):
        raise ValueError('complete window accounting differs')
    report=dict(status='literal_window_census_and_exact_certificates_independently_replayed',result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),
                feature_count=len(forms),arity=arity,windows_checked=saved['windows_checked'],information_blocked=information,density_blocked=density,
                exact_Farkas_obstructions=exact,integer_primitives=positive,numerical_or_unresolved=unresolved,
                all_literal_windows_complete=complete,NOT_all_affine_features_or_arbitrary_QUBOs=True,seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','partial','roots','result','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.carry,a.partial,a.roots,a.result,a.output)
