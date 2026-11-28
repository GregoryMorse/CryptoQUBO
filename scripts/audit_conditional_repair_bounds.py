"""Independent scalar witness and fixed component-gauge dual audit.

Only exact arithmetic is used for certificate acceptance. The component
space is bound to the source root penalties;no inference about the full
zero ideal or arbitrary QUBO reoptimization is licensed.
"""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_seeded_frontier_composition import polynomial,root_penalty_scalar
from scripts.audit_conditional_scalar_charts import audit_trade
from scripts.polish_streaming_fixed_leaf import atomic_json


def value(poly,word):return sum(v for mask,v in poly.items()if mask&word==mask)


def run(source,carry,candidates,reference,parent_carry,proof,ratio,gauge,output):
    started=time.monotonic();rat=json.loads(ratio.read_text());saved=json.loads(gauge.read_text());built=json.loads(proof.read_text())
    prior=json.loads(candidates.read_text());known=json.loads(carry.read_text());ref=json.loads(reference.read_text());parent=json.loads(parent_carry.read_text())
    for key,path in(('source_problem_sha256',source),('carry_sha256',carry),('candidate_portfolio_sha256',candidates),('reference_sha256',reference),('parent_carry_sha256',parent_carry),('ratio_sha256',ratio)):
        if saved[key]!=hashlib.sha256(path.read_bytes()).hexdigest():raise ValueError('repair audit source binding changed')
    if rat['proof_sha256']!=hashlib.sha256(proof.read_bytes()).hexdigest():raise ValueError('scalar ratio belongs to another proved native formula')
    n=rat['core_variables'];Q=rat['conditional_coefficients'];P=rat['parent_coefficients'];lam=rat['known_sufficient_multiplier']
    masks=[*(1<<i for i in range(n)),*((1<<i)|(1<<j)for i,j in combinations(range(n),2)),0]
    total={m:v for m,v in zip(masks,[lam*a+b for a,b in zip(P,Q)])if v}
    if total!=polynomial(built['shared_leaf']['coefficients'],built['shared_leaf']['variables']):raise ValueError('ratio polynomials differ from actual composed native polynomial')
    witness=rat['exact_lower_bound_witness'];w=witness['word'];pp=polynomial(P,n);qq=polynomial(Q,n);p=value(pp,w);q=value(qq,w)
    lower=max(1,(p-q)//p)if p>0 else None
    if(p,q)!=(witness['parent_energy'],witness['conditional_energy'])or lower!=rat['multiplier_necessary_lower_bound']:raise ValueError('scalar lower-bound witness fails integer energy replay')
    best=min((max(abs(a*t+b)for a,b in zip(P,Q)),t)for t in range(lower,max(lam,max(map(abs,Q))+1)+1))
    if best[0]!=rat['scalar_repair_maxQ_necessary_lower_bound']:raise ValueError('scalar coefficient envelope differs')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms']
    manual=[]
    for cell in known['cells']:
        parts=[cell['form']]if cell['kind']=='integer_count_0_to_3'else cell['forms']
        manual.append([sum(c for c,_ in parts),*(sum(row[i]for _,row in parts)for i in range(A.shape[1]-1))])
    if not np.array_equal(teacher,manual)or not np.array_equal(A@teacher.T//2,old):raise ValueError('literal teacher differs')
    results=[]
    for case in saved['queries']:
        source_query=[r for r in prior['queries']if r.get('coefficients')and r['phase_mask']==case['phase_mask']and r['pair']==case['pair']]
        if len(source_query)!=1 or source_query[0]['coefficients']!=case['source_conditional_coefficients']:raise ValueError('gauge conditional graph changed')
        source_query=source_query[0];kept=source_query['retained_input_axes'];conditional=case['source_conditional_coefficients'];components=[]
        poly=polynomial(ref['core_coefficients'],ref['case']['width']);components.append([poly.get(m,0)for m in masks])
        for j,cell in enumerate(parent['cells']):
            parts=cell['forms'];c=sum(a for a,_ in parts);count=len(parts[0][1]);row=[sum(v[i]for _,v in parts)for i in range(count)]+[0]*(n-count);row[26+j]-=2
            poly=root_penalty_scalar(c,row);components.append([poly.get(m,0)for m in masks])
        for j,index in enumerate(kept):
            row=[*map(int,teacher[index,1:]),*([0]*(len(kept)+1))];row[A.shape[1]-1+j]-=2
            poly=root_penalty_scalar(int(teacher[index,0]),row);components.append([poly.get(m,0)for m in masks])
        if components!=case['component_coefficients']or list(map(sum,zip(*components)))!=P:raise ValueError('gauge does not use the actual source-bound13parent components')
        C=np.asarray(components,dtype=np.int64);k=len(C);d=len(conditional)
        F=np.vstack([np.column_stack([-C.T,np.ones(d,dtype=np.int64)]),np.column_stack([C.T,np.ones(d,dtype=np.int64)]),np.r_[np.zeros(k,dtype=np.int64),1]])
        rhs=np.r_[conditional,-np.asarray(conditional,dtype=np.int64),0]
        phase=np.asarray([case['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
        target=np.bitwise_xor.reduce(old[:,case['pair']],axis=1)^(A@phase%2)
        zeros={sum(int(v)<<i for i,v in enumerate((*a,*o,int(h))))for a,o,h in zip(A[:,1:],old[:,kept],target)}
        polys=[polynomial(c,n)for c in components];qpoly=polynomial(conditional,n)
        if any(value(p,w)for p in polys for w in zeros):raise ValueError('component gauge changes a complete source zero')
        for cut in case['exact_neighbor_cuts']:
            word=cut['word'];source_zero=cut['source_zero']
            if source_zero not in zeros or word!=(source_zero^sum(1<<i for i in cut['flipped_axes'])):raise ValueError('neighbor witness is not attached to actual good zero')
            energies=[value(p,word)for p in polys];need=1-value(qpoly,word)
            if energies!=cut['component_energies']or sum(energies)<=0 or need!=cut['required_energy']:raise ValueError('neighbor gauge cut failed scalar replay')
            F=np.vstack([F,np.asarray(energies+[0],dtype=np.int64)]);rhs=np.r_[rhs,need]
        cap=case['coefficient_cap'];F=np.vstack([F,np.r_[np.zeros(k,dtype=np.int64),-1]]);rhs=np.r_[rhs,-cap]
        proof_data=case.get('farkas')
        if proof_data:
            if any(i>=len(F)or w>0 for i,w in proof_data['weights']):raise ValueError('all repair constraints are GE')
            audit_trade(F,rhs,np.asarray([],dtype=np.int64),proof_data)
            weights=dict(proof_data['weights']);scale=-weights.get(len(F)-1,0)
            if scale<=0:raise ValueError('cap dual must use the cap inequality')
            bound=Fraction(-sum(w*int(rhs[i])for i,w in weights.items()if i<len(F)-1),scale)
            results.append(dict(phase_mask=case['phase_mask'],cap=cap,exact_norm_lower_bound=[bound.numerator,bound.denominator],exact_Farkas_exclusion=True,neighbor_cuts=len(case['exact_neighbor_cuts'])))
        else:results.append(dict(phase_mask=case['phase_mask'],exact_Farkas_exclusion=False))
    report=dict(status='conditional_scalar_and_component_repair_bounds_independently_verified',
                ratio_sha256=hashlib.sha256(ratio.read_bytes()).hexdigest(),gauge_sha256=hashlib.sha256(gauge.read_bytes()).hexdigest(),
                scalar_multiplier_lower_bound=lower,scalar_repair_maxQ_lower_bound=best[0],component_gauge_results=results,
                scope='Fixed conditional formulas and13source-bound component directions only;NOT the full zero lattice or arbitrary reoptimization.',seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','candidates','reference','parent-carry','proof','ratio','gauge','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.carry,a.candidates,a.reference,a.parent_carry,a.proof,a.ratio,a.gauge,a.output)
