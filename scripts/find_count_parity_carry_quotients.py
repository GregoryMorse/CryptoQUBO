"""Search new short-range integer carry coordinates before QUBO coefficients.

For T=c+sum(w_i x_i), bit1(T), modulo existing affine GF(2)
coordinates, depends only on w_i modulo 2. In particular
Q(v+r)=Q(v)+Q(r)+B(v,r), and a Boolean-affine root r has Q(r)=0
in this quotient. Enumerate the XOR span of old teacher parities plus
one root parity; only exact quotient matches reach the small integer
range-0..3 feasibility problem. No large QUBO MILP is constructed.
"""
from pathlib import Path
import argparse,hashlib,json,random,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.find_carry_product_quotients import Quotient,bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.find_majority_carry_quotients import fingerprint


def xor_span(words):
    values={0}
    for word in words:values.update([v^word for v in values])
    return sorted(values)


def candidates(A,old,teacher,forms,seconds=120,root_terms=1):
    if root_terms not in (1,2):raise ValueError('only bounded one/two-root parity neighborhoods')
    started=time.monotonic();deadline=started+seconds
    columns=[bit_column(A[:,j])for j in range(A.shape[1])];space=Quotient(columns)
    truths=[bit_column(old[:,j])for j in range(old.shape[1])];target={};subset_truth={}
    for mask in range(1,1<<len(truths)):
        if mask.bit_count()<2:continue
        t=0
        for j,v in enumerate(truths):
            if mask>>j&1:t^=v
        q,_=space.reduce(t);target.setdefault(q,[]).append(mask);subset_truth[mask]=t
    roots={0:(0,)}
    for raw in forms:
        form=np.asarray(raw,dtype=np.int64);v=A@form
        if np.any((v!=0)&(v!=1)):raise ValueError('source root is not Boolean on parent care')
        if v[0]:form=-form;form[0]+=1;v=1-v
        parity=sum((int(x)&1)<<i for i,x in enumerate(form[1:]));roots[parity]=(bit_column(v),)
    teacher_parities=[sum((int(x)&1)<<i for i,x in enumerate(t[1:]))for t in teacher]
    seeds=xor_span(teacher_parities);out={};queries=0;complete=True
    root_items=sorted(roots.items());positions=sorted(random.Random(1193).sample(range(len(A)),min(64,len(A))))
    pair_hash=None;keys=None;finger_targets={}
    if root_terms==2:
        count=len(root_items);pair_hash=np.zeros((count,count),dtype=np.uint64)
        for i in range(count):
            if time.monotonic()>=deadline:complete=False;break
            for j in range(i+1,count):
                q,_=space.reduce(root_items[i][1][0]&root_items[j][1][0]);pair_hash[i,j]=fingerprint(q,positions)
        for residual,masks in target.items():finger_targets.setdefault(fingerprint(residual,positions),[]).append((residual,masks))
        keys=np.asarray(sorted(finger_targets),dtype=np.uint64)
    def accept(v,residual,seed,root_masks):
        if residual not in target:return
        odd=np.asarray([v>>i&1 for i in range(A.shape[1]-1)],dtype=np.int64)
        actual,_=space.reduce(bit_column(((A[:,1:]@odd)//2)&1))
        if actual!=residual:raise ValueError('count parity polarization identity failed')
        if v not in out:out[v]=dict(odd_weight_mask=v,removed_output_masks=[],seed_mask=seed,root_masks=root_masks)
        for mask in target[residual]:
            if mask not in out[v]['removed_output_masks']:out[v]['removed_output_masks'].append(mask)
    for seed in seeds:
        if not complete or time.monotonic()>=deadline:complete=False;break
        bits=np.asarray([seed>>i&1 for i in range(A.shape[1]-1)],dtype=np.int64)
        counts=A[:,1:]@bits;Qseed,_=space.reduce(bit_column((counts//2)&1));linear=bit_column(counts&1)
        cross=[]
        for parity,(truth,)in root_items:
            Qcross,_=space.reduce(linear&truth);residual=Qseed^Qcross;queries+=1
            accept(seed^parity,residual,seed,[parity]);cross.append(fingerprint(Qcross,positions))
        if root_terms==2 and len(keys):
            H=np.asarray(cross,dtype=np.uint64);seed_hash=np.uint64(fingerprint(Qseed,positions))
            for i in range(len(root_items)-1):
                if i%32==0 and time.monotonic()>=deadline:complete=False;break
                hs=pair_hash[i,i+1:]^H[i]^H[i+1:]^seed_hash
                where=np.searchsorted(keys,hs);valid=(where<len(keys))&(keys[np.minimum(where,len(keys)-1)]==hs)
                for offset in np.flatnonzero(valid):
                    j=i+1+int(offset);v=seed^root_items[i][0]^root_items[j][0]
                    odd=np.asarray([v>>a&1 for a in range(A.shape[1]-1)],dtype=np.int64)
                    actual,_=space.reduce(bit_column(((A[:,1:]@odd)//2)&1))
                    if actual in target:accept(v,actual,seed,[root_items[i][0],root_items[j][0]])
                queries+=len(hs)
    return dict(parent_rows=len(A),parent_columns=A.shape[1],seed_parity_span_size=len(seeds),root_parity_classes=len(roots),
        root_terms=root_terms,quotient_queries=queries,complete=complete,candidates=sorted(out.values(),key=lambda c:(-max(m.bit_count()for m in c['removed_output_masks']),c['odd_weight_mask'].bit_count(),c['odd_weight_mask'])),
        seconds=time.monotonic()-started)


def fit_range(A,odd_mask,seconds):
    import gurobipy as gp
    from gurobipy import GRB
    odd=np.asarray([odd_mask>>i&1 for i in range(A.shape[1]-1)],dtype=np.int64);M=A.copy();M[:,1:]*=2
    model=gp.Model();model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.TimeLimit=max(.05,seconds);model.Params.SoftMemLimit=1
    z=model.addMVar(A.shape[1],lb=-GRB.INFINITY,ub=GRB.INFINITY,vtype=GRB.INTEGER)
    residual=A[:,1:]@odd;model.addConstr(M@z>=-residual);model.addConstr(M@z<=3-residual);model.setObjective(0)
    model.optimize();result=dict(solver_status=int(model.Status),solutions=int(model.SolCount))
    if model.SolCount:
        integers=np.rint(z.X).astype(np.int64);form=integers.copy();form[1:]=2*form[1:]+odd;counts=A@form
        if np.any((counts<0)|(counts>3)):raise ValueError('integer short-range witness failed full care')
        result.update(form=list(map(int,form)),min_count=int(counts.min()),max_count=int(counts.max()))
    model.dispose();return result


def run(source,roots,output,seconds=150,root_terms=1):
    if output.exists()or not 1<=seconds<=300:raise ValueError('fresh bounded parity-coordinate probe required')
    started=time.monotonic();deadline=started+seconds;B=json.loads(roots.read_text())
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];T=f['teacher_forms'];meta=json.loads(str(f['metadata']))
    if B['source_problem_sha256']!=meta['problem_sha256']:raise ValueError('root and teacher sources differ')
    result=candidates(A,old,T,B['root_coefficients'],seconds=min(180,seconds*.8),root_terms=root_terms);result.update(format='cryptoqubo.count-parity-carry-quotient-search.v1',
        status='count_parity_candidate_search_complete'if result['complete']else'bounded_count_parity_search_unresolved',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),root_bank_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),
        range_queries=[],rewrites=[],uniform_linear_compiler_proved=False,public_modular_catalog_mutated=False,
        scope=f'XOR span of saved teacher odd-weight vectors plus at most {root_terms} saved Boolean-affine root parities;NOT all possible integer count coordinates.')
    atomic_json(output,result);space=Quotient([bit_column(A[:,j])for j in range(A.shape[1])])
    for proposal in result['candidates']:
        remaining=deadline-time.monotonic()
        if remaining<.1:break
        query=fit_range(A,proposal['odd_weight_mask'],min(2,remaining));query['odd_weight_mask']=proposal['odd_weight_mask'];result['range_queries'].append(query)
        if query.get('form'):
            values=(A@np.asarray(query['form'],dtype=np.int64))//2
            for mask in proposal['removed_output_masks']:
                removed=[i for i in range(old.shape[1])if mask>>i&1];target=np.bitwise_xor.reduce(old[:,removed],axis=1)
                rem,phase=space.reduce(bit_column(target^values))
                if rem:raise ValueError('fitted count lost target carry class')
                result['rewrites'].append(dict(removed_outputs=removed,count_form=query['form'],phase_mask=phase,
                    remaining_carry_states=old.shape[1]-len(removed)+1,all_parent_rows_identity_checked=len(A)))
        atomic_json(output,result)
    result.update(range_queries_complete=len(result['range_queries'])==len(result['candidates']),seconds_total=time.monotonic()-started)
    atomic_json(output,result);print(result['status'],'parity candidates',len(result['candidates']),'range queries',len(result['range_queries']),'rewrites',len(result['rewrites']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','roots','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=150);p.add_argument('--root-terms',type=int,choices=(1,2),default=1)
    a=p.parse_args();run(a.source,a.roots,a.output,a.seconds,a.root_terms)
