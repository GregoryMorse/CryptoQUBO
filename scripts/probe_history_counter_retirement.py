"""LP-first joint parent-gate/current-carry retirement on exact teacher care.

One coupled count has bit1=retired parent output and bit2=removed carry
parity,up to explicitly recorded affine phases. All retained current cells
must be independent of the retired coordinate: the new cell remains a DAG.
Integer positives still need fresh native parent/COPY/decoder verification.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_all_retained_count import published_teacher_forms
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.export_joint_retained_count import exact_minor


def recover_strip_proof(B,labels,ray):
    from scripts.probe_conditioned_parent_quadratic_lift import verify_integer_farkas,reconstruct_circuit_farkas
    F=np.vstack([B,-B]);rhs=np.r_[labels,-labels-1];support=np.flatnonzero(abs(ray)>1e-9)
    if not 1<=len(support)<=225:return None
    values=ray[support];small=F[support];right=rhs[support];norm=max(abs(values));proof=None
    for scale in(*range(1,65),256,1024,65536):
        weights=tuple(map(int,np.rint(values/norm*scale)))
        if verify_integer_farkas(small,right,len(small),weights):proof=dict(weights=[[i,w]for i,w in enumerate(weights)if w]);break
    if proof is None:proof=reconstruct_circuit_farkas(small,right,len(small),values)
    if proof is None:return None
    rows=[int(support[i])for i,_ in proof['weights']];weights=[int(w)for _,w in proof['weights']]
    if not verify_integer_farkas(F[rows],rhs[rows],len(rows),weights):raise ValueError('retirement strip proof failed exact integer replay')
    return dict(rows=rows,weights=weights,exact_GE_integer_Farkas_verified=True)


def verify_point(R,c,u,H):
    S=R@np.asarray(c,dtype=np.int64);labels=2*u+4*H
    return bool(np.all((S>=labels)&(S<=labels+1)))


def run(source,parent,output,*,seconds=90,maximum_removed=4):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    if not 5<=seconds<=120 or not 2<=maximum_removed<=4:raise ValueError('bounded history retirement probe required')
    if output.exists():raise ValueError('fresh immutable parent-history probe required')
    with np.load(source,allow_pickle=False)as f:a={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    A=a['A'];forms=a['teacher_forms'];old=a['old'];parent_record=json.loads(parent.read_text())
    if meta.get('retained_teacher')!='published_exact_count_outputs':raise ValueError('literal published carry teacher required')
    if hashlib.sha256(json.dumps(forms.tolist(),separators=(',',':')).encode()).hexdigest()!=meta['retained_teacher_forms_sha256']:
        raise ValueError('published teacher form digest changed')
    parent_forms=published_teacher_forms(parent_record,len(parent_record['cells'][0]['forms'][0][1])+1)
    base=parent_forms.shape[1]-1;parent_axes=list(range(base,base+len(parent_forms)))
    if not np.array_equal((A[:,:base+1]@parent_forms.T)//2,A[:,[j+1 for j in parent_axes]]):
        raise ValueError('retired parent gates do not exactly replay on the actual current care')
    result=dict(format='cryptoqubo.parent-history-coupled-counter-probe.v1',
        status='history_counter_portfolio_unfinished_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_metadata=meta,
        parent_carry_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),
        parent_gate_truths_independently_replayed=True,no_retained_current_cell_depends_on_retired_parent=True,
        queries=[],public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True,exist_ok=True);gain=None;last_save=time.monotonic();complete=True
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for removed_count in range(2,maximum_removed+1):
            for axis in reversed(parent_axes):
                dependencies={int(j)for j in np.flatnonzero(forms[:,axis+1])}
                for removed in combinations(range(len(forms)),removed_count):
                    if not dependencies.issubset(removed):continue
                    if time.monotonic()>=deadline:complete=False;break
                    kept=[j for j in range(len(forms))if j not in removed]
                    if np.any(forms[kept,axis+1]):raise ValueError('retirement would introduce a cyclic teacher dependency')
                    physical=[j for j in range(A.shape[1])if j!=axis+1]
                    R=np.column_stack([A[:,physical],old[:,kept]]);u=A[:,axis+1];H0=np.bitwise_xor.reduce(old[:,removed],axis=1)
                    p=a['parent_inverse']@H0[a['parent_minor']]%2;Hc=H0^(A@p%2)
                    charts=[('raw',H0,np.zeros(A.shape[1],dtype=np.int64)),('canonical',Hc,p)]
                    seen_targets=set()
                    with gp.Model('retired_parent_fixed_counter_graph',env=env)as model:
                        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.5
                        model.Params.Method=1;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1;model.Params.FeasibilityTol=1e-9
                        c=model.addMVar(R.shape[1],lb=-gp.GRB.INFINITY);constraints=model.addConstr(np.vstack([R,-R]).astype(float)@c>=np.zeros(2*len(R)));model.setObjective(0)
                        for name,base_H,phase in charts:
                            for add_u,complement in((0,0),(1,0),(0,1),(1,1)):
                                if time.monotonic()>=deadline:complete=False;break
                                H=base_H^(u if add_u else 0)^complement;labels=2*u+4*H;constraints.RHS=np.r_[labels,-labels-1]
                                key=np.packbits(H.astype(np.uint8),bitorder='little').tobytes()
                                if key in seen_targets:continue
                                seen_targets.add(key)
                                model.Params.TimeLimit=min(.75,max(.01,deadline-time.monotonic()));model.optimize()
                                record=dict(parent_axis=axis,removed_teacher_indices=list(removed),retained_teacher_indices=kept,
                                    chart=name,add_parent_output_phase=bool(add_u),complement=bool(complement),LP_status=int(model.Status))
                                if model.Status==gp.GRB.INFEASIBLE:
                                    record['exact_strip_exclusion']=recover_strip_proof(R,labels,np.asarray(constraints.FarkasDual))
                                elif model.SolCount:
                                    point=np.rint(c.X).astype(np.int64)
                                    if not verify_point(R,point,u,H):
                                        _,M,D,_,_,_=exact_minor(R)
                                        low=np.asarray([-(7*sum(-int(v)for v in row if v<0)//D)for row in M]);high=np.asarray([7*sum(int(v)for v in row if v>0)//D for row in M])
                                        c.LB=low;c.UB=high;c.VType=gp.GRB.INTEGER;c.Start=np.clip(point,low,high)
                                        model.Params.TimeLimit=min(.75,max(.01,deadline-time.monotonic()));model.Params.SolutionLimit=1;model.optimize()
                                        record['integer_status']=int(model.Status)
                                        if model.SolCount:point=np.rint(c.X).astype(np.int64)
                                        c.VType=gp.GRB.CONTINUOUS;c.LB=-gp.GRB.INFINITY;c.UB=gp.GRB.INFINITY;model.Params.SolutionLimit=2000000000
                                    if verify_point(R,point,u,H):
                                        gain=dict(parent_axis=axis,removed_teacher_indices=list(removed),retained_teacher_indices=kept,
                                            physical_columns=physical,count_form=point.tolist(),high_phase=phase.tolist(),
                                            add_parent_output_phase=bool(add_u),complement=bool(complement),
                                            parent_gate_and_current_outputs_replaced_by_two_count_bits=True,
                                            nominal_state_saving=len(removed)-1,
                                            actual_parent_care_integer_count_and_both_output_bits_verified=True,
                                            requires_full_native_parent_gate_removal_COPY_decoder_and_unitcoverage_verification=True)
                                result['queries'].append(record)
                                if gain is not None:break
                            if gain is not None or not complete:break
                    if gain is not None or not complete:break
                    if time.monotonic()-last_save>=2:
                        result['seconds']=time.monotonic()-started;atomic_json(output,result);last_save=time.monotonic()
                if gain is not None or not complete:break
            if gain is not None or not complete:break
    if gain is not None:result.update(status='exact_history_counter_REQUIRES_native_retirement_compilation',**gain)
    elif complete:result['status']='complete_selected_history_strip_charts_NOT_general_retirement_infeasibility'
    result.update(seconds=time.monotonic()-started,complete_selected_charts=complete and gain is None)
    atomic_json(output,result);print({k:result.get(k)for k in('status','nominal_state_saving','seconds')},'queries',len(result['queries']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','parent','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--maximum-removed',type=int,default=4)
    a=p.parse_args();run(a.source,a.parent,a.output,seconds=a.seconds,maximum_removed=a.maximum_removed)
