"""Sparse Boolean-affine dictionary charts for previously separated carry labels."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.learn_sparse_scalar_charts import chart_Q
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution


def integer_dictionary_separator(V,target,values):
    support=np.flatnonzero(abs(values)>1e-7);small=np.asarray(values)[support]
    if not len(support):return None
    for scale in range(1,257):
        coefficients=np.rint(scale*small).astype(np.int64)
        if np.all((V[:,support]@coefficients)*(1-2*target)>=1):return support,coefficients
    return None


def run(source,carry,roots,separators,output,*,seconds=110):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    if not 1<=seconds<=150:raise ValueError('finite dictionary-chart solve required')
    if output.exists():raise ValueError('fresh immutable dictionary chart portfolio required')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];meta=json.loads(str(f['metadata']))
    prior=json.loads(separators.read_text());source_hash=hashlib.sha256(source.read_bytes()).hexdigest()
    if(prior['source_problem_sha256']!=source_hash or prior['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()):raise ValueError('dictionary labels belong to another source')
    dictionary=[np.r_[1,np.zeros(A.shape[1]-1,dtype=np.int64)]]
    if roots:
        bank=json.loads(roots.read_text())
        if bank['source_problem_sha256']!=meta['problem_sha256']:raise ValueError('Boolean-affine root dictionary source differs')
        for row in bank['root_coefficients']:
            values=A@np.asarray(row,dtype=np.int64)
            if np.any((values!=0)&(values!=1)):raise ValueError('dictionary root is not Boolean on actual care')
            if np.any(values!=values[0]):dictionary.append(np.asarray(row,dtype=np.int64))
    else:
        dictionary.extend(np.eye(A.shape[1],dtype=np.int64)[1:])
    D=np.asarray(dictionary,dtype=np.int64).T;V=A@D
    if np.any((V!=0)&(V!=1)):raise ValueError('invalid Boolean dictionary values')
    candidates=sorted((q for q in prior['queries']if q.get('exact_separator')),key=lambda q:(len(q['support']),q['pair'],q['phase_mask']))
    result=dict(format='cryptoqubo.root-dictionary-scalar-chart-learning.v1',status='dictionary_chart_portfolio_unfinished_NOT_infeasibility',
        source_problem_sha256=source_hash,carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        root_bank_sha256=hashlib.sha256(roots.read_bytes()).hexdigest()if roots else None,
        separator_portfolio_sha256=hashlib.sha256(separators.read_bytes()).hexdigest(),dictionary_columns=len(dictionary),
        queries=[],public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True,exist_ok=True);gain=None;last_save=time.monotonic()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('Boolean_dictionary_sparse_output_field',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.75;model.Params.Method=1;model.Params.FeasibilityTol=1e-9
            alpha=model.addMVar(len(dictionary),lb=-gp.GRB.INFINITY);absolute=model.addMVar(len(dictionary),lb=0);field=model.addMVar(A.shape[1],lb=-gp.GRB.INFINITY)
            model.addConstr(field==D.astype(float)@alpha);model.addConstr(absolute>=alpha);model.addConstr(absolute>=-alpha)
            lo=model.addConstr(A.astype(float)@field>=np.full(len(A),-gp.GRB.INFINITY));hi=model.addConstr(-A.astype(float)@field>=np.full(len(A),-gp.GRB.INFINITY))
            for candidate in candidates:
                if time.monotonic()>=deadline:break
                pair=candidate['pair'];mask=candidate['phase_mask'];phi=np.asarray([mask>>j&1 for j in range(A.shape[1])],dtype=np.int64)
                target=np.bitwise_xor.reduce(old[:,pair],axis=1)^(A@phi%2)
                lo.RHS=np.where(target==0,1.,-gp.GRB.INFINITY);hi.RHS=np.where(target==1,1.,-gp.GRB.INFINITY)
                costs=np.ones(len(dictionary));costs[0]=.1;seen=set()
                for iteration in range(3):
                    if time.monotonic()>=deadline:break
                    model.setObjective(costs@absolute);model.Params.TimeLimit=min(3,max(.01,deadline-time.monotonic()));model.optimize()
                    entry=dict(pair=pair,phase_mask=mask,reweighted_iteration=iteration,LP_status=int(model.Status))
                    if not model.SolCount:result['queries'].append(entry);break
                    point=np.asarray(alpha.X);integer=integer_dictionary_separator(V,target,point)
                    if integer is not None:
                        support,coefficients=integer;inputs=[int(i)for i,c in zip(support,coefficients)if c and i]
                        entry.update(dictionary_indices=inputs,exact_separator_coefficients=[[int(i),int(c)]for i,c in zip(support,coefficients)if c],input_count=len(inputs))
                        signature=tuple(inputs)
                        if len(inputs)<=11 and signature not in seen:
                            seen.add(signature);graph=chart_Q(env,V,target,inputs,min(1.5,max(.01,deadline-time.monotonic())));entry['chart']=graph
                            if graph.get('primitive_coefficients'):
                                q=tuple(graph['primitive_coefficients']);width=A.shape[1]-1
                                native_forms=[(int(dictionary[i][0]),tuple(map(int,dictionary[i][1:]))+(0,))for i in inputs]
                                native_forms.append((0,tuple([0]*width+[1])))
                                compiled,weights=extend_on_affine_forms(q,native_forms);audit=verify_integer_safe_substitution(q,native_forms,compiled,weights)
                                gain=dict(replaced_outputs=pair,physical_affine_phase=phi.tolist(),input_forms=[list(map(int,dictionary[i]))for i in inputs],
                                    primitive_coefficients=list(q),integer_safe_native_coefficients=list(compiled),integer_safe_domain_weights=list(weights),
                                    scalar_substitution_audit=audit,nominal_output_saving=1,no_new_physical_input_coordinates=True,
                                    requires_full_native_carry_COPY_decoder_and_unitcoverage=True)
                    result['queries'].append(entry)
                    if gain is not None:break
                    costs=1/(abs(point)+.05);costs[0]=.1
                if time.monotonic()-last_save>=2:result['seconds']=time.monotonic()-started;atomic_json(output,result);last_save=time.monotonic()
                if gain is not None:break
    if gain is not None:result.update(status='learned_integer_root_dictionary_chart_REQUIRES_native_compilation',**gain)
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','replaced_outputs','seconds')},'queries',len(result['queries']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','separators','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--roots',type=Path);p.add_argument('--seconds',type=float,default=110)
    a=p.parse_args();run(a.source,a.carry,a.roots,a.separators,a.output,seconds=a.seconds)
