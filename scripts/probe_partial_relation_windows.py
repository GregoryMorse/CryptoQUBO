"""Find a partial nonnegative small cell against a proved uncovered care row.

Unlike previous whole-gate replacement tests,a cell need exclude ONLY this
wrong row;other wrong rows may remain zero. All observed good local words
must be zero and the ENTIRE primitive Boolean cube nonnegative. Verified
integer-safe substitution gives a globally nonnegative native partial cell.
"""
from pathlib import Path
from itertools import combinations,product
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features,common_denominator_candidates
from scripts.probe_conditional_scalar_charts import compact_farkas
from scripts.search_all_retained_count import published_teacher_forms
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution


def solve_primitive(env,arity,good,bad,seconds=1):
    import gurobipy as gp
    _,X=features(np.arange(1<<arity,dtype=np.uint64),arity);rhs=np.zeros(len(X),dtype=np.int64);rhs[bad]=1
    equality=X[list(good)].sum(axis=0,dtype=np.int64)
    with gp.Model('partial_nonnegative_relation_cell',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.5
        model.Params.FeasibilityTol=1e-9;model.Params.Method=1;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1;model.Params.TimeLimit=max(.01,seconds)
        q=model.addMVar(X.shape[1],lb=-gp.GRB.INFINITY)
        ge=model.addConstr(X.astype(float)@q>=rhs);zero=model.addConstr(equality.astype(float)@q==0);model.setObjective(0);model.optimize()
        result=dict(LP_status=int(model.Status))
        if model.Status==gp.GRB.INFEASIBLE:
            F=np.vstack([X,equality]);bounds=np.r_[rhs,0];ray=np.r_[np.asarray(ge.FarkasDual),float(zero.FarkasDual)]
            proof=compact_farkas(F,bounds,len(X),ray)
            result.update(status='exact_partial_cell_infeasible'if proof else'numerically_infeasible_NOT_exact',farkas=proof)
        elif model.SolCount:
            result['status']='numeric_partial_cell_REQUIRES_integer_recovery'
            for candidate in common_denominator_candidates(q.X,X[list(good)],maximum=10**6,denominator_limit=128):
                E=X.astype(np.int64)@np.asarray(candidate,dtype=np.int64)
                if np.all(E>=0)and np.all(E[list(good)]==0)and E[bad]>=1:
                    result.update(status='integer_nonnegative_partial_cell',coefficients=list(map(int,candidate)));break
        else:result['status']='partial_cell_unresolved_NOT_infeasibility'
    return result


def build_features(A,old,known,case,root_bank):
    kept=case['retained_input_axes'];phi=np.asarray([case['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
    phase=A@phi%2;h=np.bitwise_xor.reduce(old[:,case['pair']],axis=1)^phase
    native=np.column_stack([A[:,1:],old[:,kept],h]);wrong=native.copy();wrong[:,-1]^=1;n=native.shape[1]
    design=np.column_stack([np.ones(len(native),dtype=np.int64),native]);bad_design=np.column_stack([np.ones(len(native),dtype=np.int64),wrong])
    bank=[];seen=set()
    def add(name,form):
        form=np.asarray(form,dtype=np.int64);values=design@form;bad=bad_design@form
        if np.any((values!=0)&(values!=1)):raise ValueError('proposed feature not Boolean on complete good graph')
        if np.all(values==values[0]):return
        if values[0]:form=np.r_[1-form[0],-form[1:]];values=1-values;bad=1-bad
        # Equal GOOD columns alone must not merge forms that behave
        # differently at wrong outputs. Both functions are included.
        signature=(tuple(map(int,values)),tuple(map(int,bad)))
        if signature in seen:return
        seen.add(signature);bank.append(dict(name=name,form=list(map(int,form)),good=values,bad=bad))
    for index in case['pair']:
        for j,(constant,row)in enumerate(known['cells'][index]['forms']):add(f'teacher{index}.root{j}',[constant,*row,*([0]*(n-len(row)))])
    for row in root_bank['root_coefficients']:
        value=A@np.asarray(row,dtype=np.int64)
        if np.array_equal(value,phase):add('output_phase_root',[*row,*([0]*(n-len(row)+1))]);break
        if np.array_equal(1-value,phase):add('output_phase_root',[1-row[0],*(-v for v in row[1:]),*([0]*(n-len(row)+1))]);break
    for j,index in enumerate(kept):
        form=[0]*(n+1);form[A.shape[1]+j]=1;add(f'retained{index}',form)
    form=[0]*(n+1);form[-1]=1;add('new_output',form)
    for j,form in enumerate(case['roots']):add(f'partial_root{j}',[*form,1])
    return native,wrong,bank


def run(source,carry,partial,roots,output,seconds=100,arity=6):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    if output.exists()or not 1<=seconds<=120 or not(3<=arity<=6 or arity==0):raise ValueError('fresh bounded partial relation window scan required')
    saved=json.loads(partial.read_text());known=json.loads(carry.read_text());root_bank=json.loads(roots.read_text())
    if saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or saved['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest():raise ValueError('care or teacher binding changed')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms'];meta=json.loads(str(f['metadata']))
    if(root_bank['source_problem_sha256']!=meta['problem_sha256']or not np.array_equal(published_teacher_forms(known,A.shape[1]),teacher)
            or not np.array_equal(A@teacher.T//2,old)):raise ValueError('feature/root dictionary truth binding differs')
    case=saved['queries'][0]
    if not case.get('farkas'):raise ValueError('specific proved uncovered row required')
    target=case['obstruction_row'];native,wrong,bank=build_features(A,old,known,case,root_bank)
    if arity==0:
        arity=len(bank)
        if not 3<=arity<=16:raise ValueError('whole-bank primitive screen is bounded to sixteen coordinates')
    good=np.column_stack([v['good']for v in bank]);bad=np.column_stack([v['bad']for v in bank]);dimension=native.shape[1]
    if np.any((bad[target]!=0)&(bad[target]!=1)):raise ValueError('uncovered root-obstruction row already excluded by a feature domain')
    result=dict(format='cryptoqubo.partial-relation-window-probe.v1',status='partial_window_scan_unfinished_NOT_infeasibility',
                source_problem_sha256=saved['source_problem_sha256'],carry_sha256=saved['carry_sha256'],
                partial_root_report_sha256=hashlib.sha256(partial.read_bytes()).hexdigest(),root_bank_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),
                target_care_row=target,pair=case['pair'],phase_mask=case['phase_mask'],retained_input_axes=case['retained_input_axes'],
                feature_bank=[dict(name=v['name'],form=v['form'])for v in bank],arity=arity,
                windows_checked=0,information_blocked=0,quadratic_support_density_blocked=0,queries=[],
                public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    cache={};weights=np.asarray([1<<j for j in range(arity)],dtype=np.int64)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for axes in combinations(range(len(bank)),arity):
            if time.monotonic()>=deadline:break
            patterns=good[:,axes]@weights;observed=tuple(map(int,np.unique(patterns)));bad_word=int(bad[target,list(axes)]@weights)
            result['windows_checked']+=1
            if bad_word in observed:result['information_blocked']+=1;continue
            # A nonzero degree<=2 multilinear polynomial on thearity-cube
            # has >=2^(arity-2) nonzero values,by restricting a leading
            # monomial's coordinates. A denser zero set cannot support it.
            if len(observed)>(1<<arity)-(1<<(arity-2)):
                result['quadratic_support_density_blocked']+=1;continue
            key=(observed,bad_word)
            if key not in cache:cache[key]=solve_primitive(env,arity,observed,bad_word,min(45 if arity>6 else 1,max(.01,deadline-time.monotonic())))
            entry=dict(axes=list(axes),observed_good_patterns=list(observed),wrong_pattern=bad_word,**cache[key]);result['queries'].append(entry)
            if entry.get('coefficients'):
                if arity>13:
                    result.update(status='integer_primitive_partial_cell_HIT_NATIVE_SUBSTITUTION_PENDING',selected_cell=entry)
                    break
                q=tuple(entry['coefficients']);forms=[(bank[i]['form'][0],tuple(bank[i]['form'][1:]))for i in axes]
                compiled,domain=extend_on_affine_forms(q,forms);audit=verify_integer_safe_substitution(q,forms,compiled,domain)
                _,Z=features(np.asarray([sum(int(v)<<i for i,v in enumerate(row))for row in native],dtype=np.uint64),dimension)
                _,W=features(np.asarray([sum(int(v)<<i for i,v in enumerate(row))for row in wrong],dtype=np.uint64),dimension)
                zero_energy=Z.astype(np.int64)@np.asarray(compiled,dtype=np.int64);wrong_energy=W.astype(np.int64)@np.asarray(compiled,dtype=np.int64)
                if np.any(zero_energy)or np.any(wrong_energy<0)or wrong_energy[target]<1:raise ValueError('globally safe partial cell lost exact native graph/coverage')
                result.update(status='integer_safe_partial_cell_HIT_REQUIRES_complete_cover_and_native_proof',
                              selected_cell=entry,native_coefficients=list(compiled),integer_safe_domain_weights=list(domain),
                              scalar_substitution_audit=audit,covered_wrong_rows=list(map(int,np.flatnonzero(wrong_energy>=1))),
                              native_cell_maxQ=max(map(abs,compiled)),new_physical_variables=0)
                break
            if len(result['queries'])%16==0:result['seconds']=time.monotonic()-started;atomic_json(output,result)
        else:
            result['status']='all_selected_feature_windows_complete_NOT_other_charts_or_larger_cells'
    result.update(seconds=time.monotonic()-started,distinct_primitive_LPs=len(cache));atomic_json(output,result)
    print(result['status'],'features',len(bank),'windows',result['windows_checked'],'LPs',len(cache),'native maxQ',result.get('native_cell_maxQ'),flush=True);return result


def control(output):
    import gurobipy as gp
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        positive=solve_primitive(env,3,(0,1,2,7),4,5)
        negative=solve_primitive(env,3,(0,3,5,6),4,5)
    if not positive.get('coefficients')or not negative.get('farkas'):raise ValueError('partial AND-cell/XOR-no-cell controls failed')
    atomic_json(output,dict(status='partial_small_cell_controls_passed',positive=positive,negative=negative))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','partial','roots'):p.add_argument('--'+name,type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=100);p.add_argument('--arity',type=int,default=6,help='0 tests the complete feature bank in one LP (at most sixteen coordinates)');p.add_argument('--control',action='store_true');a=p.parse_args()
    if a.control:control(a.output)
    elif all((a.source,a.carry,a.partial,a.roots)):run(a.source,a.carry,a.partial,a.roots,a.output,a.seconds,a.arity)
    else:p.error('complete feature chart and proved uncovered row required')
