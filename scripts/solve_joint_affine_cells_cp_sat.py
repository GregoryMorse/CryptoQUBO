"""Isolated exact parameter synthesis for parallel integer-affine count cells.

Every cell has b=L+2H on a unimodular minor. Enforce0<=C*b<=3 during
search, not after finding a quadratic geometry. Carry matching is modulo
physical affine phase. Enabled cells are counted; low integer/gate counts
are not QUBOs until original-environment native compilation and proof replay.
"""
from itertools import combinations
from pathlib import Path
import argparse,hashlib,json,time
import numpy as np


def extract_candidate(A,C,inverse,minor,carry,values,enables):
    if np.any((values<0)|(values>3))or np.any((enables!=0)&(enables!=1)):raise ValueError('literal bounded integer cell values required')
    forms=[];parity=np.zeros(len(A),dtype=np.int64)
    for b,on in zip(values,enables):
        coeff=inverse@b;S=C@b
        if np.any(S<0)or np.any(S>3)or not np.array_equal(A@coeff,S):raise ValueError('joint cell failed entire care integer range')
        if not on:
            if np.any(b):raise ValueError('disabled cell carries nonzero parameters')
            continue
        forms.append(tuple(map(int,coeff)));parity^=S//2
    residual=parity^carry;phase=(inverse@residual[minor])%2
    if not np.array_equal((A@phase)%2,residual):raise ValueError('joint candidate failed full actual carry parity')
    return forms,tuple(map(int,phase))


def run(source,output,*,seconds=80,workers=2,fix_seed=False,seed=982,linearization=2,presolve=True,hint_search=False,log_progress=False,minimum_cells=None):
    from ortools.sat.python import cp_model
    import ortools
    started=time.monotonic()
    if not 1<=seconds<=150 or not 1<=workers<=4 or linearization not in(0,2):raise ValueError('bounded joint CP resources required')
    with np.load(source,allow_pickle=False)as f:
        A=f['A'];C=f['C'];inverse=f['inverse'];minor=f['minor_rows'];carry=f['carry'];quad=f['quadratic'];target=f['target'];known=f['seed_values'];minimum=int(f['minimum']);dimension=int(f['dimension']);meta=json.loads(str(f['metadata']))
    n=A.shape[1]-1;K=len(known);pairs=list(combinations(range(n),2));d=n+1
    search_minimum=minimum if minimum_cells is None else minimum_cells
    if type(search_minimum)is not int or not minimum<=search_minimum<=K:raise ValueError('bounded frontier must respect reviewed lower bound and known seed')
    if(not 2<=n<=40 or not 1<=K<=10 or len(A)>4096 or quad.shape!=(len(pairs),(dimension+63)//64)
            or C.shape!=A.shape or inverse.shape!=(d,d)or np.max(np.abs(inverse))>1<<20
            or np.max(np.abs(C))>100000 or not np.array_equal(inverse@A[minor],np.eye(d,dtype=np.int64))or not np.array_equal(A@inverse,C)):
        raise ValueError('bounded exact unimodular joint problem required')
    extract_candidate(A,C,inverse,minor,carry,known.astype(np.int64),np.ones(K,dtype=np.int64))
    model=cp_model.CpModel();enabled=[model.new_bool_var(f'e{k}')for k in range(K)]
    lows=[];highs=[];parities=[];products=[]
    for k in range(K):
        lo=[model.new_bool_var(f'L{k}_{j}')for j in range(d)];hi=[model.new_bool_var(f'H{k}_{j}')for j in range(d)]
        a=[model.new_bool_var(f'a{k}_{j}')for j in range(n)];p=[model.new_bool_var(f'p{k}_{j}')for j in range(len(pairs))]
        lows.append(lo);highs.append(hi);parities.append(a);products.append(p);model.add(hi[0]==0)
        for v in(*lo,*hi):model.add(v<=enabled[k])
        model.add(sum((*lo,*hi))>=enabled[k])
        for row in C:
            expression=sum(int(row[j])*(lo[int(j)]+2*hi[int(j)])for j in np.flatnonzero(row));model.add(expression>=0);model.add(expression<=3)
        for i,row in enumerate(inverse[1:]):
            terms=[lo[j]for j,v in enumerate(row)if int(v)&1]
            model.add_bool_xor([*terms,a[i].Not()])
        for j,(u,v)in enumerate(pairs):
            model.add_bool_and([a[u],a[v]]).only_enforce_if(p[j]);model.add_bool_or([a[u].Not(),a[v].Not(),p[j]])
        for j,b in enumerate(known[k]):
            lv=int(b)&1;hv=int(b)>>1;model.add_hint(lo[j],lv);model.add_hint(hi[j],hv)
            if fix_seed:model.add(lo[j]==lv);model.add(hi[j]==hv)
        coeff=inverse@known[k].astype(np.int64);aa=coeff[1:]%2
        for j,v in enumerate(aa):model.add_hint(a[j],int(v))
        for j,(u,v)in enumerate(pairs):model.add_hint(p[j],int(aa[u]&aa[v]))
        model.add_hint(enabled[k],1)
    for k in range(K-1):
        model.add(enabled[k]<=enabled[k+1])
        model.add(sum((1<<i)*parities[k][i]for i in range(n))<=sum((1<<i)*parities[k+1][i]for i in range(n)))
    for bit in range(dimension):
        terms=[products[k][j]for k in range(K)for j,row in enumerate(quad)if int(row[bit//64])>>(bit%64)&1]
        rhs=int(target[bit//64])>>(bit%64)&1
        model.add_bool_xor(terms if rhs else[*terms,True])
    model.add(sum(enabled)>=search_minimum);model.minimize(sum(enabled))
    validation=model.validate()
    if validation:raise ValueError('invalid exact CP model:'+validation)
    result=dict(format='cryptoqubo.joint-affine-cell-CP-synthesis.v1',status='joint_search_unresolved_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_metadata=meta,seed_cells=K,reviewed_family_lower_bound=minimum,
        search_minimum_cells=search_minimum,global_optimum_NOT_claimed=True,
        fix_seed=fix_seed,workers=workers,ortools_version=ortools.__version__,seed=seed,linearization=linearization,presolve=presolve,hint_search=hint_search,trace=[],
        primitive='integer-affine S in0..3,one counted y=floor(S/2)',public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():
        result['seconds']=time.monotonic()-started;output.parent.mkdir(parents=True,exist_ok=True);tmp=output.with_suffix('.tmp');tmp.write_text(json.dumps(result,indent=2)+'\n');tmp.replace(output)
    class Collector(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            values=np.asarray([[self.value(lo)+2*self.value(hi)for lo,hi in zip(lows[k],highs[k])]for k in range(K)],dtype=np.int64)
            on=np.asarray([self.value(v)for v in enabled],dtype=np.int64);forms,phase=extract_candidate(A,C,inverse,minor,carry,values,on);count=len(forms)
            result['trace'].append(dict(cells=count,seconds=time.monotonic()-started))
            if count<result.get('best_cells',K+1):
                result.update(status='integer_affine_count_carry_candidate_REQUIRES_native_compilation',best_cells=count,integer_affine_forms=forms,
                    affine_phase=phase,all_actual_care_integer_ranges_and_parity_replayed=True,strict_cell_count_improvement=count<K)
                save()
    solver=cp_model.CpSolver();solver.parameters.max_time_in_seconds=max(.01,seconds-(time.monotonic()-started));solver.parameters.num_search_workers=workers
    solver.parameters.random_seed=seed;solver.parameters.log_search_progress=log_progress;solver.parameters.linearization_level=linearization
    solver.parameters.cp_model_presolve=presolve
    if hint_search:solver.parameters.search_branching=cp_model.HINT_SEARCH
    result['model_build_seconds']=time.monotonic()-started
    save();status=solver.solve(model,Collector());result.update(solver_status=solver.status_name(status),best_objective_bound=solver.best_objective_bound,solver_statistics=solver.response_stats())
    if fix_seed and result.get('best_cells')!=K:raise ValueError('joint model rejected its exact known feasible seed')
    save();print({k:result.get(k)for k in('status','best_cells','solver_status','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=80);p.add_argument('--workers',type=int,default=2);p.add_argument('--seed',type=int,default=982);p.add_argument('--fix-seed',action='store_true')
    p.add_argument('--linearization',type=int,default=2)
    p.add_argument('--no-presolve',action='store_true');p.add_argument('--hint-search',action='store_true');p.add_argument('--log-progress',action='store_true')
    p.add_argument('--minimum-cells',type=int)
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds,workers=a.workers,fix_seed=a.fix_seed,seed=a.seed,linearization=a.linearization,
        presolve=not a.no_presolve,hint_search=a.hint_search,log_progress=a.log_progress,minimum_cells=a.minimum_cells)
