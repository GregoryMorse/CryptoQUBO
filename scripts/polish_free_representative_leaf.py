"""Memory-bounded fixed-radix polish with EVERY arithmetic representative free.

Start from an exhaustively verified integer catalog point. Mark exactly one
raw zero in each semantic fibre,not a fixed teacher. All valid-word energies
are constrained nonnegative; omitted invalid-word inequalities are separated
EXACTLY at every MIP solution and added as lazy constraints. Search selectors
are offline variables,not QUBO auxiliaries. No matrix for the full cube is
retained. Only fully integer-verified improvements can leave this script.
"""
from pathlib import Path
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import side_residues,features,separate,thresholds,score,atomic_json
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates


def complete_unit_groups(left,right,modulus):
    """Every raw representative of every unit inverse pair,not just old zeros."""
    if len(left)&(len(left)-1) or len(right)&(len(right)-1):raise ValueError('binary operand cubes required')
    width=(len(left)-1).bit_length();groups=[];semantics=[]
    for a in range(1,modulus):
        if gcd(a,modulus)!=1:continue
        b=pow(a,-1,modulus);L=np.flatnonzero(left==a);R=np.flatnonzero(right==b)
        if not len(L) or not len(R):raise ValueError('incomplete operand unit interface')
        words=np.sort((L[:,None]+(R[None,:]<<width)).reshape(-1)).astype(np.uint64)
        groups.append(words);semantics.append((a,b))
    if len(set(int(w) for group in groups for w in group))!=sum(map(len,groups)):raise ValueError('overlapping semantic fibres')
    return groups,semantics


def equal_weight_groups(left_basis,right_basis,modulus):
    groups={}
    for i,weight in enumerate((*left_basis,*right_basis)):
        key=(i>=len(left_basis),int(weight)%modulus);groups.setdefault(key,[]).append(i)
    return [axes for axes in groups.values() if len(axes)>1]


def canonical_zero_chart(coefficients,words,left_basis,right_basis,modulus):
    """A global equal-weight column permutation,not independent row choices."""
    width=len(left_basis)+len(right_basis);order=list(range(width));groups=equal_weight_groups(left_basis,right_basis,modulus)
    for axes in groups:
        ordered=sorted(axes,key=lambda axis:(tuple(word>>axis&1 for word in words),axis))
        for new,old in zip(axes,ordered):order[new]=old
    permuted=tuple(map(int,permute_qubo_coordinates(coefficients,tuple(order))))
    mapped=[sum((word>>old&1)<<new for new,old in enumerate(order)) for word in words]
    if score(permuted)!=score(coefficients):raise ValueError('coordinate symmetry changed coefficient quality')
    weights=(*left_basis,*right_basis)
    if any((weights[old]-weights[new])%modulus or (old<len(left_basis))!=(new<len(left_basis)) for new,old in enumerate(order)):
        raise ValueError('coordinate permutation changed an operand decoder')
    return permuted,mapped,order,groups


def add_witness_column_symmetry(model,selectors,V,groups,width,duplicate_groups,warm_words):
    """Lex leaders use offline witness bits,not physical QUBO auxiliaries."""
    import gurobipy as gp
    count=len(groups);witness=model.addMVar((count,width),vtype=gp.GRB.BINARY,name='offline_witness_bits');witness.BranchPriority=5
    warm=np.asarray([[(word>>j)&1 for j in range(width)] for word in warm_words],dtype=float);witness.Start=warm
    offset=0
    for i,group in enumerate(groups):
        end=offset+len(group);model.addConstr(V[offset:end,:width].T.astype(float)@selectors[offset:end]==witness[i,:]);offset=end
    prefixes=0
    for axes in duplicate_groups:
        for a,b in zip(axes,axes[1:]):
            prefix=model.addMVar(count,vtype=gp.GRB.BINARY,name=f'lex_prefix_{a}_{b}');model.addConstr(prefix[0]==1)
            prefix.Start=np.asarray([int(np.array_equal(warm[:i,a],warm[:i,b])) for i in range(count)],dtype=float)
            model.addConstr(witness[:,a]-witness[:,b]<=1-prefix)
            if count>1:
                prev=prefix[:-1];nxt=prefix[1:];x=witness[:-1,a];y=witness[:-1,b]
                model.addConstr(nxt<=prev);model.addConstr(nxt<=1-x+y);model.addConstr(nxt<=1+x-y)
                model.addConstr(nxt>=prev-x-y);model.addConstr(nxt>=prev+x+y-2)
            prefixes+=count
    return dict(equal_weight_axis_groups=duplicate_groups,offline_witness_bits=count*width,offline_lex_prefix_bits=prefixes,
        sorting_is_one_global_permutation=True,arithmetic_representatives_remain_free=True,coefficient_objective_invariant=True)


def run(catalog,modulus,output,*,seconds=45,threads=1,seed=0,minimal_initial_cuts=False,witness_symmetry=False):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    if not 2<=modulus<=128 or not 5<=seconds<=100 or not 1<=threads<=4:raise ValueError('finite free-representative polish required')
    entry=load_modular_cache(catalog)[modulus,1,False]
    if entry[4] or entry[7]:raise ValueError('zero-auxiliary fixed product required')
    L,R=tuple(entry[2]),tuple(entry[3]);width=len(L)+len(R)
    if not 2<=width<=20:raise ValueError('bounded twenty-variable exact cube audit required')
    left,right=side_residues(L,modulus),side_residues(R,modulus);source=tuple(map(int,entry[6]))
    _,source_audit=separate(source,left,right,modulus,1,exact=True,deadline=deadline)
    if source_audit['status']!='verified':raise ValueError('source integer feasibility was not established')
    groups,semantics=complete_unit_groups(left,right,modulus);valid=np.concatenate(groups);_,V=features(valid,width)
    energies=V.astype(np.int64)@np.asarray(source,dtype=np.int64);offset=0;chosen=[]
    for group in groups:
        zero=np.flatnonzero(energies[offset:offset+len(group)]==0)
        if not len(zero):raise ValueError('verified source misses an entire raw semantic group')
        chosen.append(offset+int(zero[0]));offset+=len(group)
    warm_q=source;warm_words=[int(valid[i]) for i in chosen];symmetry_groups=[];order=list(range(width));canonical_audit=None
    if witness_symmetry:
        warm_q,warm_words,order,symmetry_groups=canonical_zero_chart(source,warm_words,L,R,modulus)
        bad,canonical_audit=separate(warm_q,left,right,modulus,1,exact=True,deadline=deadline)
        if bad is None or bad or canonical_audit['status']!='verified':raise ValueError('global equal-weight source permutation failed integer audit')
        positions={int(w):i for i,w in enumerate(valid)};chosen=[positions[w] for w in warm_words]
        if np.any(V[chosen].astype(np.int64)@np.asarray(warm_q,dtype=np.int64)):raise ValueError('canonical witness start is not exactly zero')
    baseline=score(source);best=source;best_audit=source_audit;trace=[];lazy=set();callback_error=None;audits=0
    result=dict(format='cryptoqubo.free-representative-streamed-polish.v1',status='running',modulus=modulus,target=1,
        source_catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),left_basis=L,right_basis=R,variables=width,auxiliary_bits=0,
        all_raw_semantic_representatives_included=True,semantic_groups=len(groups),raw_valid_words=len(valid),
        smallest_fibre=min(map(len,groups)),largest_fibre=max(map(len,groups)),baseline_score=baseline,
        source_feasibility_integer_verified=True,source_integer_audit=source_audit,
        physical_auxiliaries_added=0,representative_selectors_are_offline_search_variables=True,
        full_cube_feature_matrix_NOT_allocated=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    result.update(witness_column_symmetry=witness_symmetry,source_global_axis_permutation=order,canonical_source_integer_audit=canonical_audit)
    def save():
        result.update(coefficients=best,score=score(best),verification=best_audit,trace=trace,
            full_integer_cube_audits=audits,lazy_invalid_rows=len(lazy),seconds=time.monotonic()-started)
        atomic_json(output,result)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',threads);env.start()
        with gp.Model('all_raw_fibres_streamed_integer_qubo',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=threads;model.Params.SoftMemLimit=2
            model.Params.LazyConstraints=1;model.Params.PreSOS1BigM=0;model.Params.MIPFocus=1;model.Params.Heuristics=.5
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.IntegralityFocus=1;model.Params.Seed=seed
            q=model.addMVar(len(source),vtype=gp.GRB.INTEGER,lb=-baseline[0],ub=baseline[0]);radius=model.addVar(lb=0,ub=baseline[0],vtype=gp.GRB.INTEGER)
            model.addConstr(q<=radius);model.addConstr(q>=-radius);model.addMConstr(V.astype(float),q,gp.GRB.GREATER_EQUAL,np.zeros(len(valid)))
            selectors=model.addMVar(len(valid),vtype=gp.GRB.BINARY);scalar_q=q.tolist();scalar_s=selectors.tolist()
            for i,row in enumerate(V):
                axes=np.flatnonzero(row);expression=gp.LinExpr([1.]*len(axes),[scalar_q[int(j)] for j in axes])
                model.addGenConstrIndicator(scalar_s[i],True,expression,gp.GRB.EQUAL,0)
            offset=0
            for group in groups:model.addConstr(selectors[offset:offset+len(group)].sum()==1);offset+=len(group)
            if witness_symmetry:result['symmetry']=add_witness_column_symmetry(model,selectors,V,groups,width,symmetry_groups,warm_words)
            initial=set()
            if not minimal_initial_cuts:
                initial={int(w) for w in np.linspace(0,(1<<width)-1,min(2048,1<<width),dtype=np.uint64)}
                for a,b,_ in entry[5]:
                    word=int(a)|(int(b)<<len(L));initial.update(word^(1<<j) for j in range(width))
            words=np.asarray(sorted(initial),dtype=np.uint64)
            if len(words):
                _,A=features(words,width);rhs=thresholds(words,left,right,len(L),modulus,1)
                model.addMConstr(A.astype(float),q,gp.GRB.GREATER_EQUAL,rhs.astype(float))
            q.Start=np.asarray(warm_q,dtype=float);radius.Start=baseline[0]
            start=np.zeros(len(valid));start[chosen]=1;selectors.Start=start
            model.setObjective(radius)
            def callback(m,where):
                nonlocal best,best_audit,callback_error,audits
                if where!=gp.GRB.Callback.MIPSOL:return
                try:
                    values=np.asarray(m.cbGetSolution(q));candidate=tuple(map(int,np.rint(values)))
                    if np.max(np.abs(values-np.rint(values)),initial=0)>1e-5:raise ValueError('noninteger MIP coefficient point')
                    bad,audit=separate(candidate,left,right,modulus,1,exact=True,batch=128,deadline=deadline)
                    if bad is None:m.terminate();return
                    audits+=1
                    if bad:
                        _,rows=features(np.asarray(bad,dtype=np.uint64),width);lower=thresholds(np.asarray(bad,dtype=np.uint64),left,right,len(L),modulus,1)
                        for word,row,limit in zip(bad,rows,lower):
                            axes=np.flatnonzero(row);expr=gp.LinExpr([1.]*len(axes),[scalar_q[int(j)] for j in axes]);m.cbLazy(expr>=int(limit));lazy.add(int(word))
                        return
                    if audit['status']!='verified':raise ValueError('exact semantic zero check contradicted complete selector model')
                    if score(candidate)<score(best):
                        best=candidate;best_audit=audit;trace.append(dict(event='verified_integer_gain',score=score(best),seconds=time.monotonic()-started));save()
                        print(dict(modulus=modulus,event='verified_free_representative_gain',score=score(best)),flush=True)
                except Exception as error:
                    callback_error=repr(error);m.terminate()
            result.update(model_build_seconds=time.monotonic()-started,selector_count=len(valid),initial_energy_rows=len(valid)+len(words));save()
            model.Params.TimeLimit=max(.01,deadline-time.monotonic());model.optimize(callback)
            result.update(solver_status=int(model.Status),solutions=int(model.SolCount),solver_seconds=float(model.Runtime),callback_error=callback_error)
            result['solver_reported_fixed_radix_coefficient_optimum']=bool(model.Status==gp.GRB.OPTIMAL and callback_error is None and model.SolCount and abs(model.ObjVal-score(best)[0])<1e-7)
            result['independent_optimality_certificate']=False
    result['status']='verified_integer_free_representative_gain_REQUIRES_independent_replay' if score(best)<baseline else 'no_verified_gain_NOT_infeasibility'
    if callback_error:result['status']='callback_error_with_only_independently_integer_checked_points_retained'
    save();print({k:result.get(k) for k in ('status','modulus','score','raw_valid_words','full_integer_cube_audits','lazy_invalid_rows','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--catalog',type=Path,required=True);p.add_argument('--modulus',type=int,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=45);p.add_argument('--threads',type=int,default=1);p.add_argument('--seed',type=int,default=0);p.add_argument('--minimal-initial-cuts',action='store_true');p.add_argument('--witness-symmetry',action='store_true');a=p.parse_args()
    run(a.catalog,a.modulus,a.output,seconds=a.seconds,threads=a.threads,seed=a.seed,minimal_initial_cuts=a.minimal_initial_cuts,witness_symmetry=a.witness_symmetry)
