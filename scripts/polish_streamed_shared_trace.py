"""Stream the finite folded 1024--4096 cores without a dense cube matrix.

An independently verified seed proves feasibility. Continuous unbounded LP
feasibility precedes coefficient objectives and short integer refinement.
Only complete integer cube and unit-coverage audits certify improvements.
COPY and overlapping-decoder objectives are explicitly distinct; all ports
and affine offsets remain counted. This is not an all-width construction.
"""
from pathlib import Path
from itertools import combinations
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (compile_shared_inverse_leaf,restrict_coefficients,
    verify_shared_leaf,metrics)
from scripts.compile_sector_trace_mobius_leaf import compile_leaf,homogenize,verify_sector_witnesses
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.search_trace_relation_window import copied_norm_map,assert_counted_geometry
from scripts.search_free_orbit_fiber_rechart import copied_quality


def folded_problem(modulus):
    if modulus not in (1024,2048,4096):raise ValueError('finite audited catalog widths only')
    source=compile_shared_inverse_leaf(modulus);audit=source['verification']
    n=source['variables'];q=source['coefficients']
    active={i for i in range(n) if q[i]}
    active.update(i for pair,c in zip(combinations(range(n),2),q[n:-1]) if c for i in pair)
    free=tuple(i for i in range(n) if i not in active)
    sign=tuple(i for i in active if source['right_weights'][i]%4==2)
    if len(free)!=3 or len(sign)!=1:raise ValueError('three free high digits and one sign required')
    sign=sign[0];H=modulus//8
    if any((source['left_weights'][i]+source['right_weights'][i])%modulus for i in free):
        raise ValueError('free digits must preserve the trace')
    if {sum(source['right_weights'][i] for j,i in enumerate(free) if w>>j&1)%modulus for w in range(8)}!=set(range(0,modulus,H)):
        raise ValueError('free high digits do not span the complete subgroup')
    inputs=tuple(i for i in sorted(active) if i!=sign and source['right_weights'][i])
    outputs=tuple(i for i in sorted(active) if i!=sign and not source['right_weights'][i])
    axes=inputs+outputs;g=len(axes);k=len(inputs)
    if not g<=19 or k!=modulus.bit_length()-6:raise ValueError('unexpected folded finite geometry')
    core=restrict_coefficients(q,tuple((axes.index(i),0,1) if i in axes else (None,0,0) for i in range(n)),g)
    order=axes+(sign,)+free
    reordered=restrict_coefficients(q,tuple((order.index(i),0,1) for i in range(n)),n)
    expected=restrict_coefficients(homogenize(core,g),tuple((i,0,1) for i in range(g+1)),n)
    if expected!=reordered:raise AssertionError('source is not its coefficientwise common-XOR lift')
    fixed=sum(1<<i for i in (sign,*free))
    selected=sorted({sum(((w>>old)&1)<<j for j,old in enumerate(axes)) for w in audit['all_zero_words'] if not w&fixed})
    if len(selected)!=1<<k or {w&((1<<k)-1) for w in selected}!=set(range(1<<k)):
        raise ValueError('a complete deterministic folded input chart is required')
    bits,_=features(selected,g)
    problem=dict(modulus=modulus,exponent=modulus.bit_length()-1,k=k,masks=tuple(range(g)),
        folded_high_unit=True,coefficients=core,zero_rows=bits.tolist(),
        right_weights=tuple(source['right_weights'][i] for i in axes),
        trace_weights=tuple((source['right_weights'][i]+source['left_weights'][i])%modulus for i in axes),
        right_offset=source['right_offset'],trace_offset=(source['left_offset']+source['right_offset'])%modulus)
    assert_counted_geometry(problem,0)
    return problem,tuple(selected),source


def core_rows(problem,words):
    bits,F=features(words,len(problem['masks']))
    integers=bits.astype(np.int64);m=problem['modulus']
    u=(problem['right_offset']+integers@np.asarray(problem['right_weights']))%m
    t=(problem['trace_offset']+integers@np.asarray(problem['trace_weights']))%m
    bounds=((t-u)*u%m!=1).astype(np.int8)
    return bits,F,bounds


def separate_core(problem,q,*,exact=False,chunk=4096,batch=512,deadline=None):
    """Bounded chunks only; never retain the exponential feature matrix."""
    g=len(problem['masks']);q=np.asarray(q,dtype=np.int64 if exact else float)
    if len(q)!=g*(g+1)//2+1 or not 1<=chunk<=8192 or not 1<=batch<=2048:
        raise ValueError('finite vector, chunk and cut batch required')
    if exact and sum(map(abs,map(int,q)))>=2**60:raise ValueError('unsafe integer energy range')
    bad=[];minimum=None;invalid_minimum=None;visited=0
    for start in range(0,1<<g,chunk):
        if deadline is not None and time.monotonic()>=deadline:
            return None,dict(status='verification_timeout',assignments=visited)
        words=np.arange(start,min(start+chunk,1<<g),dtype=np.uint64)
        _,F,bounds=core_rows(problem,words)
        energy=F@q;deficit=bounds-energy;indices=np.flatnonzero(deficit>(0 if exact else 1e-7))
        if len(indices)>batch:indices=indices[np.argpartition(deficit[indices],-batch)[-batch:]]
        bad.extend((float(deficit[i]),int(words[i])) for i in indices);bad=sorted(bad,reverse=True)[:batch]
        minimum=float(energy.min()) if minimum is None else min(minimum,float(energy.min()))
        invalid=energy[bounds!=0]
        if len(invalid):invalid_minimum=float(invalid.min()) if invalid_minimum is None else min(invalid_minimum,float(invalid.min()))
        visited+=len(words)
    return [w for _,w in bad],dict(status='violated' if bad else 'verified',assignments=visited,
        integer_arithmetic=exact,minimum_energy=minimum,minimum_invalid_energy=invalid_minimum,
        complete_feature_matrix_allocated=False,maximum_feature_chunk_rows=chunk)


def run(modulus,output,seconds=110,objective='shared',maximum_gauges=32):
    import gurobipy as gp
    if not 1<=seconds<=120 or objective not in ('COPY','shared') or not 1<=maximum_gauges<=128:
        raise ValueError('bounded finite streaming polish required')
    started=time.monotonic();deadline=started+seconds;problem,selected,source=folded_problem(modulus)
    g=len(problem['masks']);k=problem['k'];_,zeroF,_=core_rows(problem,selected)
    bad,source_core_audit=separate_core(problem,problem['coefficients'],exact=True)
    if bad or np.any(zeroF.astype(np.int64)@np.asarray(problem['coefficients'])):
        raise AssertionError('independently audited source failed the folded cube')
    best=compile_leaf(problem);best['verification']=verify_shared_leaf(best);best['metrics']=metrics(best)
    best['COPY_quality']=copied_quality(best);best['symbolic_unit_audit']=verify_sector_witnesses(problem,best)
    best['class_product_masks']=[];stages=[];master=set(selected);core_seed=problem['coefficients']
    baseline=best['COPY_quality'] if objective=='COPY' else (best['variables'],best['metrics']['maxQ'],best['metrics']['nnz'],best['metrics']['L1'])
    def rank(leaf):
        return tuple(leaf['COPY_quality']) if objective=='COPY' else (leaf['variables'],leaf['metrics']['maxQ'],leaf['metrics']['nnz'],leaf['metrics']['L1'])
    def consider(q,gauge,stage):
        nonlocal best,core_seed
        q=tuple(map(int,q))
        if np.any(zeroF.astype(np.int64)@np.asarray(q)):return False
        bad,audit=separate_core(problem,q,exact=True,deadline=time.monotonic()+15)
        if bad is None or bad or audit['status']!='verified':return False
        leaf=compile_leaf(problem,gauge,class_q=q);leaf['metrics']=metrics(leaf);leaf['COPY_quality']=copied_quality(leaf)
        if rank(leaf)>=rank(best):return True
        leaf['verification']=verify_shared_leaf(leaf,deadline=time.monotonic()+20)
        fixed=dict(problem,coefficients=q);leaf['symbolic_unit_audit']=verify_sector_witnesses(fixed,leaf)
        leaf.update(class_product_masks=[],construction='streamed_finite_catalog_folded_trace_polish',
            coefficient_optimization_interface=objective,uniform_linear_recurrence_proved=False,global_minimality_proved=False)
        leaf['class_state_truth_words']=[sum(int(v)<<j for j,v in enumerate(row)) for row in np.asarray(problem['zero_rows']).T]
        best=leaf;core_seed=q;stage['verified_improvement']=rank(leaf)
        print(dict(event='streamed_verified_improvement',modulus=modulus,objective=objective,shared=leaf['metrics'],COPY=leaf['COPY_quality']),flush=True)
        return True
    master.update(w^(1<<j) for w in selected for j in range(g))
    master.update(map(int,np.random.default_rng(384).choice(1<<g,min(512,1<<g),replace=False)))
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('bounded_streamed_folded_trace',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            q=model.addMVar(len(core_seed),lb=-gp.GRB.INFINITY)
            _,initialF,initial_bounds=core_rows(problem,sorted(master))
            model.addMConstr(initialF.astype(float),q,gp.GRB.GREATER_EQUAL,initial_bounds.astype(float))
            model.addMConstr(zeroF.astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
            model.setObjective(0);model.Params.TimeLimit=min(2.,max(.01,deadline-time.monotonic()));model.optimize()
            if model.Status==gp.GRB.INFEASIBLE:raise AssertionError('LP rejected an exact feasible seed')
            stages.append(dict(stage='unbounded_LP_feasibility',numeric_status=int(model.Status),
                exact_seed_full_cube_audit=source_core_audit,source_is_known_feasible=True))
            radius=model.addVar(lb=2 if objective=='COPY' else 0);costs=None
            gauges=list(dict.fromkeys([0]+list(selected)+[w^(1<<j) for w in selected for j in range(g)]))[:maximum_gauges]
            def add_bad(words):
                novel=sorted(set(words)-master)
                if not novel:return False
                master.update(novel);_,F,bounds=core_rows(problem,novel)
                model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float));return True
            def close(phase_end):
                rounds=0
                while time.monotonic()<phase_end:
                    model.Params.TimeLimit=min(1.,max(.01,phase_end-time.monotonic()));model.optimize()
                    if not model.SolCount:return False,rounds
                    bad,audit=separate_core(problem,q.X,deadline=phase_end)
                    if bad is None:return False,rounds
                    if not bad:return True,rounds
                    if not add_bad(bad):return False,rounds
                    rounds+=1
                return False,rounds
            for gauge in gauges:
                if time.monotonic()>=deadline:break
                assert_counted_geometry(problem,gauge)
                if costs is not None:model.remove(costs)
                T,shift=copied_norm_map(g,k,gauge)
                if objective=='shared':shift=np.zeros_like(shift)
                costs=model.addMConstr(np.vstack((T,-T)).astype(float),q,gp.GRB.LESS_EQUAL,np.concatenate((-shift,shift)).astype(float))
                model.update()
                for c in costs.tolist():model.chgCoeff(c,radius,-1.)
                model.setObjective(radius,gp.GRB.MINIMIZE)
                stage=dict(stage='streamed_'+objective+'_norm',gauge=gauge)
                complete,rounds=close(min(deadline,time.monotonic()+8))
                stage.update(full_cube_relaxation_verified=complete,separation_rounds=rounds,master_rows=len(master),numeric_status=int(model.Status))
                if complete:
                    stage['numeric_radius']=float(radius.X);relaxed=q.X.copy()
                    for candidate in common_denominator_candidates(relaxed,zeroF,maximum=4096,denominator_limit=32):
                        consider(candidate,gauge,stage)
                        if time.monotonic()>=deadline:break
                    cap=rank(best)[1]
                    if time.monotonic()<deadline and radius.X<=cap-1+1e-7:
                        q.VType=gp.GRB.INTEGER;q.Start=np.rint(relaxed);radius.VType=gp.GRB.INTEGER
                        radius.UB=cap;radius.Start=cap;model.Params.Method=-1;model.Params.MIPFocus=1
                        complete_integer,integer_rounds=close(min(deadline,time.monotonic()+4))
                        stage.update(integer_numeric_status=int(model.Status),integer_separation_rounds=integer_rounds)
                        if complete_integer:
                            values=q.X
                            if np.max(np.abs(values-np.rint(values)))<=1e-6:consider(np.rint(values),gauge,stage)
                        q.VType=gp.GRB.CONTINUOUS;q.Start=gp.GRB.UNDEFINED;radius.VType=gp.GRB.CONTINUOUS
                        radius.UB=gp.GRB.INFINITY;radius.Start=gp.GRB.UNDEFINED;model.Params.Method=1
                stages.append(stage)
                if rank(best)[1]<=2:break
    report=dict(format='cryptoqubo.streamed-shared-trace-polish.v1',modulus=modulus,objective=objective,
        source_shared_score=(source['variables'],metrics(source)['maxQ'],metrics(source)['nnz'],metrics(source)['L1']),
        folded_variables=g,input_variables=k,baseline_score=baseline,best_certificate=best,best_score=rank(best),
        improved=rank(best)<tuple(baseline),stages=stages,seconds=time.monotonic()-started,
        complete_feature_matrix_allocated=False,maximum_feature_chunk_rows=4096,public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False,global_coefficient_optimality_proved=False,
        scope='One verified finite shared chart, with original zero witnesses retained. Extra arithmetic-valid zeros allowed; no decision about other radices or sections.')
    atomic_json(output,report);print(dict(modulus=modulus,objective=objective,baseline=baseline,best=rank(best)),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,choices=(1024,2048,4096),required=True)
    p.add_argument('--objective',choices=('shared','COPY'),default='shared');p.add_argument('--seconds',type=float,default=110)
    p.add_argument('--maximum-gauges',type=int,default=32);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.modulus,a.output,a.seconds,a.objective,a.maximum_gauges)
