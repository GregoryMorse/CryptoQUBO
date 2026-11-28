"""Joint small-window parity-table AND quadratic relation synthesis.

Do not freeze one truth table or require every redundant valid word to be
zero. Choose the entire admissible parity family and one-or-more zero output
codes together. Coefficients are continuous and unbounded for feasibility;
integer recovery and exhaustive local audit follow. No leaf is published.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.recognize_promoted_carry_windows import pattern_columns,solve_pattern_parities
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.search_counted_half_state_merges import contracted_case
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def verify_parity_family(table,particular,kernel):
    if type(table) is not int or table<0 or BinarySpan(tuple(kernel)).reduce(table^particular)[0]:
        raise ValueError('parity table is outside the exact affine-compatible kernel family')
    return True


def project_live_parity_family(particular,kernel,live_mask):
    """Quotient absent-pattern choices; preserve ALL live parity functions.

    No constraint uses a parity bit outside the care set. Projecting the
    affine family there and taking an exact independent GF(2) basis avoids
    a binary solver parameter for each of hundreds of absent patterns.
    """
    if any(type(v) is not int or v<0 for v in (particular,live_mask,*kernel)):
        raise ValueError('nonnegative literal parity tables required')
    span=BinarySpan(tuple(k&live_mask for k in kernel))
    basis=tuple(span.basis[p][0] for p in sorted(span.basis,reverse=True))
    return particular&live_mask,basis


def audit_cell(inputs,outputs,q,parity,live_mask,*,conditional=False):
    width=inputs+outputs
    if not 1<=inputs<=11 or outputs not in (1,2,3,4) or any(type(v) is not int for v in q) or sum(map(abs,q))>=2**55:
        raise ValueError('finite literal integer parity cell required')
    bits,F=features(np.arange(1 << width,dtype=np.uint64),width)
    energy=F.astype(np.int64)@np.asarray(q,dtype=np.int64)
    if not conditional and np.any(energy<0):return None
    zero_sets=[]
    for p in range(1 << inputs):
        zero=[]
        for out in range(1 << outputs):
            w=p+(out << inputs);wrong=(out.bit_count()&1)!=(parity >> p & 1)
            if live_mask >> p & 1 and energy[w]<0:return None
            if live_mask >> p & 1 and wrong and energy[w]<1:return None
            if energy[w]==0:zero.append(out)
        if live_mask >> p & 1 and not zero:return None
        zero_sets.append(tuple(zero))
    return dict(status='verified_integer_local_relation',coefficients=tuple(q),
                all_zero_output_words=tuple(zero_sets),assignments=1 << width,
                maxQ=max(map(abs,q)),nnz=sum(bool(v) for v in q),L1=sum(map(abs,q)),
                redundant_same_parity_zeros_allowed=True,conditional_on_parent_zero_domain=conditional,
                global_minimum_integer_energy=int(energy.min()),
                safe_parent_penalty_multiplier=max(1,1-int(energy.min())))


def audit_sparse_conditional_cell(inputs,outputs,q,live_parities,*,required_zero_patterns=None):
    """Exact care graph plus an algebraic global bound, no full-cube matrix.

    Outside the verified parent-zero care domain the relation is unrestricted.
    A termwise negative-coefficient sum is a rigorous global lower bound; it
    need not be the exact minimum. The parent multiplier repairs that domain.
    """
    width=inputs+outputs
    if (not 1<=inputs<=22 or outputs not in (1,2,3,4,5,6) or width>27 or
        len(q)!=width*(width+1)//2+1 or any(type(v) is not int for v in q) or sum(map(abs,q))>=2**50):
        raise ValueError('finite exact conditional sparse-care polynomial required')
    care={}
    for p,f in live_parities:
        if type(p) is not int or not 0<=p<1<<inputs or type(f) is not int or f not in (0,1):
            raise ValueError('literal care pattern/parity required')
        if p in care and care[p]!=f:raise ValueError('inconsistent parity at one physical input')
        care[p]=f
    if not 1<=len(care)<=2048:raise ValueError('bounded nonempty actual parent domain required')
    required=set(care) if required_zero_patterns is None else set(required_zero_patterns)
    if not required<=set(care):raise ValueError('a required zero is outside the actual parent domain')
    ordered=sorted(care);words=[p+(out<<inputs) for p in ordered for out in range(1<<outputs)]
    _,F=features(np.asarray(words,dtype=np.uint64),width)
    energy=(F.astype(np.int64)@np.asarray(q,dtype=np.int64)).reshape(len(ordered),1<<outputs)
    zeros={}
    for row,p in enumerate(ordered):
        if np.any(energy[row]<0):return None
        for out in range(1<<outputs):
            if (out.bit_count()&1)!=care[p] and energy[row,out]<1:return None
        zeros[p]=tuple(out for out in range(1<<outputs) if energy[row,out]==0)
        if not zeros[p] and p in required:return None
    lower=q[-1]+sum(v for v in q[:-1] if v<0)
    return dict(status='verified_integer_conditional_sparse_relation',coefficients=tuple(q),
        zero_output_words_by_live_pattern=zeros,care_assignments_checked=len(words),
        global_integer_energy_lower_bound=lower,termwise_bound_NOT_exact_minimum=True,
        conditional_on_parent_zero_domain=True,safe_parent_penalty_multiplier=max(1,1-lower),
        required_zero_patterns=tuple(sorted(required)),every_parent_pattern_required_zero=required==set(care),
        redundant_same_parity_zeros_allowed=True,maxQ=max(map(abs,q)),
        nnz=sum(bool(v) for v in q),L1=sum(map(abs,q)))


def branch_seed_codes(inputs,outputs,parity):
    """A technology-shaped partial branch seed, NOT a feasible QUBO claim."""
    result=[]
    for p in range(1<<inputs):
        bits=tuple(p>>i&1 for i in range(inputs));code=0
        if outputs>=2:code|=int(sum(bits[:min(3,inputs)])>=min(3,inputs)//2+1)
        if outputs>=3:code|=int(all(bits[:min(2,inputs)]))<<1
        code|=((parity>>p&1)^(code.bit_count()&1))<<(outputs-1)
        result.append(code)
    return tuple(result)


def solve(inputs,outputs,particular,kernel,live_mask,*,seconds=60,checkpoint=None,normalized=False,
          conditional=False,seed_codes=False,initial_codes=None,initial_coefficients=None):
    import gurobipy as gp
    if not 1<=inputs<=11 or outputs not in (1,2,3) or not 1<=seconds<=100:
        raise ValueError('finite local relation bounds required')
    started=time.monotonic();deadline=started+seconds;patterns=1 << inputs;width=inputs+outputs
    words=np.arange(1 << width,dtype=np.uint64);_,F=features(words,width);F=F.astype(float)
    positions=np.asarray([int(w)&(patterns-1) for w in words],dtype=int)
    outparity=np.asarray([(int(w) >> inputs).bit_count()&1 for w in words],dtype=int)
    if not 0<live_mask<1 << patterns:raise ValueError('nonempty finite care domain required')
    live=np.asarray([live_mask >> p & 1 for p in range(patterns)],dtype=bool)
    original_kernel_dimension=len(kernel)
    particular,kernel=project_live_parity_family(particular,kernel,live_mask)
    care=np.flatnonzero(live);care_index=np.full(patterns,-1,dtype=int);care_index[care]=np.arange(len(care))
    if initial_codes is not None:
        initial_codes=tuple(initial_codes)
        if(len(initial_codes)!=patterns or any(type(v)is not int or not 0<=v<1<<outputs for v in initial_codes)
                or any(initial_codes[int(p)].bit_count()%2!=(particular>>int(p)&1)for p in care)):
            raise ValueError('complete start codes with actual particular parity on care required')
    constructive_start=None
    if initial_coefficients is not None:
        initial_coefficients=tuple(initial_coefficients)
        if initial_codes is None:raise ValueError('constructive coefficient start requires explicit zero codes')
        constructive_start=audit_cell(inputs,outputs,initial_coefficients,particular,live_mask,conditional=conditional)
        if constructive_start is None:raise ValueError('constructive start failed complete integer cell audit')
        for p in care:
            if initial_codes[int(p)]not in constructive_start['all_zero_output_words'][int(p)]:
                raise ValueError('constructive start code is not a zero of its polynomial')
    use_seed=seed_codes or initial_codes is not None
    result=dict(format='cryptoqubo.joint-local-parity-relation.v1',inputs=inputs,outputs=outputs,
                live_pattern_mask=live_mask,parity_particular=particular,parity_kernel=tuple(kernel),
                coefficient_bound_used=False,scale_invariant_normalization=normalized,
                status='unresolved',stages=[],integer_cell=None,
                original_parity_kernel_dimension=original_kernel_dimension,
                absent_pattern_parity_directions_projected_out=True,
                live_parity_variables=len(care),conditional_on_parent_zero_domain=conditional,
                branch_seed_is_NOT_a_feasible_upper_bound=bool(use_seed and constructive_start is None),
                constructive_start_integer_verified=constructive_start is not None)
    def save():
        result['seconds']=time.monotonic()-started
        if checkpoint:checkpoint(result)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('joint_small_window_parity_and_quadratic_separator',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.MIPFocus=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            model.Params.PreSOS1BigM=0
            if not normalized:model.Params.SolutionLimit=1
            q=model.addMVar(F.shape[1],lb=-1 if normalized else -gp.GRB.INFINITY,
                           ub=1 if normalized else gp.GRB.INFINITY)
            parity=model.addMVar(len(care),vtype=gp.GRB.BINARY)
            if kernel:
                parameters=model.addMVar(len(kernel),vtype=gp.GRB.BINARY)
                wrap=model.addMVar(len(care),lb=0,ub=(len(kernel)+1)//2,vtype=gp.GRB.INTEGER)
                K=np.asarray([[k >> int(p) & 1 for k in kernel] for p in care],dtype=float)
                model.addConstr(K@parameters+np.asarray([particular >> int(p) & 1 for p in care])==parity+2*wrap)
                if use_seed:parameters.Start=np.zeros(len(kernel));wrap.Start=np.zeros(len(care))
            else:model.addConstr(parity==np.asarray([particular >> int(p) & 1 for p in care]))
            # Every row is nonnegative. Wrong-parity rows in the actual care
            # domain have a gap1;absent input patterns have no semantic demand.
            live_rows=live[positions];model.addConstr((F[live_rows] if conditional else F) @ q>=0)
            if initial_codes is None and seed_codes:initial_codes=branch_seed_codes(inputs,outputs,particular)
            if use_seed:
                parity.Start=np.asarray([particular>>int(p)&1 for p in care],dtype=float)
                model.Params.StartNodeLimit=1
            margin=None
            if normalized:
                margin=model.addMVar(1,lb=0,ub=1,name='positive_scale_invariant_margin')
                mixed=model.addMVar(len(care),lb=0,ub=1)
                model.addConstr(mixed<=parity);model.addConstr(mixed<=margin[0])
                model.addConstr(mixed>=margin[0]-(1-parity))
                model.addConstr((F[live_rows]@q)>=outparity[live_rows,None]@margin+
                                (1-2*outparity[live_rows])*mixed[care_index[positions[live_rows]]])
            else:
                model.addConstr((F[live_rows]@q)>=outparity[live_rows]+(1-2*outparity[live_rows])*parity[care_index[positions[live_rows]]])
            if constructive_start is not None:
                scale=max(map(abs,initial_coefficients))if normalized else 1
                q.Start=np.asarray(initial_coefficients,dtype=float)/scale
                if normalized:
                    margin.Start=np.asarray([1/scale]);mixed.Start=np.asarray([particular>>int(p)&1 for p in care],dtype=float)/scale
            chosen={};scalar_q=q.tolist()
            for p in np.flatnonzero(live):
                local=[]
                for out in range(1 << outputs):
                    word=int(p)+(out << inputs);s=model.addVar(vtype=gp.GRB.BINARY)
                    chosen[word]=s;local.append(s);v=out.bit_count()&1
                    if use_seed:s.Start=float(out==initial_codes[int(p)])
                    model.addConstr(s<=(1-v)-(1-2*v)*parity[int(care_index[p])])
                    row=F[word];idx=np.flatnonzero(row)
                    expression=gp.LinExpr(row[idx].tolist(),[scalar_q[int(i)] for i in idx])
                    if normalized:model.addConstr(expression<=float(row.sum())*(1-s))
                    else:model.addGenConstrIndicator(s,True,expression,gp.GRB.EQUAL,0)
                model.addConstr(gp.quicksum(local)==1)
            model.setObjective(margin[0] if normalized else 0,gp.GRB.MAXIMIZE if normalized else gp.GRB.MINIMIZE)
            if normalized:model.Params.BestObjStop=1e-4
            model.Params.TimeLimit=max(.01,deadline-time.monotonic())
            result.update(model_build_complete=True,quadratic_coefficients=F.shape[1],
                          local_boolean_assignments=len(words),parity_family_parameters=len(kernel),
                          zero_selectors=len(chosen))
            save();model.optimize()
            result['stages'].append(dict(name='joint_normalized_margin_feasibility' if normalized else 'joint_unbounded_feasibility',status=int(model.Status),
                                          solutions=int(model.SolCount),seconds=float(model.Runtime)))
            if model.SolCount:
                if normalized:
                    result['numeric_margin']=float(margin.X[0])
                    if margin.X[0]<=1e-8:
                        result['status']='no_positive_margin_incumbent_NOT_infeasibility';save();return result
                f=sum(int(round(v)) << int(p) for p,v in zip(care,parity.X))
                point=q.X.copy()/(float(margin.X[0]) if normalized else 1)
                try:verify_parity_family(f,particular,kernel)
                except ValueError:
                    result['status']='numeric_parity_family_inconsistent';save();return result
                selected=tuple(word for word,s in chosen.items() if s.X>.5)
                result.update(numeric_parity_table=f,numeric_coefficients=tuple(map(float,point)),
                              selected_local_zero_words=selected,exact_parity_family_membership_verified=True)
                Z=F[list(selected)].astype(np.int64)
                for candidate in common_denominator_candidates(point,Z,maximum=1000000,denominator_limit=1024):
                    if time.monotonic()>=deadline:break
                    verified=audit_cell(inputs,outputs,tuple(candidate),f,live_mask,conditional=conditional)
                    if verified:
                        result.update(status='verified_integer_local_relation',integer_cell=verified);break
            elif model.Status==gp.GRB.INFEASIBLE:result['status']='numeric_local_family_infeasible_NOT_global_leaf_UNSAT'
    save();return result


def run(source_report,output,*,seconds=90,normalized=False,context=None,contexts=(),outputs=2,
        active_source=False,conditional=False,seed_codes=False):
    started=time.monotonic();source=json.loads(source_report.read_text())['source']
    if active_source:
        from scripts.probe_promoted_orbit_parent_band import audited_active_core
        base=audited_active_core(source)
    else:base=contracted_case(source=source)
    g=promoted_geometry(base)
    axes=tuple(i for i,w in enumerate(base['right_weights']) if w)+(base['width'],)
    if len(axes)!=9:raise ValueError('current complete low binary decoder needs nine counted raw coordinates')
    if context is not None:contexts=(*contexts,context)
    if len(set(contexts))!=len(contexts) or len(contexts)>2:raise ValueError('at most two distinct retained contexts')
    for ctx in contexts:
        if ctx in axes or not 0<=ctx<base['width']:
            raise ValueError('context must be an already-counted nonlinear parent state')
        axes=(*axes,ctx)
    patterns=pattern_columns(g['columns'],axes,len(g['words']));target=g['span'].reduce(g['carry'])[0]
    family=solve_pattern_parities(target,patterns,g['span'])
    if family is None:raise AssertionError('complete raw input window unexpectedly cannot represent its carry')
    def checkpoint(data):
        atomic_json(output,dict(data,source=source,input_axes=axes,pattern_family=family,
                               active_source_audited=active_source,
                               public_catalog_mutated=False,uniform_linear_compiler_proved=False))
    result=solve(len(axes),outputs,family['parity_particular'],family['parity_kernel'],
                 sum(int(bool(p)) << i for i,p in enumerate(patterns)),seconds=seconds,checkpoint=checkpoint,
                 normalized=normalized,conditional=conditional,seed_codes=seed_codes)
    checkpoint(result)
    print(dict(status=result['status'],kernel_dimension=len(family['parity_kernel']),seconds=time.monotonic()-started,
               local_metrics={k:result['integer_cell'][k] for k in ('maxQ','nnz','L1')} if result['integer_cell'] else None),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--normalized',action='store_true')
    p.add_argument('--context',type=int)
    p.add_argument('--contexts',default='');p.add_argument('--outputs',type=int,choices=(1,2,3),default=2)
    p.add_argument('--active-source',action='store_true');p.add_argument('--conditional-domain',action='store_true')
    p.add_argument('--seed-codes',action='store_true')
    a=p.parse_args();run(a.source_report,a.output,seconds=a.seconds,normalized=a.normalized,context=a.context,
        contexts=tuple(int(v) for v in a.contexts.split(',') if v),outputs=a.outputs,active_source=a.active_source,
        conditional=a.conditional_domain,seed_codes=a.seed_codes)
