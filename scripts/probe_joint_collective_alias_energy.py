"""Choose the eight witnessed alias pairs jointly with REAL QUBO coefficients.

Selectors are search variables, never physical auxiliaries. Minimize selected
valid-word energies from the verified OLD primal point. Zero is the feasibility
target, not a maxQ optimization. A finite coefficient guard and timeouts prove
no general impossibility. Every proposed chart gets exact/master replay and a
separate full-cube real/integer feasibility probe before any positive claim.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.polish_promoted_carry_core import copy_objective_shift
from scripts.search_routed_copy_inverse_leaf import rows,HalfCubeOracle
from scripts.search_collective_alias_cube_benders import restore_exact_cuts,cube_clause
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction,replay_farkas
from scripts.probe_collective_alias_chart import check_prefix_chart,run as probe_chart
from scripts.verify_collective_alias_benders import run as verify_master


def install_energy_choices(model,q,groups,pair_rows,seed,*,warm_choices=None):
    import gurobipy as gp
    flat=q.tolist();selectors={};energies=[]
    for group_index,(group,options) in enumerate(zip(groups,pair_rows)):
        if len(group)!=len(options) or not group:raise ValueError('aligned nonempty selector pair domains required')
        energy=model.addVar(lb=0,name='chosen_energy_'+str(len(energies)));energies.append(energy)
        old_values=[]
        for selector_id,option in zip(group,options):
            v=model.addVar(vtype=gp.GRB.BINARY,name='alias_'+str(selector_id));selectors[selector_id]=v
            values=[]
            for row in option:
                values.append(float(np.asarray(row,dtype=float)@np.asarray(seed,dtype=float)))
                indices=np.flatnonzero(row);expression=gp.LinExpr([float(row[i]) for i in indices],[flat[int(i)] for i in indices])
                model.addGenConstrIndicator(v,True,expression==energy)
            if max(values)-min(values)>1e-7 or min(values)<-1e-8:raise ValueError('source primal does not give nonnegative paired energies')
            old_values.append(max(0.,sum(values)/len(values)))
        chosen=int(np.argmin(old_values)) if warm_choices is None else warm_choices[group_index]
        if type(chosen) is not int or not 0<=chosen<len(group):raise ValueError('bounded warm choice required')
        energy.Start=old_values[chosen]
        for index,selector_id in enumerate(group):selectors[selector_id].Start=int(index==chosen)
        model.addConstr(gp.quicksum(selectors[v] for v in group)==1)
    model.setObjective(gp.quicksum(energies));return selectors,energies


def run(source,face_proof,direction,crossings,master,seed_obstruction,output,*,seconds=90,coefficient_guard=256,full_cube_lazy=False,known_audit=None,escape_primal=None,conditional_filter=None):
    import gurobipy as gp
    if not 30<=seconds<=150 or not 32<=coefficient_guard<=1024:raise ValueError('finite joint discovery budget required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(master.read_text());face=json.loads(face_proof.read_text())
    if data['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest():raise ValueError('different frozen face')
    saved=json.loads(source.read_text())
    if face['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('different frozen source')
    base=audited_active_core(saved['shared_leaf'],deadline=deadline);n=base['width'];mask=(1<<n)-1
    old=set(base['selected']);affected={w for a in data['representatives'] for w in (a,mask^a)};fixed=old-affected
    variables={}
    for domain,group in zip(data['domains'],data['selector_groups']):
        for w,v in zip(domain,group):variables[w]=variables[mask^w]=v
    cuts=restore_exact_cuts(data,base,fixed,variables,resume=master,seed_obstructions=[seed_obstruction])
    pair_rows=[[features((w,mask^w),n)[1].astype(np.int64) for w in domain] for domain in data['domains']]
    warm=np.asarray(base['seed'],dtype=float);escape_audit=None;conditional_cuts=[]
    _,released_features=features(sorted(affected),n)
    if escape_primal is not None:
        if not full_cube_lazy:raise ValueError('escape experiments require full-cube separation')
        primal=json.loads(escape_primal.read_text());num=primal['numerator_coefficients'];den=primal['denominator']
        if (primal['status']!='verified_partial_escape_primal_NOT_complete_leaf' or den!=16
                or primal['source_face_sha256']!=data['source_face_sha256'] or len(num)!=len(warm)
                or any(type(v) is not int for v in num) or set(primal['released_words'])!=affected
                or set(primal['retained_zero_words'])!=fixed):raise ValueError('different exact escape primal')
        bad,escape_audit=HalfCubeOracle(base).scan(num,exact=True,deadline=deadline)
        _,kept_features=features(sorted(fixed),n)
        if (bad is None or bad or escape_audit['status']!='verified' or escape_audit['minimum_invalid_energy']<den
                or np.any(kept_features.astype(np.int64)@np.asarray(num,dtype=np.int64))
                or np.min(released_features.astype(np.int64)@np.asarray(num,dtype=np.int64))<den):
            raise ValueError('escape primal full-cube/retained-zero/strict-release audit failed')
        warm=np.asarray(num,dtype=float)/den
        if np.max(np.abs(warm+copy_objective_shift(base)))>coefficient_guard+1e-8:
            raise ValueError('finite coefficient guard excludes the verified warm primal')
    if conditional_filter is not None:
        if escape_primal is None:raise ValueError('conditional cuts require explicit positive-release constraints')
        filtered=json.loads(conditional_filter.read_text())
        if (filtered['source_master_sha256']!=hashlib.sha256(master.read_bytes()).hexdigest()
                or filtered['source_face_sha256']!=data['source_face_sha256']
                or set(filtered['positive_word_context'])!=affected or set(filtered['fixed_zero_words'])!=fixed):
            raise ValueError('different conditional filter context')
        for record in filtered['records']:
            if record['proof'] is None:continue
            w=record['word'];v=record['selector'];group=record['group']
            if w not in data['domains'][group] or variables.get(w)!=v:raise ValueError('conditional selector changed')
            context_case=dict(base,selected=tuple(sorted(fixed|{w,mask^w})))
            replay_farkas(context_case,record['proof'],positive_words=affected)
            unknown={a for a,weight in record['proof']['zero_word_weights'] if weight and a not in fixed}
            if not unknown or not unknown<={w,mask^w} or record['conditional_clause']!=[-v]:raise ValueError('nonunit conditional cut')
            conditional_cuts.append([-v])
    from pysat.solvers import Solver
    with Solver(name='g4',bootstrap_with=data['initial_clauses']+[c['clause'] for c in cuts]+conditional_cuts) as sat:
        if not sat.solve():raise ValueError('joint probe needs a surviving selector start; exact RUP closeout required instead')
        warm_choices=[];assumptions=[]
        for group,options in zip(data['selector_groups'],pair_rows):
            ordered=sorted(range(len(group)),key=lambda i:(float(options[i][0]@warm),i))
            chosen=next((i for i in ordered if sat.solve(assumptions=assumptions+[group[i]])),None)
            if chosen is None:raise ValueError('no valid greedy SAT warm extension')
            warm_choices.append(chosen);assumptions.append(group[chosen])
    known=set(base['selected'])|set(variables)
    known.update(w^(1<<i) for w in tuple(known) for i in range(n))
    if known_audit is not None:
        previous=json.loads(known_audit.read_text());extra=list(previous.get('numeric_bad_words') or [])
        extra.extend(w for event in previous.get('callback_records',[]) for w in (event.get('bad_words') or []))
        if any(type(w) is not int or not 0<=w<=mask for w in extra):raise ValueError('bounded exact semantic row indices required')
        known.update(extra)
    _,Z=features(sorted(fixed),n);_,F,h=rows(base,sorted(known));shift=copy_objective_shift(base)
    records=[];callback_records=[];report=dict(format='cryptoqubo.joint-collective-alias-energy.v1',status='joint_real_search',
        source_face_sha256=data['source_face_sha256'],coefficient_guard=coefficient_guard,
        selectors=len(set(variables.values())),semantic_groups=len(data['domains']),known_inequality_words=len(known),
        real_coefficients=Z.shape[1],records=records,public_catalog_mutated=False,
        full_cube_lazy_requested=bool(full_cube_lazy),callback_records=callback_records,
        strict_release_required=escape_primal is not None,escape_primal=escape_primal.as_posix() if escape_primal else None,
        exact_escape_primal_audit=escape_audit,conditional_unit_cuts=len(conditional_cuts),
        warm_selected_energy=sum(float(options[index][0]@warm) for options,index in zip(pair_rows,warm_choices)),
        negative_scope='finite guarded joint model ONLY;timeouts and numeric infeasibility are not global proofs',
        uniform_linear_compiler_NOT_claimed=True)
    def save():report.update(seconds=time.monotonic()-started);atomic_json(output,report)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('eight_semantic_alias_groups_real_coefficients',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1
            model.Params.BestObjStop=1e-7
            q=model.addMVar(Z.shape[1],lb=-coefficient_guard-shift,ub=coefficient_guard-shift)
            model.addConstr(Z.astype(float)@q==0);model.addConstr(F.astype(float)@q>=h.astype(float))
            if escape_primal is not None:model.addConstr(released_features.astype(float)@q>=np.ones(len(affected)))
            selectors,_energies=install_energy_choices(model,q,data['selector_groups'],pair_rows,warm,warm_choices=warm_choices)
            q.Start=warm
            def add_clause(clause):model.addConstr(gp.quicksum(selectors[-v] for v in clause)<=len(clause)-1)
            for cut in cuts:add_clause(cut['clause'])
            for clause in conditional_cuts:add_clause(clause)
            checker=HalfCubeOracle(base) if full_cube_lazy else None;flat=q.tolist()
            def callback(active,where):
                if where!=gp.GRB.Callback.MIPSOL:return
                try:
                    point=np.asarray(active.cbGetSolution(flat),dtype=float)
                    bad,audit=checker.scan(point,deadline=min(deadline-12,time.monotonic()+6))
                    event=dict(numeric_objective=float(active.cbGet(gp.GRB.Callback.MIPSOL_OBJ)),audit=audit,
                        bad_words=bad,numeric_coefficients=point.tolist(),NOT_an_integer_certificate=True)
                    callback_records.append(event);save()
                    if bad is None:
                        report['callback_unresolved']=True;active.terminate();return
                    if bad:
                        _,extra,bounds=rows(base,bad)
                        for row,bound in zip(extra,bounds):
                            indices=np.flatnonzero(row)
                            expression=gp.LinExpr([float(row[i]) for i in indices],[flat[int(i)] for i in indices])
                            active.cbLazy(expression>=int(bound))
                    if len(callback_records)>=24:report['callback_finite_limit']=True;active.terminate()
                except Exception as exc:
                    report['callback_error']=repr(exc);save();active.terminate()
            if full_cube_lazy:model.Params.LazyConstraints=1
            for iteration in range(3):
                remaining=deadline-time.monotonic()
                if remaining<16:report['status']='deadline';break
                model.Params.TimeLimit=min(45,remaining-15)
                if full_cube_lazy:model.optimize(callback)
                else:model.optimize()
                row=dict(iteration=iteration,numeric_status=int(model.Status),solutions=int(model.SolCount),
                    nodes=float(model.NodeCount),numeric_lower_bound=float(model.ObjBound) if np.isfinite(model.ObjBound) else None)
                records.append(row)
                if not model.SolCount:report['status']='joint_search_unresolved_no_incumbent';save();break
                row['numeric_selected_energy']=float(model.ObjVal)
                chosen=[]
                for domain,group in zip(data['domains'],data['selector_groups']):
                    options=[w for w,v in zip(domain,group) if selectors[v].X>.5]
                    if len(options)!=1:raise ValueError('joint incumbent has no unique semantic option')
                    chosen.append(options[0])
                point=q.X.copy();pair_values=[]
                for options,word,domain in zip(pair_rows,chosen,data['domains']):
                    pair_values.append((options[domain.index(word)]@point).tolist())
                row['numeric_incumbent']=dict(coefficients=point.tolist(),chosen_words=chosen,
                    pair_energies=pair_values,NOT_a_QUBO_or_feasibility_certificate=True)
                save()
                if model.ObjVal>1e-6:report['status']='joint_search_unresolved_positive_incumbent';break
                chart=tuple(sorted(fixed|{w for a in chosen for w in (a,mask^a)}));check_prefix_chart(base,chart)
                proof=find_parity_cube_obstruction(dict(base,selected=chart),maximum_width=25,
                    maximum_triples=2100000,origins=tuple(w for w in chart if w not in old),require_all_invalid=False)
                if proof is not None:
                    clause=cube_clause(dict(base,selected=chart),proof,fixed,variables);cuts.append(dict(proof=proof,clause=clause))
                    add_clause(clause);row['exact_cube_cut']=clause;save();continue
                proposed=dict(data,status='native_cube_survivor_NOT_QUBO_feasibility',cuts=cuts,
                    chosen_words=chosen,selected_zero_words=chart,changed_old_words=sorted(affected),
                    proposal_rule='joint_selected_alias_energy',numeric_joint_coefficients=q.X.tolist())
                chart_path=output.with_name('joint_chart.master.json');proof_path=output.with_name('joint_chart.proof.json')
                atomic_json(chart_path,proposed);verify_master(chart_path,face_proof,direction,crossings,proof_path)
                row['joint_chart']=chart_path.as_posix();save()
                remaining=deadline-time.monotonic()
                if remaining<11:report['status']='deadline_before_independent_real_oracle';break
                phase_path=output.with_name('joint_chart.phase.json')
                tested=probe_chart(source,face_proof,direction,crossings,phase_path,chart_report=chart_path,
                    alias_energy=True,seconds=min(30,remaining-1))
                row['independent_phase']=phase_path.as_posix();row['independent_phase_status']=tested['status']
                report['status']=tested['status'];save();break
    save();print({k:report[k] for k in ('status','seconds','selectors','semantic_groups','known_inequality_words')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','face-proof','direction','crossings','master','seed-obstruction','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--coefficient-guard',type=int,default=256)
    p.add_argument('--full-cube-lazy',action='store_true');p.add_argument('--known-audit',type=Path)
    p.add_argument('--escape-primal',type=Path);p.add_argument('--conditional-filter',type=Path);a=p.parse_args()
    run(a.source,a.face_proof,a.direction,a.crossings,a.master,a.seed_obstruction,a.output,
        seconds=a.seconds,coefficient_guard=a.coefficient_guard,full_cube_lazy=a.full_cube_lazy,known_audit=a.known_audit,
        escape_primal=a.escape_primal,conditional_filter=a.conditional_filter)
