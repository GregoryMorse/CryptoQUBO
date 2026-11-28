"""Unbounded-real ANY feasibility on an exactly equivalent spectator quotient.

No coefficient cap precedes feasibility. Binary witnesses are solver variables,
not QUBO bits. A positive is lifted and independently checked on the full cube.
Numeric negatives and timeouts are not portable infeasibility certificates.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
from collections import defaultdict
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.decoder_spectator_quotient import quotient,lift_candidate,restrict_coefficients
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,shared_leaf_rank
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from scripts.search_threshold_native_frontier import same_decoder
from scripts.search_threshold_native_frontier import load_warm
from scripts.search_dyadic_sat_lp_any import (
    selection_cnf,recover_farkas_conflict,verify_farkas_conflict,verify_rup_proof)
from scripts.probe_small_chart_cube_sat_lp import optimize_until_resolved


def project_exact_conflict(data,proof):
    """Restrict an exact full-cube identity; merge coincident projected rows."""
    reduced={}
    for name in('gap','zero'):
        weights=defaultdict(int)
        for word,weight in zip(proof[name+'_rows'],proof[name+'_weights']):
            weights[int(data['project'][word])]+=weight
        pairs=sorted((w,v)for w,v in weights.items()if v)
        reduced[name+'_rows']=[w for w,v in pairs];reduced[name+'_weights']=[v for w,v in pairs]
    reduced['recovery_method']='exact_spectator_restriction_and_row_merging'
    reduced['strict_integer_contradiction']=verify_farkas_conflict(
        data['features'],(~data['valid']).astype(np.int64),data['features'],reduced)
    return reduced


def projected_warm_conflicts(chart,data,paths):
    if not paths:return [],[]
    warm,bindings=load_warm(chart,paths,preserve_classifiers=False);proofs=[];seen=set()
    for full in [*warm['exact_cube_cuts'],*warm['exact_Farkas_conflicts']]:
        p=project_exact_conflict(data,full);key=tuple(p['zero_rows'])
        if key not in seen:seen.add(key);proofs.append(p)
    return proofs,bindings


def solve(chart,env,*,seconds=30,seed=None,warm_sources=()):
    import gurobipy as gp
    if not .1<=seconds<=120:raise ValueError('bounded reduced ANY budget required')
    started=time.monotonic();data=quotient(chart);F=data['features'];valid=data['valid'];groups=data['groups']
    rows=np.flatnonzero(valid);position={int(w):i for i,w in enumerate(rows)};candidate=None
    conflicts,bindings=projected_warm_conflicts(chart,data,warm_sources)
    with gp.Model('exact_spectator_quotient_ANY',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
        model.Params.TimeLimit=seconds;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
        model.Params.PreSOS1BigM=0;model.Params.MIPFocus=1
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        selected=model.addMVar(len(rows),vtype=gp.GRB.BINARY)
        model.addMConstr(F.astype(float),q,'>',(~valid).astype(float))
        model.addConstr(F[rows].astype(float)@q+selected>=1)
        variables=q.tolist()
        for i,w in enumerate(rows):
            expression=gp.LinExpr(F[w].astype(float).tolist(),variables)
            model.addGenConstrIndicator(selected[i].item(),True,expression,gp.GRB.EQUAL,0)
        for group in groups:model.addConstr(selected[[position[w]for w in group]].sum()>=1)
        for p in conflicts:
            model.addConstr(selected[[position[w]for w in p['zero_rows']]].sum()<=len(p['zero_rows'])-1)
        if seed is not None:
            verify_shared_leaf(seed)
            if not same_decoder(seed,chart):raise ValueError('seed belongs to a different decoder')
            values=restrict_coefficients(seed['coefficients'],chart['variables'],data['proof']['kept_axes'])
            # Restriction may remove unnecessary energy terms. The fiber
            # theorem, not equality with the old polynomial, justifies it.
            lift_candidate(chart,values,data['proof']['spectator_axes'])
            q.Start=np.asarray(values);selected.Start=(F[rows]@np.asarray(values)==0).astype(float)
        model.setObjective(0);model.optimize()
        care=[]
        if model.SolCount:
            care=rows[selected.X>.5].tolist()
            for point in common_denominator_candidates(q.X,F[care],maximum=10**7,denominator_limit=4096):
                try:candidate=lift_candidate(chart,list(point),data['proof']['spectator_axes'])
                except ValueError:continue
                if np.any(F[care]@np.asarray(point,dtype=np.int64)):candidate=None;continue
                break
        record=dict(status='independently_integer_verified_spectator_quotient_leaf'if candidate else
            'unresolved_or_numeric_negative_NOT_portable_infeasibility',chart=chart,
            quotient_proof=data['proof'],candidate=candidate,reduced_required_zero_words=care,
            numeric_status=int(model.Status),numeric_solutions=int(model.SolCount),runtime=float(model.Runtime),
            node_count=float(model.NodeCount),reduced_valid_selectors=len(rows),
            coefficient_cap_before_feasibility=False,solver_witness_selectors_are_NOT_QUBO_auxiliaries=True,
            public_catalog_mutated=False,seconds=time.monotonic()-started)
        if conflicts:record.update(exact_Farkas_conflicts=conflicts,verified_warm_source_bindings=bindings)
    return record


def solve_sat_lp(chart,env,*,seconds=60,maximum_lps=5000,warm_sources=()):
    import gurobipy as gp
    from pysat.solvers import Solver
    if not 1<=seconds<=120 or not 1<=maximum_lps<=10000:raise ValueError('bounded reduced SAT-LP budget required')
    started=time.monotonic();deadline=started+seconds;data=quotient(chart)
    F=data['features'];valid=data['valid'];groups=data['groups'];bounds=(~valid).astype(np.int64)
    selectors,clauses=selection_cnf(groups);conflicts,bindings=projected_warm_conflicts(chart,data,warm_sources)
    for p in conflicts:p['learned_clause']=[-selectors[w]for w in p['zero_rows']]
    initial_count=len(conflicts);candidate=None;care=[];lines=[];iterations=0;reason='deadline';status='unresolved_NOT_infeasibility'
    lp_seconds=certificate_seconds=0.;numeric_status=None
    preferred=set(map(int,data['project'][chart.get('mapped_source_zero_words',[])]))
    with Solver(name='g4',bootstrap_with=clauses+[p['learned_clause']for p in conflicts],with_proof=True)as master,\
            gp.Model('spectator_reduced_full_cube_SAT_LP',env=env)as model:
        master.set_phases([v if w in preferred else -v for w,v in selectors.items()])
        model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=.8
        model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        gaps=model.addMConstr(F.astype(float),q,'>',bounds.astype(float))
        selected=np.asarray([g[0]for g in groups],dtype=np.int64)
        eq=model.addMConstr(F[selected].astype(float),q,'=',np.zeros(len(groups)))
        model.setObjective(0);model.update();eqs=eq.tolist();qs=q.tolist()
        while time.monotonic()<deadline and iterations<maximum_lps:
            master.conf_budget(10000);answer=master.solve_limited()
            if answer is None:continue
            if answer is False:
                lines=master.get_proof()or[]
                # Glucose can return no lines for a contradiction already
                # present at level zero. Append the empty clause ONLY as a
                # candidate proof step; the independent checker must accept it.
                if not lines or lines[-1].strip()!='0':lines.append('0')
                try:verify_rup_proof(clauses+[p['learned_clause']for p in conflicts],lines)
                except ValueError:reason='SAT_UNSAT_without_independent_RUP_NOT_a_proof';break
                status='exact_ANY_infeasible_for_fixed_decoder_via_spectator_quotient';reason='exact_RUP';break
            positive={v for v in master.get_model()if v>0}
            chosen=np.asarray([next(w for w in g if selectors[w]in positive)for g in groups],dtype=np.int64)
            for i in np.flatnonzero(chosen!=selected):
                before,after=F[selected[i]],F[chosen[i]]
                for j in np.flatnonzero(before!=after):model.chgCoeff(eqs[i],qs[j],float(after[j]))
            selected=chosen;t=time.monotonic();optimize_until_resolved(model,deadline)
            lp_seconds+=time.monotonic()-t;iterations+=1;numeric_status=int(model.Status)
            if model.Status==gp.GRB.INFEASIBLE:
                t=time.monotonic()
                proof=recover_farkas_conflict(F,bounds,F,selected,gaps.FarkasDual,eq.FarkasDual,
                    kernel_support_limit=128,kernel_feature_limit=128)
                certificate_seconds+=time.monotonic()-t
                if proof is None:reason='unrecovered_numeric_ray_NOT_a_cut';break
                proof['learned_clause']=[-selectors[w]for w in proof['zero_rows']]
                conflicts.append(proof);master.add_clause(proof['learned_clause'])
            elif model.SolCount:
                for point in common_denominator_candidates(q.X,F[selected],maximum=10**7,denominator_limit=4096):
                    try:candidate=lift_candidate(chart,list(point),data['proof']['spectator_axes'])
                    except ValueError:continue
                    if np.any(F[selected]@np.asarray(point)):candidate=None;continue
                    care=selected.tolist();break
                status='independently_integer_verified_spectator_quotient_leaf'if candidate else'unresolved_NOT_infeasibility'
                reason='integer_verified'if candidate else'numeric_positive_without_integer_recovery';break
            else:reason='unresolved_LP_status_NOT_infeasibility';break
        else:reason='LP_budget'if iterations>=maximum_lps else'deadline'
    return dict(engine='sat_lp',status=status,stop_reason=reason,chart=chart,quotient_proof=data['proof'],candidate=candidate,
        reduced_required_zero_words=care,exact_Farkas_conflicts=conflicts,SAT_proof_RUP_lines=lines,
        verified_warm_source_bindings=bindings,initial_projected_conflicts=initial_count,LPs_solved=iterations,
        LP_seconds=lp_seconds,certificate_seconds=certificate_seconds,numeric_status=numeric_status,numeric_solutions=int(candidate is not None),
        runtime=time.monotonic()-started,coefficient_cap_before_feasibility=False,global_minimality_proved=False,
        public_catalog_mutated=False,seconds=time.monotonic()-started)


def replay_record(record):
    chart=record['chart'];data=quotient(chart)
    if data['proof']!=record['quotient_proof']:raise ValueError('spectator quotient proof changed')
    selectors,clauses=selection_cnf(data['groups'])
    for p in record.get('exact_Farkas_conflicts',[]):
        value=verify_farkas_conflict(data['features'],(~data['valid']).astype(np.int64),data['features'],p)
        clause=[-selectors[w]for w in p['zero_rows']]
        if value!=p['strict_integer_contradiction']:raise ValueError('reduced exact conflict changed')
        if record.get('engine')=='sat_lp'and p['learned_clause']!=clause:raise ValueError('reduced selector clause changed')
        clauses.append(clause)
    negative=record['status']=='exact_ANY_infeasible_for_fixed_decoder_via_spectator_quotient'
    if negative:
        if record.get('engine')!='sat_lp'or record['candidate']is not None:raise ValueError('invalid scoped negative claim')
        verify_rup_proof(clauses,record['SAT_proof_RUP_lines'])
    point=record['candidate']
    if point is not None:
        expected=lift_candidate(chart,point['spectator_cell_coefficients'],data['proof']['spectator_axes'])
        if inverse_leaf_fingerprint(expected)!=inverse_leaf_fingerprint(point):raise ValueError('spectator lift changed')
        care=record['reduced_required_zero_words'];energy=data['features']@np.asarray(point['spectator_cell_coefficients'])
        if any(w<0 or w>=len(energy)or energy[w]for w in care):raise ValueError('reduced selected witnesses changed')
    return dict(exact_quotient_verified=True,integer_full_cube_positive=point is not None,exact_scoped_ANY_negative=negative,
        global_infeasibility_NOT_claimed=True)


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('spectator source changed')
    source=json.loads(raw);chart=source['source_parent']if report['source_parent_mode']else source['records'][report['source_record_index']]['chart']
    if chart!=report['records'][0]['chart']:raise ValueError('spectator source chart changed')
    for ref in report['records'][0].get('verified_warm_source_bindings',[]):
        warm_raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
        if hashlib.sha256(warm_raw).hexdigest()!=ref['sha256']:raise ValueError('projected warm source changed')
    return replay_record(report['records'][0])


def run(source,output,*,index=0,seconds=30,parent=False,method='indicator',warm_sources=()):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable spectator experiment required')
    raw=source.read_bytes();data=json.loads(raw);chart=data['source_parent']if parent else data['records'][index]['chart']
    if method not in('indicator','sat_lp'):raise ValueError('reviewed reduced solver required')
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=(solve_sat_lp(chart,env,seconds=seconds,warm_sources=warm_sources)if method=='sat_lp'else
            solve(chart,env,seconds=seconds,seed=chart if parent else None,warm_sources=warm_sources))
    report=dict(format='cryptoqubo.exact-spectator-quotient-ANY.v1',status='finite_spectator_quotient_ANY_complete',
        source=dict(path=source.as_posix(),sha256=hashlib.sha256(raw).hexdigest()),source_parent_mode=parent,
        source_record_index=index,records=[result],verified_candidate_parent_portfolio=(
            [data['source_parent']]if parent else data.get('verified_candidate_parent_portfolio',[])),
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    report['independent_replay']=replay(report);atomic_json(output,report)
    print('SPECTATOR_ANY',result['quotient_proof'],result['status'],
        None if result['candidate']is None else shared_leaf_rank(result['candidate']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--index',type=int,default=0)
    p.add_argument('--seconds',type=float,default=30);p.add_argument('--source-parent',action='store_true')
    p.add_argument('--method',choices=('indicator','sat_lp'),default='indicator')
    p.add_argument('--warm-sources',type=Path,nargs='*',default=[])
    a=p.parse_args();run(a.source,a.output,index=a.index,seconds=a.seconds,parent=a.source_parent,
        method=a.method,warm_sources=a.warm_sources)
