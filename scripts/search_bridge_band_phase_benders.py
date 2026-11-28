"""LP-first all-phase bridge-band synthesis with exact learned label cuts."""
from pathlib import Path
from threading import Timer
import argparse
import copy
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.bridge_count_band import reduction_table,verify_centered_form
from compiler.bridge_band_oracle import BridgeBandOracle,verify_cut
from compiler.bridge_band_phase_master import build
from compiler.bridge_pair_oracle import BridgePairOracle,cut_clause,replay_checkpoint,candidate_other_rows
from compiler.lazy_count_band_master import learn
from compiler.integer_count_range import prepare
from compiler.gapped_count_geometry import subset_cnf
from compiler.zero_chart_dyadic_lift import chart
from scripts.scan_non_dyadic_count_packets import propose
from scripts.certify_affine_root_enumeration import replay_rup
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,verify_shared_leaf_certificate,inverse_leaf_fingerprint


def run(output,modulus,*,pair_mode=False,resume=None,pair_seed=None,seconds=100):
    if(output.exists()or modulus not in(16384,32768)or sha(SHARED_CATALOG)!='d9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh exact current bridge-band query required')
    if not 5<=seconds<=180 or(pair_mode and resume is None):
        raise ValueError('finite source-bound continuation budget required')
    if pair_mode:
        suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
        if(sum(int(s.get('tests',0))for s in suites)<8
           or any(int(s.get(k,0))for s in suites for k in('errors','failures','skipped'))):
            raise ValueError('all exact and licensed pair controls must pass before continuation')
    started=time.monotonic();leaf=compile_shared_inverse_leaf(modulus);payload=leaf['affine_port_lift']
    parent=copy.deepcopy(payload['parent']);parent['verification']=verify_shared_leaf_certificate(parent)
    zeros,columns,_=chart(parent);words=np.asarray(zeros,dtype=np.uint64);n=parent['variables']
    B=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    old=np.column_stack([A@np.asarray(f,dtype=np.int64)//2 for f in payload['forms']])
    rank=BinarySpan(((1<<len(B))-1,*columns,*(bit_column(old[:,j])for j in range(old.shape[1]))))
    if len(rank.basis)!=A.shape[1]+old.shape[1]:raise ValueError('old-state subsets must all remain nonaffine')
    index={int(w):i for i,w in enumerate(words)}
    if any((int(w)^((1<<n)-1))not in index for w in words):raise ValueError('sourcezerochartisnotcomplementclosed')
    comp=np.asarray([index[int(w)^((1<<n)-1)]for w in words],dtype=np.int64)
    master=build(A,old,comp)
    problem=prepare(B)
    proof_name='round2096/geometry.json'if modulus==32768 else'round2102/geometry16384.json'
    proof_path=ROOT/'research_results/compact_campaign_20261001'/proof_name
    saved=json.loads(proof_path.read_bytes())
    if(saved['source_catalog_sha256']!=sha(SHARED_CATALOG)or saved['source_fingerprint']!=inverse_leaf_fingerprint(leaf)
       or saved['parent_fingerprint']!=inverse_leaf_fingerprint(parent)):
        raise ValueError('noncentered pruning requires the exact current parent/count exclusions')
    exclusions=[]
    for gap in(2,3):
        case=next(c for c in saved['cases']if c['gap']==gap)
        if len(case['attempts'])!=1:raise ValueError('direct no-nogood canonical-carry exclusion required')
        geometric=case['attempts'][0]['geometry']
        if geometric['status']!='exact_THIS_gap_ANY2plus_one_root_geometry_excluded':raise ValueError('exact full canonical-carry geometry exclusion required')
        clauses,variables=subset_cnf(problem,old,gap,geometric['encoded_row_indices_in_order'])
        if len(clauses)!=geometric['CNF_clauses']or variables!=geometric['CNF_variables']:raise ValueError('canonical carry proof CNF differs')
        exclusions.append(dict(gap=gap,independent_RUP=replay_rup(clauses,geometric['proof_lines'],variables)))
    report=dict(status='bridge_phase_Benders_running',modulus=modulus,source_catalog_sha256=sha(SHARED_CATALOG),
        source_fingerprint=inverse_leaf_fingerprint(leaf),parent_fingerprint=inverse_leaf_fingerprint(parent),
        complete_parent_rows=len(B),old_states=old.shape[1],all_physical_affine_phases_allowed=True,
        minimum_old_states_retired=3,coefficient_cap_imposed=False,scalar_complement_classification=reduction_table(),
        canonical_geometry_source=proof_name,canonical_geometry_source_sha256=sha(proof_path),
        fresh_canonical_geometry_RUP=exclusions,noncentered_cases_pruned_by_exact_geometry=True,
        master_variables=master['variables'],master_clauses=len(master['clauses']),parameter_variables=master['parameter_variables'],
        cuts=[],survivor=None,proposal=None,catalog_mutated=False,uniform_linear_compiler_proved=False)
    Z=2*B-1;initial_clauses=[]
    if resume is not None:
        resume=resume.resolve();previous=json.loads(resume.read_bytes())
        initial_clauses=replay_checkpoint(Z,master['labels'],previous,report)
        report['cuts']=copy.deepcopy(previous['cuts'])
        report.update(resume=str(resume.relative_to(ROOT)),resume_sha256=sha(resume),
            certified_clauses_reused=len(initial_clauses),CDCL_learned_clauses_restored=False)
    if pair_seed is not None:
        if resume is None:raise ValueError('pair seed requires its source checkpoint')
        pair_seed=pair_seed.resolve();seed=json.loads(pair_seed.read_bytes())
        if(seed['source_checkpoint_sha256']!=sha(resume)
           or any(seed[k]!=report[k]for k in('modulus','source_catalog_sha256','source_fingerprint','parent_fingerprint'))
           or seed['exact_cut']is None):
            raise ValueError('exact two-point seed is not tied to this current source checkpoint')
        proof=seed['exact_cut'];truth=(A@np.asarray(seed['source_phase'])+old[:,seed['source_selected']].sum(axis=1))%2
        kind=seed.get('exact_cut_kind','pair')
        outside=proof['outside_rows']if kind=='forced'else[proof['anchor'],proof['other']]
        if any(truth[i]for i in outside)or any(truth[i]!=1 for i in proof['inside_rows']):
            raise ValueError('pair seed does not reject its source label table')
        record=dict(kind=kind,certificate=proof)
        record['learned_clause']=cut_clause(Z,master['labels'],record)
        initial_clauses.append(record['learned_clause']);report['cuts'].append(record)
        report.update(pair_seed=str(pair_seed.relative_to(ROOT)),pair_seed_sha256=sha(pair_seed))
    report.update(pair_mode=pair_mode,pair_trace=[],initial_exact_clauses=len(initial_clauses))
    atomic_json(output,report)
    import gurobipy as gp
    from pysat.solvers import Solver
    search_start=time.monotonic();deadline=search_start+seconds
    seen={tuple(sorted(c))for c in initial_clauses}
    if len(seen)!=len(initial_clauses):raise ValueError('duplicate initial exact clauses')
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        oracle=BridgeBandOracle(env,2*B-1)
        pair_oracle=BridgePairOracle(env,Z)if pair_mode else None
        try:
            with Solver(name='m22',bootstrap_with=[*master['clauses'],*initial_clauses])as solver:
                def add_exact(record):
                    clause=cut_clause(Z,master['labels'],record)
                    key=tuple(sorted(clause))
                    if key in seen:raise ValueError('exact cut failed to exclude the current master labels')
                    seen.add(key);solver.add_clause(clause)
                    record['learned_clause']=clause;report['cuts'].append(record)
                for iteration in range(2000):
                    report['iterations']=iteration+1
                    left=deadline-time.monotonic()
                    if left<.05:report['status']='bridge_Benders_time_budget_NOT_infeasibility';break
                    timer=Timer(min(2,left),solver.interrupt);timer.start()
                    try:answer=solver.solve_limited(expect_interrupt=True)
                    finally:timer.cancel();solver.clear_interrupt()
                    if answer is None:report['status']='bridge_SAT_master_budget_NOT_infeasibility';break
                    if answer is False:
                        report['status']='bridge_master_UNSAT_requires_fresh_SAT_proof_NOT_yet_exclusion'
                        break
                    assignment={abs(v):int(v>0)for v in solver.get_model()}
                    beta=np.asarray([assignment.get(j+1,0)for j in range(master['parameter_variables'])],dtype=np.int64)
                    truth=np.asarray([assignment.get(label,0)for label in master['labels']],dtype=np.int64)
                    if np.any(master['matrix']@beta%2!=truth)or beta[A.shape[1]:].sum()<3 or np.any(truth!=truth[comp]):
                        raise ValueError('phase master does not match exact labels/selector/complement semantics')
                    report['last_master_candidate']=dict(phase=list(map(int,beta[:A.shape[1]])),
                        selected=list(map(int,np.flatnonzero(beta[A.shape[1]:]))))
                    result=oracle.query(truth,seconds=min(.5,max(.01,deadline-time.monotonic())))
                    if result['status']=='exact_bridge_band_label_cut':
                        add_exact(dict(kind='single',certificate=result['certificate']))
                    elif result['status']=='continuous_bridge_anchor_survivor_NOT_cell':
                        pair_attempts=[];forced_queries=[];forced={};rejected=False
                        if pair_oracle is not None:
                            candidates=candidate_other_rows(Z,truth,result['weights'],result['anchor'],comp)
                            pair_started=time.monotonic()
                            for other in candidates:
                                remaining=deadline-time.monotonic()
                                if remaining<.05:break
                                paired=pair_oracle.query(truth,result['anchor'],other,seconds=min(.5,remaining/2))
                                pair_attempts.append(paired)
                                if paired['certificate']is not None:
                                    proof=paired['certificate']
                                    if truth[proof['anchor']]or truth[proof['other']]or any(truth[i]!=1 for i in proof['inside_rows']):
                                        raise ValueError('learned pair cut does not reject actual master labels')
                                    add_exact(dict(kind='pair',certificate=proof));rejected=True;break
                                for branch in paired['branches']:
                                    if branch['status']=='exact_real_branch_excluded':
                                        forced[other]=branch['certificate']
                                remaining=deadline-time.monotonic()
                                if other in forced and remaining>=.05:
                                    joint=pair_oracle.query_forced(truth,result['anchor'],list(forced.values()),seconds=min(.5,remaining))
                                    forced_queries.append(joint)
                                    if joint['certificate']is not None:
                                        add_exact(dict(kind='forced',certificate=joint['certificate']));rejected=True;break
                                    if joint['status']=='continuous_forced_direction_survivor_NOT_cell':
                                        result['weights']=joint['weights']
                                        result['certified_forced_directions_imposed']=len(forced)
                            report['pair_trace'].append(dict(iteration=iteration+1,attempts=pair_attempts,
                                forced_queries=forced_queries,seconds=time.monotonic()-pair_started,exact_label_cut=rejected))
                        if rejected:
                            atomic_json(output,report)
                            continue
                        w=list(map(int,np.rint(result['weights'])))
                        form=[(6-sum(w))//2,*w]
                        fitted=None
                        if sum(w)%2 or not verify_centered_form(B,truth,form):
                            remaining=deadline-time.monotonic()
                            if remaining>=.1:
                                fitted=learn(B,truth,env,family='bridge',seconds=min(5,remaining),coefficient_cap=None,initial_sides=8)
                                form=fitted['form']
                            else:form=None
                        report['survivor']=dict(phase=list(map(int,beta[:A.shape[1]])),selected=list(map(int,np.flatnonzero(beta[A.shape[1]:]))),
                            oracle=result,integer_recovery=fitted,pair_attempts=pair_attempts,forced_queries=forced_queries)
                        if form is not None:
                            if not verify_centered_form(B,truth,form):raise ValueError('integer bridge failed independent full-care replay')
                            report['proposal']=propose(parent,payload,report['survivor']['selected'],form,(2,3),report['survivor']['phase'],words)
                            report['status']='verified_bridge_proposal_requires_NEW_ambiguous_output_certificate'
                        else:report['status']='bridge_LP_survivor_integer_recovery_unresolved_NOT_infeasibility'
                        break
                    else:
                        report['status']=result['status'];report['unresolved_oracle']=result;break
                    if iteration%20==0:atomic_json(output,report)
                else:report['status']='bridge_Benders_iteration_budget_NOT_infeasibility'
        finally:
            oracle.close()
            if pair_oracle is not None:pair_oracle.close()
    if report['status']=='bridge_master_UNSAT_requires_fresh_SAT_proof_NOT_yet_exclusion'and pair_mode:
        clauses=[*master['clauses'],*(r['learned_clause']for r in report['cuts'])]
        with Solver(name='g4',bootstrap_with=clauses,with_proof=True)as proof_solver:
            timer=Timer(10,proof_solver.interrupt);timer.start()
            try:answer=proof_solver.solve_limited(expect_interrupt=True)
            finally:timer.cancel();proof_solver.clear_interrupt()
            if answer is False:
                from scripts.certify_affine_root_enumeration import explicit_empty_step
                lines=explicit_empty_step(proof_solver.get_proof())
                checked=replay_rup(clauses,lines,master['variables'])
                report.update(status='exact_THIS_parent_ANY3plus_centered_bridge_family_excluded',
                    fresh_master_RUP=checked,proof_lines=lines,proof_CNF_clauses=len(clauses),
                    exact_scope='ANY3+oftheseoldstates,ANYphysicalGF2-affine phase,ANYreal centered(2,3)band on THIS fixed parent. Not all multi-output QUBOs,otherparents,orallwidths.')
    report.update(seconds=time.monotonic()-started,search_seconds=time.monotonic()-search_start,
        exact_label_cuts=len(report['cuts']))
    atomic_json(output,report)
    print('BRIDGE_BENDERS',modulus,report['status'],'cuts',len(report['cuts']),'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--pair-mode',action='store_true');p.add_argument('--resume',type=Path);p.add_argument('--pair-seed',type=Path)
    p.add_argument('--seconds',type=float,default=100)
    a=p.parse_args();run(a.output.resolve(),a.modulus,pair_mode=a.pair_mode,resume=a.resume,pair_seed=a.pair_seed,seconds=a.seconds)
