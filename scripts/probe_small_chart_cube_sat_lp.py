"""Exact parity-cube/SAT-LP ANY search on a full native decoder chart.

All cube words and all unit representatives are retained. Reuses the existing
quadratic cube identity, signed integer Farkas checker and RUP verifier.
No Sidon condition, coefficient envelope, phase/domain restriction or new
physical bit. A timeout or unrecovered numeric ray is never infeasibility.
"""
from pathlib import Path
import argparse,copy,hashlib,json,sys,time
from contextlib import nullcontext
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_small_NAE_merge_charts import cube,integer_candidate,chart_for_new_separator
from scripts.generate_dyadic_parity_cube_cuts import cube_completion
from scripts.search_dyadic_sat_lp_any import (
    selection_cnf,recover_farkas_conflict,verify_farkas_conflict,verify_rup_proof)
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.audit_partial_alias_candidate import gray_audit


def context(chart):
    _,F,X,valid=cube(chart);F=F.astype(np.int64);words=np.flatnonzero(valid)
    if not len(words)or len(words)>2048:raise ValueError('bounded nonempty valid-word inventory required')
    groups=[np.flatnonzero(valid&(X==a)).tolist()for a in sorted(set(X[valid]))]
    variables,clauses=selection_cnf(groups)
    if len(variables)>4096:raise ValueError('finite RUP literal guard exceeded')
    digest=hashlib.sha256(F.tobytes()+valid.tobytes()+json.dumps(groups).encode()).hexdigest()
    return F,valid,words,groups,variables,clauses,digest


def generate_cubes(chart,*,seconds=4,maximum=4096,maximum_candidates=500000):
    if not 0<=maximum<=20000 or not 1<=maximum_candidates<=2000000 or not .1<=seconds<=15:
        raise ValueError('bounded cube census required')
    started=time.monotonic();F,valid,words,groups,variables,_,_=context(chart)
    bounds=(~valid).astype(np.int64);labels=np.full(len(F),-1,dtype=np.int64)
    for i,g in enumerate(groups):labels[g]=i
    first,second=np.triu_indices(len(words),1);diff=words[first]^words[second]
    order=np.argsort(diff,kind='stable');first=first[order];second=second[order];diff=diff[order]
    boundaries=np.r_[0,np.flatnonzero(diff[1:]!=diff[:-1])+1,len(diff)]
    cuts=[];seen=set();checked=0;complete=True
    if not maximum:return [],dict(complete_eligibility_census=False,quartets_examined=0,exact_cuts=0)
    for begin,end in zip(boundaries[:-1],boundaries[1:]):
        if len(cuts)>=maximum or checked>=maximum_candidates or time.monotonic()-started>=seconds:
            complete=False;break
        if end-begin<2:continue
        left,right=np.triu_indices(end-begin,1)
        a,b=first[begin+left],second[begin+left];c,d=first[begin+right],second[begin+right]
        keep=b<c;a,b,c,d=(x[keep]for x in(a,b,c,d))
        for indices in zip(a,b,c,d):
            checked+=1
            if len(cuts)>=maximum or checked>maximum_candidates or time.monotonic()-started>=seconds:
                complete=False;break
            zero=[int(words[i])for i in indices]
            if len({int(labels[w])for w in zero})<4:continue
            completion=cube_completion(zero)
            if completion is None or all(valid[w]for w in completion):continue
            key=tuple(zero)
            if key in seen:continue
            proof=dict(zero_rows=zero,zero_weights=[-1]*4,gap_rows=list(completion),gap_weights=[1]*4,
                recovery_method='exact_disjoint_native_block_parity_cube')
            proof['strict_integer_contradiction']=verify_farkas_conflict(F,bounds,F,proof)
            proof['learned_clause']=[-variables[w]for w in zero]
            cuts.append(proof);seen.add(key)
        if not complete:break
    return cuts,dict(complete_eligibility_census=complete,quartets_examined=checked,exact_cuts=len(cuts),
        seconds=time.monotonic()-started,Sidon_condition_imposed=False)


def replay(record):
    chart=record['chart'];F,valid,_,groups,variables,clauses,digest=context(chart)
    if record['context_sha256']!=digest:raise ValueError('native full-cube context changed')
    bounds=(~valid).astype(np.int64)
    for proof in [*record['exact_cube_cuts'],*record['exact_Farkas_conflicts']]:
        value=verify_farkas_conflict(F,bounds,F,proof)
        expected=[-variables[w]for w in proof['zero_rows']]
        if value!=proof['strict_integer_contradiction']or proof['learned_clause']!=expected:
            raise ValueError('exact conflict or selector clause changed')
        clauses.append(expected)
    classifier=record.get('threshold_selector_grammar')
    if classifier is not None:
        from compiler.fiber_threshold_classes import compile_fiber_classes,verify_classifier_conflict
        rebuilt=compile_fiber_classes(groups,chart['variables'])
        if classifier!=rebuilt:raise ValueError('local response-selector grammar changed')
        for proof in record['exact_classifier_conflicts']:
            verify_classifier_conflict(classifier['classes'],proof,variables);clauses.append(proof['learned_clause'])
    elif record.get('exact_classifier_conflicts'):
        raise ValueError('classifier cuts lack their WLOG selector grammar')
    preferences=record.get('quadratic_preference_grammar')
    if preferences is not None:
        from compiler.fiber_response_preferences import compile_preferences,verify_preference_conflict
        if preferences!=compile_preferences(groups,chart['variables']):
            raise ValueError('quadratic preference grammar changed')
        for proof in record['exact_preference_conflicts']:
            verify_preference_conflict(preferences,proof,variables);clauses.append(proof['learned_clause'])
    elif record.get('exact_preference_conflicts'):
        raise ValueError('preference cuts lack their WLOG selector grammar')
    negative=record['status']in('exact_ANY_infeasible_for_this_full_decoder_chart',
        'exact_ANY_chart_infeasible_via_threshold_selector_grammar',
        'exact_ANY_chart_infeasible_via_quadratic_response_preferences')
    if negative:verify_rup_proof(clauses,record['SAT_proof_RUP_lines'])
    if record.get('candidate')is not None:
        point=record['candidate']
        for key in ('modulus','variables','left_offset','right_offset','left_weights','right_weights'):
            actual,wanted=point[key],chart[key]
            if isinstance(wanted,(list,tuple)):actual,wanted=list(actual),list(wanted)
            if actual!=wanted:raise ValueError('ANY positive decoder differs from the searched chart')
        audit=gray_audit(point)
        if audit['all_zero_words']!=point['verification']['all_zero_words']:
            raise ValueError('independent positive cube audit differs')
        if 'selected_ANY_zero_words'in record:
            selected=record['selected_ANY_zero_words']
            if (selected is None or len(selected)!=len(groups)or len(set(selected))!=len(selected)or
                    any(len(set(selected)&set(g))!=1 for g in groups)or
                    not set(selected)<=set(audit['all_zero_words'])or
                    point['mapped_source_zero_words']!=sorted(selected)):
                raise ValueError('selected ANY zero witnesses changed')
    return dict(exact_cubes_replayed=len(record['exact_cube_cuts']),
        exact_LP_conflicts_replayed=len(record['exact_Farkas_conflicts']),
        exact_classifier_conflicts_replayed=len(record.get('exact_classifier_conflicts',[])),
        exact_preference_conflicts_replayed=len(record.get('exact_preference_conflicts',[])),
        scoped_negative_verified=negative,complete_positive_verified=record.get('candidate')is not None)


def optimize_until_resolved(model,deadline,*,initial=1,maximum=8):
    """Continue the SAME LP after a slice timeout; never infer infeasibility.

    Optimization retains its model/basis and chosen witness section. The
    finite overall deadline, thread limit and outer cgroup remain in force.
    This is not a new SAT proposal or a restart of the experiment.
    """
    if not .1<=initial<=maximum<=15:raise ValueError('bounded LP slices required')
    attempts=[];slice_seconds=initial
    while deadline-time.monotonic()>=.01:
        allowance=min(slice_seconds,deadline-time.monotonic())
        model.Params.TimeLimit=max(.01,allowance);started=time.monotonic();model.optimize()
        attempts.append(dict(status=int(model.Status),allowance_seconds=allowance,
            seconds=time.monotonic()-started))
        if model.Status!=9:break  # Gurobi TIME_LIMIT; other statuses are not retried.
        slice_seconds=min(maximum,2*slice_seconds)
    return attempts


def run(chart,output,*,seconds=40,maximum_lps=500,maximum_cuts=4096,warm_native=None,
        use_threshold_grammar=False,maximum_classifier_circuits=4096,maximum_models=10000,
        use_quadratic_preferences=False):
    import gurobipy as gp
    from pysat.solvers import Solver
    if output.exists()or not 1<=seconds<=120 or not 1<=maximum_lps<=2000 or not 1<=maximum_models<=20000:
        raise ValueError('fresh finite native SAT-LP experiment required')
    chart=chart_for_new_separator(chart);started=time.monotonic();deadline=started+seconds
    F,valid,_,groups,variables,clauses,digest=context(chart);bounds=(~valid).astype(np.int64)
    if warm_native is not None:
        replay(warm_native)
        if warm_native['context_sha256']!=digest:raise ValueError('warm native cube context changed')
        for field in('modulus','variables','left_offset','right_offset','left_weights','right_weights'):
            a,b=warm_native['chart'][field],chart[field]
            if isinstance(b,(list,tuple)):a,b=list(a),list(b)
            if a!=b:raise ValueError('warm native decoder changed')
        if warm_native.get('exact_classifier_conflicts')and not use_threshold_grammar:
            raise ValueError('cannot use grammar-specific warm cuts in unrestricted section search')
        if warm_native.get('exact_preference_conflicts')and not use_quadratic_preferences:
            raise ValueError('cannot use preference-specific warm cuts in unrestricted section search')
        cuts=copy.deepcopy(warm_native['exact_cube_cuts'])
        census=dict(reused_verified_native_cube_cuts=True,exact_cuts=len(cuts),no_new_cube_generation=True)
        if not cuts:
            cuts,census=generate_cubes(chart,seconds=min(4,seconds/4),maximum=maximum_cuts)
            census['reused_verified_native_cube_cuts']=True
            census['reused_cube_cut_count']=0
            census['empty_warm_cube_inventory_completed_by_fresh_census']=True
    else:cuts,census=generate_cubes(chart,seconds=min(4,seconds/4),maximum=maximum_cuts)
    clauses=clauses+[p['learned_clause']for p in cuts]
    learned=copy.deepcopy(warm_native['exact_Farkas_conflicts'])if warm_native is not None else []
    classifier=None;classifier_conflicts=[]
    if use_threshold_grammar:
        from compiler.fiber_threshold_classes import compile_fiber_classes,classifier_rectangle_conflicts
        classifier=compile_fiber_classes(groups,chart['variables'])
        classifier_conflicts=classifier_rectangle_conflicts(classifier['classes'],variables,maximum_classifier_circuits)
        if warm_native is not None:classifier_conflicts+=copy.deepcopy(warm_native.get('exact_classifier_conflicts',[]))
        classifier_conflicts=list({tuple(sorted(p['learned_clause'])):p for p in classifier_conflicts}.values())
    preferences=None;preference_conflicts=[]
    if use_quadratic_preferences:
        from compiler.fiber_response_preferences import compile_preferences
        preferences=compile_preferences(groups,chart['variables'])
        if warm_native is not None:preference_conflicts=copy.deepcopy(warm_native.get('exact_preference_conflicts',[]))
    initial_native_conflicts=len(learned);initial_classifier_conflicts=len(classifier_conflicts)
    initial_preference_conflicts=len(preference_conflicts);preference_checks=0;preference_seconds=0.
    lines=[];candidate=None;iterations=0;reason='deadline';counts={};models=0;classifier_checks=0;classifier_seconds=0.
    sat_seconds=lp_seconds=certificate_seconds=0.;last_checkpoint=started;selected_ANY=None;lp_slices=[]
    preferred=set(chart.get('mapped_source_zero_words',chart.get('verification',{}).get('all_zero_words',[])))
    if not preferred:preferred={g[0]for g in groups}
    def report(status='unresolved_NOT_infeasibility'):
        return dict(format='cryptoqubo.native-preference-filtered-ANY.v1'if use_quadratic_preferences else
                    'cryptoqubo.native-threshold-filtered-ANY.v1'if use_threshold_grammar else'cryptoqubo.full-native-ANY.v1',
            status=status,chart=copy.deepcopy(chart),modulus=chart['modulus'],variables=chart['variables'],
            candidate=candidate,context_sha256=digest,unit_groups=len(groups),valid_word_selectors=len(variables),
            selected_ANY_zero_words=selected_ANY,
            exact_cube_cuts=cuts,cube_census=census,exact_Farkas_conflicts=learned,SAT_proof_RUP_lines=lines,
            threshold_selector_grammar=classifier,exact_classifier_conflicts=classifier_conflicts,
            quadratic_preference_grammar=preferences,exact_preference_conflicts=preference_conflicts,
            initial_verified_native_conflicts=initial_native_conflicts,initial_classifier_conflicts=initial_classifier_conflicts,
            initial_preference_conflicts=initial_preference_conflicts,
            preference_checks=preference_checks,preference_seconds=preference_seconds,
            SAT_models_examined=models,classifier_checks=classifier_checks,classifier_seconds=classifier_seconds,
            classifier_conflicts_are_NOT_universal_quadratic_zero_conflicts=True,
            stop_reason=reason,LPs_solved=iterations,numeric_LP_status_counts=counts,
            SAT_seconds=sat_seconds,LP_seconds=lp_seconds,certificate_seconds=certificate_seconds,
            same_LP_deadline_bounded_optimization_slices=lp_slices,
            coefficient_cap_before_feasibility=False,search_selectors_are_NOT_QUBO_auxiliaries=True,
            all_decoded_valid_representatives_available=True,complete_native_cube_used=True,
            global_minimality_proved=False,uniform_linear_recurrence_proved=False,
            public_catalog_mutated=False,seconds=time.monotonic()-started)
    bootstrap=clauses+[p['learned_clause']for p in learned]+[p['learned_clause']for p in classifier_conflicts]+[p['learned_clause']for p in preference_conflicts]
    with Solver(name='g4',bootstrap_with=bootstrap,with_proof=True)as master:
        master.set_phases([v if w in preferred else -v for w,v in variables.items()])
        from scripts.native_threshold_oracle import ThresholdOracle,PreferenceOracle
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model('native_full_cube_ANY_LP',env=env)as model,\
                (ThresholdOracle(env,classifier['classes'],variables)if classifier is not None else nullcontext())as oracle,\
                (PreferenceOracle(env,preferences,variables)if preferences is not None else nullcontext())as preference_oracle:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=.8
            model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
            q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
            gap=model.addMConstr(F.astype(float),q,'>',bounds.astype(float))
            selected=np.asarray([g[0]for g in groups],dtype=np.int64)
            equalities=model.addMConstr(F[selected].astype(float),q,'=',np.zeros(len(selected)))
            model.setObjective(0);model.update();eq=equalities.tolist();qs=q.tolist()
            while time.monotonic()<deadline and iterations<maximum_lps and models<maximum_models:
                before=time.monotonic();master.conf_budget(10000);state=master.solve_limited();sat_seconds+=time.monotonic()-before
                if state is None:continue
                if state is False:lines=master.get_proof()or[];reason='SAT_UNSAT_pending_independent_RUP';break
                models+=1
                positives={v for v in master.get_model()if v>0}
                chosen=np.asarray([next(w for w in g if variables[w]in positives)for g in groups],dtype=np.int64)
                rejected=unknown=False
                if oracle is not None:
                    for index in range(len(classifier['classes'])):
                        before=time.monotonic();check=oracle.check(index,chosen,deadline)
                        classifier_seconds+=time.monotonic()-before;classifier_checks+=1
                        if check['conflict']is not None:
                            classifier_conflicts.append(check['conflict']);master.add_clause(check['conflict']['learned_clause'])
                            rejected=True;break
                        if check['exact_separator']is None:unknown=True;break
                if unknown:reason='unresolved_classifier_LP_NOT_infeasibility';break
                if rejected:
                    if time.monotonic()-last_checkpoint>5:atomic_json(output,report());last_checkpoint=time.monotonic()
                    continue
                if preference_oracle is not None:
                    before=time.monotonic();check=preference_oracle.check(chosen,deadline)
                    preference_seconds+=time.monotonic()-before;preference_checks+=1
                    if check['conflict']is not None:
                        preference_conflicts.append(check['conflict']);master.add_clause(check['conflict']['learned_clause'])
                        if time.monotonic()-last_checkpoint>5:atomic_json(output,report());last_checkpoint=time.monotonic()
                        continue
                    if check['exact_separator']is None:reason='unresolved_preference_LP_NOT_infeasibility';break
                for i in np.flatnonzero(chosen!=selected):
                    old,new=F[selected[i]],F[chosen[i]]
                    for j in np.flatnonzero(old!=new):model.chgCoeff(eq[i],qs[j],float(new[j]))
                selected=chosen
                before=time.monotonic();attempts=optimize_until_resolved(model,deadline)
                lp_slices.append(dict(LP_index=iterations,attempts=attempts))
                lp_seconds+=time.monotonic()-before;iterations+=1
                status=str(int(model.Status));counts[status]=counts.get(status,0)+1
                if model.Status==gp.GRB.INFEASIBLE:
                    before=time.monotonic()
                    proof=recover_farkas_conflict(F,bounds,F,selected,gap.FarkasDual,equalities.FarkasDual,
                        kernel_support_limit=128,kernel_feature_limit=128)
                    certificate_seconds+=time.monotonic()-before
                    if proof is None:reason='unrecovered_numeric_Farkas_ray_NOT_a_cut';break
                    proof['learned_clause']=[-variables[w]for w in proof['zero_rows']]
                    learned.append(proof);master.add_clause(proof['learned_clause'])
                elif model.SolCount:
                    for values in common_denominator_candidates(q.X,F[selected],maximum=10**7,denominator_limit=1024):
                        try:candidate=integer_candidate(chart,values)
                        except ValueError:continue
                        if gray_audit(candidate)['all_zero_words']!=candidate['verification']['all_zero_words']:
                            raise AssertionError('independent integer oracles disagree')
                        # q.X is in this chart's CURRENT literal frame. A
                        # published ancestor may carry a prior final NOT mask;
                        # that mask must not be applied again to the new face.
                        inherited={k:candidate.pop(k)for k in
                            ('selected_complement_gauge_word','cell_chart_is_before_complement')if k in candidate}
                        if inherited:candidate['ancestral_complement_metadata_NOT_current']=inherited
                        selected_ANY=selected.tolist()
                        candidate.update(ANY_unit_section_chosen_jointly=True,
                            all_mapped_source_words_required_as_energy_zeros=False,
                            ancestral_source_zero_words_NOT_required=list(chart.get('mapped_source_zero_words',[])),
                            mapped_source_zero_words=sorted(selected_ANY),
                            separator_required_zero_words_before_final_complement=sorted(selected_ANY),
                            source_polynomial_restriction_claimed=False)
                        break
                    reason='integer_verified_native_leaf'if candidate is not None else'numeric_positive_without_integer_recovery';break
                else:reason='unresolved_LP_status_NOT_infeasibility';break
                if time.monotonic()-last_checkpoint>5:
                    atomic_json(output,report());last_checkpoint=time.monotonic()
            else:reason='LP_budget'if iterations>=maximum_lps else'SAT_model_budget'if models>=maximum_models else'deadline'
    status='integer_verified_native_leaf'if candidate is not None else'unresolved_NOT_infeasibility'
    if reason=='SAT_UNSAT_pending_independent_RUP':
        try:verify_rup_proof(clauses+[p['learned_clause']for p in learned]+[p['learned_clause']for p in classifier_conflicts]+[p['learned_clause']for p in preference_conflicts],lines)
        except ValueError:reason='numeric_UNSAT_without_verified_RUP'
        else:status='exact_ANY_chart_infeasible_via_quadratic_response_preferences'if use_quadratic_preferences else\
            'exact_ANY_chart_infeasible_via_threshold_selector_grammar'if use_threshold_grammar else'exact_ANY_infeasible_for_this_full_decoder_chart'
    result=report(status);result['independent_replay']=replay(result);atomic_json(output,result)
    print(chart['modulus'],chart['variables'],status,'cubes',len(cuts),'LPs',iterations,'exactcuts',len(learned),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--index',type=int,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=40)
    a=p.parse_args();run(json.loads(a.source.read_bytes())['records'][a.index]['chart'],a.output,seconds=a.seconds)
