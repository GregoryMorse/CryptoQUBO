"""Reuse alternating energy-face LPs on full native affine decoder charts.

Only singleton unit fibers are pinned. All other valid representatives stay
free: change an LP energy objective, not a prescribed zero face. The core
descent already exists in search_dyadic_smaller_digit_faces; this adapter
adds full-native context, exact ANY negative screening, integer recovery,
literal-frame/provenance replay and bounded tie-shuffled restarts.
"""
from pathlib import Path
import argparse,copy,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_dyadic_smaller_digit_faces import energy_face_lp
from scripts.audit_small_chart_ANY_obstructions import audit_chart,replay as replay_mandatory
from scripts.probe_small_chart_cube_sat_lp import context
from scripts.probe_window_ANY_frontier import select
from scripts.probe_small_NAE_merge_charts import integer_candidate,solve_chart,chart_for_new_separator
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,complement_shared_leaf


def native_chart(chart):
    chart=chart_for_new_separator(chart)
    if 'mapped_source_zero_words'not in chart:
        chart['mapped_source_zero_words']=list(chart['verification']['all_zero_words'])
    F,valid,words,groups,variables,clauses,digest=context(chart)
    expected=sum(math.gcd(a,chart['modulus'])==1 for a in range(chart['modulus']))
    if len(groups)!=expected:raise ValueError('native chart does not cover every unit inverse')
    return chart,F,valid,groups,digest


def anchor_rows(groups,preferred,count,rng,restart):
    """Small partial-face probes, NEVER all representative choices."""
    available=[i for i,g in enumerate(groups)if len(g)>1]
    if not count or not available:return []
    count=min(count,len(available));preferred=set(preferred)
    representatives={i:next((int(w)for w in groups[i]if w in preferred),int(groups[i][0]))for i in available}
    if restart%2:
        chosen=list(map(int,rng.choice(available,size=count,replace=False)))
    else:
        chosen=[available[0]]
        while len(chosen)<count:
            chosen.append(max((i for i in available if i not in chosen),key=lambda i:(
                min((representatives[i]^representatives[j]).bit_count()for j in chosen),-i)))
    return sorted(representatives[i]if restart==0 else int(rng.choice(groups[i]))for i in chosen)


def search_chart(chart,env,*,seconds=20,restarts=6,iterations=32,seed=20261028,initial=None,anchor_units=0,
        prefer_source_objective=False):
    if not 1<=seconds<=90 or not 1<=restarts<=16 or not 1<=iterations<=64 or not 0<=anchor_units<=8:
        raise ValueError('bounded native energy-face search required')
    started=time.monotonic();deadline=started+seconds
    chart,F,valid,groups,digest=native_chart(chart);mandatory=audit_chart(chart,env)
    forced=[g[0]for g in groups if len(g)==1]
    rng=np.random.default_rng(seed);attempts=[];candidate=None;best=None;best_key=None
    positive_anchors=[]
    preferred_rows=None
    if prefer_source_objective:
        preferred=set(chart['mapped_source_zero_words'])
        if any(not(preferred&set(g))for g in groups):
            raise ValueError('source-objective preference needs a complete valid unit section')
        preferred_rows=[next(int(w)for w in g if w in preferred)for g in groups]
    if mandatory['proof']is None:
        for restart in range(restarts):
            remaining=deadline-time.monotonic()
            if remaining<.02:break
            shuffled=[rng.permutation(g)for g in groups]
            anchors=anchor_rows(groups,chart['mapped_source_zero_words'],anchor_units,rng,restart)
            pinned=sorted(set(forced)|set(anchors))
            matrix=np.vstack((F,-F[pinned]));rhs=np.r_[(~valid).astype(np.int64),np.zeros(len(pinned),dtype=np.int64)]
            # Changing tie order changes candidate witnesses, not the domain.
            warm=initial if restart==0 else(best['values']if restart%2 and best is not None else None)
            if warm is not None and np.any(matrix@warm<rhs-1e-7):warm=None
            result=energy_face_lp(matrix,rhs,shuffled,env,seconds=min(remaining,max(1,seconds/restarts)),
                iterations=iterations,initial=warm,
                initial_preferred_rows=preferred_rows if restart==0 and warm is None else None)
            point=result['best'];summary=dict(restart=restart,partial_face_anchor_words=anchors,LP_trace=result['trace'],
                seconds=result['seconds'],numeric_covered_groups=0 if point is None else point['covered_groups'],
                numeric_minimum_energy_sum=None if point is None else point['minimum_energy_sum'])
            attempts.append(summary)
            if result.get('initial_preferred_energy_rows')is not None:
                summary.update(initial_preferred_energy_rows=result['initial_preferred_energy_rows'],
                    preferences_are_objective_NOT_constraints=True)
            if point is None:continue
            key=(-point['covered_groups'],point['minimum_energy_sum'])
            if best_key is None or key<best_key:best_key=key;best=point
            if point['covered_groups']!=len(groups):continue
            selected=sorted(map(int,point['selected']))
            for coefficients in common_denominator_candidates(point['values'],F[selected],maximum=10**7,denominator_limit=4096):
                try:exact=integer_candidate(chart,coefficients)
                except ValueError:continue
                if not set(selected)<=set(exact['verification']['all_zero_words']):continue
                if not set(anchors)<=set(exact['verification']['all_zero_words']):continue
                if exact['verification']['all_zero_words']!=gray_audit(exact)['all_zero_words']:
                    raise AssertionError('native energy positive integer oracles disagree')
                for field in('selected_complement_gauge_word','cell_chart_is_before_complement'):
                    exact.pop(field,None)
                exact.update(mapped_source_zero_words=selected,
                    separator_required_zero_words_before_final_complement=selected,
                    ancestral_source_zero_words_NOT_required=list(chart['mapped_source_zero_words']),
                    ANY_unit_section_chosen_jointly=True,all_mapped_source_words_required_as_energy_zeros=False,
                    source_polynomial_restriction_claimed=False)
                candidate=exact;positive_anchors=anchors;break
            if candidate is not None:break
    record=dict(status='integer_verified_native_energy_ANY_leaf'if candidate is not None else
        ('exact_ANY_infeasible_for_this_decoder_chart'if mandatory['proof']is not None else'energy_local_minimum_or_budget_NOT_infeasibility'),
        chart=chart,context_sha256=digest,mandatory_relaxation=mandatory,candidate=candidate,
        selected_ANY_zero_words=None if candidate is None else candidate['mapped_source_zero_words'],
        mandatory_zero_words=forced,attempts=attempts,
        maximum_partial_face_anchor_units=anchor_units,integer_positive_anchor_words=positive_anchors,
        best_numeric_partial_NOT_a_certificate=None if best is None else dict(
            covered_groups=best['covered_groups'],unit_groups=len(groups),minimum_energy_sum=best['minimum_energy_sum'],
            values=best['values'].tolist(),selected=list(map(int,best['selected']))),
        coefficient_cap_before_feasibility=False,all_valid_representatives_available=True,
        unforced_representatives_fixed_as_zeros=bool(anchor_units),
        anchor_face_failure_is_NOT_ANY_infeasibility=True,uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started)
    if prefer_source_objective:record['source_objective_start']=True
    return record


def replay_chart(record):
    chart,F,valid,groups,digest=native_chart(record['chart'])
    if digest!=record['context_sha256']:raise ValueError('energy ANY native context changed')
    forced=[g[0]for g in groups if len(g)==1]
    if forced!=record['mandatory_zero_words']:raise ValueError('energy ANY forced units changed')
    if record.get('source_objective_start'):
        preferred=set(chart['mapped_source_zero_words'])
        expected=[next((int(w)for w in g if w in preferred),None)for g in groups]
        if None in expected:raise ValueError('source-objective preference lost a unit')
        for attempt in record['attempts']:
            actual=attempt.get('initial_preferred_energy_rows')
            if actual is not None and(attempt['restart']!=0 or actual!=expected or
                attempt.get('preferences_are_objective_NOT_constraints')is not True):
                raise ValueError('source-objective preference rows changed')
    elif any(a.get('initial_preferred_energy_rows')is not None for a in record['attempts']):
        raise ValueError('unbound source-objective preferences')
    proof=record['mandatory_relaxation']['proof']
    if proof is not None and not replay_mandatory(chart,proof):raise ValueError('energy ANY mandatory proof changed')
    candidate=record.get('candidate')
    if candidate is not None:
        for field in('modulus','variables','left_offset','right_offset','left_weights','right_weights'):
            a,b=candidate[field],chart[field]
            if isinstance(b,(list,tuple)):a,b=list(a),list(b)
            if a!=b:raise ValueError('energy ANY candidate decoder changed')
        audit=verify_shared_leaf(candidate);selected=record['selected_ANY_zero_words']
        if (audit['all_zero_words']!=gray_audit(candidate)['all_zero_words']or
            not set(record.get('integer_positive_anchor_words',[]))<=set(audit['all_zero_words'])or
            not set(selected)<=set(audit['all_zero_words'])or len(selected)!=len(groups)or
            any(len(set(selected)&set(g))!=1 for g in groups)or
            selected!=candidate['mapped_source_zero_words']):raise ValueError('energy ANY positive witnesses changed')
    return dict(integer_positive_verified=candidate is not None,exact_scoped_ANY_negative_verified=proof is not None)


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('energy ANY source changed')
    source=json.loads(raw);selected,inventory=select(source,len(report['selected_chart_records']))
    if selected!=report['selected_chart_records']or inventory!=report['source_chart_inventory']:raise ValueError('energy ANY selection changed')
    seen=set();positive=negative=0
    for row in report['records']:
        index=row['source_record_index']
        if index in seen or index not in {r['source_record_index']for r in selected}:raise ValueError('unknown energy ANY chart')
        seen.add(index);wanted,_,_,_,digest=native_chart(source['records'][index]['chart'])
        if row['energy_search']['context_sha256']!=digest:raise ValueError('energy search source chart changed')
        for field in('modulus','variables','left_offset','right_offset','left_weights','right_weights','mapped_source_zero_words'):
            a,b=row['energy_search']['chart'][field],wanted[field]
            if isinstance(b,(list,tuple)):a,b=list(a),list(b)
            if a!=b:raise ValueError('energy ANY exact source decoder changed')
        proof=replay_chart(row['energy_search']);positive+=int(proof['integer_positive_verified']);negative+=int(proof['exact_scoped_ANY_negative_verified'])
        point=row.get('candidate')
        if point is not None:
            seed=row['energy_search']['candidate']
            if seed is None:raise ValueError('energy ANY polish lacks an integer seed')
            audit=verify_shared_leaf(point)
            if audit['all_zero_words']!=gray_audit(point)['all_zero_words']:raise ValueError('energy ANY polished cube differs')
            care,_=teacher_words_in_current_frame(point,audit['all_zero_words'])
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            if care!=sorted(w^mask for w in seed['mapped_source_zero_words']):raise ValueError('energy ANY polished face changed')
            actual=complement_shared_leaf(point,mask)if mask else point
            for field in('left_offset','right_offset','left_weights','right_weights'):
                a,b=actual[field],seed[field]
                if isinstance(b,(list,tuple)):a,b=list(a),list(b)
                if a!=b:raise ValueError('energy ANY polished decoder changed')
    if len(seen)!=len(selected):raise ValueError('terminal energy ANY omitted a selected chart')
    return dict(native_energy_ANY_charts_replayed=len(seen),integer_positives_replayed=positive,exact_scoped_ANY_negatives_replayed=negative)


def replay_anchor_conflicts(report,source_loader=None):
    from scripts.probe_small_chart_cube_sat_lp import replay as replay_native
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('anchor-conflict source changed')
    source=json.loads(raw);seen=set();proved=0;arities=[]
    for row in report['records']:
        index,attempt=row['source_portfolio_index'],row['source_attempt_index']
        if(index,attempt)in seen:raise ValueError('repeated partial-face conflict')
        seen.add((index,attempt));old=source['records'][index]['energy_search']
        anchors=old['attempts'][attempt]['partial_face_anchor_words']
        if anchors!=row['anchor_zero_words']:raise ValueError('conditional anchor face changed')
        chart,F,valid,groups,digest=native_chart(old['chart'])
        native=row['native_partial_face_proof']
        if native['context_sha256']!=digest:raise ValueError('partial-face native chart changed')
        for field in('modulus','variables','left_offset','right_offset','left_weights','right_weights'):
            a,b=native['chart'][field],chart[field]
            if isinstance(b,(list,tuple)):a,b=list(a),list(b)
            if a!=b:raise ValueError('partial-face decoder changed')
        replay_native(native);forced={g[0]for g in groups if len(g)==1}
        conditional=set()
        for proof in native['exact_Farkas_conflicts']:
            if not set(proof['zero_rows'])<=forced|set(anchors):raise ValueError('partial-face proof used an unassumed zero')
            conditional|=set(proof['zero_rows'])-forced
        if sorted(conditional)!=row['conditional_conflict_zero_words']:
            raise ValueError('conditional conflict after mandatory-unit resolution changed')
        if native['exact_Farkas_conflicts']:proved+=1;arities.append(len(conditional))
    return dict(partial_faces_replayed=len(seen),exact_conditional_conflicts_replayed=proved,
        conditional_conflict_arities=arities,all_other_representatives_unrestricted=True)


def run(source,output,*,maximum=3,seconds=20,restarts=6,iterations=32,seed=20261028,anchor_units=0):
    import gurobipy as gp
    if output.exists()or not 1<=maximum<=4:raise ValueError('fresh bounded energy ANY portfolio required')
    raw=source.read_bytes();data=json.loads(raw);selected,inventory=select(data,maximum);records=[]
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for item in selected:
            index=item['source_record_index'];result=search_chart(data['records'][index]['chart'],env,seconds=seconds,
                restarts=restarts,iterations=iterations,seed=seed+index,anchor_units=anchor_units)
            row=dict(item,energy_search=result,candidate=result['candidate'])
            if row['candidate']is not None:
                row['polish_after_integer_feasibility']=solve_chart(row['candidate'],env,time.monotonic()+8,
                    seed=row['candidate'],maxQ_seconds=5,secondary=False)
                row['candidate']=row['polish_after_integer_feasibility']['candidate']
            records.append(row);atomic_json(output,dict(status='running',records=records))
            partial=result['best_numeric_partial_NOT_a_certificate']
            print(result['chart']['modulus'],result['chart']['variables'],index,result['status'],
                None if partial is None else(partial['covered_groups'],partial['unit_groups'],partial['minimum_energy_sum']),
                None if row['candidate']is None else metrics(row['candidate']),flush=True)
    final=dict(format='cryptoqubo.native-energy-ANY-portfolio.v1',status='finite_native_energy_ANY_portfolio_complete',
        source=dict(path=source.resolve().relative_to(ROOT).as_posix(),sha256=hashlib.sha256(raw).hexdigest()),
        source_chart_inventory=inventory,selected_chart_records=selected,records=records,
        verified_candidate_parent_portfolio=data.get('verified_candidate_parent_portfolio',[]),
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False,
        core_energy_descent_reused_from='scripts/search_dyadic_smaller_digit_faces.py::energy_face_lp')
    final['independent_replay']=replay(final);atomic_json(output,final);return final


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--maximum',type=int,default=3)
    p.add_argument('--seconds',type=float,default=20);p.add_argument('--restarts',type=int,default=6)
    p.add_argument('--iterations',type=int,default=32);p.add_argument('--seed',type=int,default=20261028)
    p.add_argument('--anchor-units',type=int,default=0)
    a=p.parse_args();run(a.source,a.output,maximum=a.maximum,seconds=a.seconds,restarts=a.restarts,
        iterations=a.iterations,seed=a.seed,anchor_units=a.anchor_units)
