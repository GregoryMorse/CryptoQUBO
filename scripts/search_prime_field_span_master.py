"""Binary coordinate master with exact field-span and QUBO separation.

Only dictionary-use bits enter the optimization master. Modular weights and
their complete freedom are recovered by exact F_p linear algebra, never a
quotient MILP. Every field-flat cut and fixed-code QUBO exclusion is replayed.
This is a finite dictionary search, not a uniform construction or global
quadratization lower bound. All source zeros and affine offsets are retained.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

import numpy as np
from sympy import isprime

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.finite_field_support import selected_readouts,span_cuts,verify_span_cut,containing_flat
from compiler.prime_inverse_cube_geometry import (
    prime_inverse_variable_lower_bound,support_cuts,replay_support_cut,coordinate_conflicts,replay_coordinate_cut)
from scripts.propose_minimum_support_dictionary import source_dictionary
from scripts.search_dictionary_support_feedback import (
    chart_from_solution,exact_support_distance,fixed_code_cube_conflict,replay as replay_legacy)
from scripts.solve_active_native_chart import solve as solve_active
from scripts.probe_small_NAE_merge_charts import cube,chart_key
from scripts.probe_exact_signed_trit_two_state_cell import verify_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf,inverse_leaf_fingerprint,verify_shared_leaf,metrics,shared_leaf_rank)


def exact_candidate_chart(parent,data,selected,weights):
    bits,C,truth,T,scales,_=data
    W=np.zeros((C.shape[1],2),dtype=np.int64);W[selected]=weights
    return chart_from_solution(parent,bits,C,truth,T,scales,W)[0]


def readout_variants(solution,prime,*,seed=20261028,maximum=8):
    W=solution['particular'];N=solution['nullspace'];rng=np.random.default_rng(seed)
    candidates=[W]
    for _ in range(maximum-1):
        if not len(N):break
        candidates.append((W+N.T@rng.integers(0,prime,size=(len(N),W.shape[1])))%prime)
    seen=set()
    for values in candidates:
        key=values.tobytes()
        if key in seen or np.any(~np.any(values!=0,axis=1)):continue
        seen.add(key);yield values


def replay(record,source_loader=None,data=None):
    parent=record['source_parent'];p=parent['modulus'];verify_shared_leaf(parent)
    data=data or source_dictionary(parent,record['maximum_dictionary'],maximum_rank=record['maximum_rank'])
    bits,C,truth,T,scales,metadata=data;V=C[1:];target=T[1:]
    if json.loads(json.dumps(metadata))!=record['dictionary']:
        raise ValueError('field-span dictionary changed')
    if record['global_variable_lower_bound']!=prime_inverse_variable_lower_bound(p):
        raise ValueError('prime global variable bound changed')
    decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+bits@
        np.column_stack((parent['left_weights'],parent['right_weights'])))%p
    for cut in record['semantic_support_cut_bank']:replay_support_cut(truth,decoded,p,cut)
    for cut in record.get('exact_dynamic_coordinate_cuts',[]):replay_coordinate_cut(truth,decoded,p,cut)
    flat=record.get('selected_spanning_flat')
    field_target=target
    for item in record.get('spanning_flat_inventory',[]):
        expected=containing_flat(V,item['seed_support'],p)
        if expected!=item['flat']:raise ValueError('spanning-flat closure changed')
        if not selected_readouts(V,target,item['seed_support'],p)['feasible']:
            raise ValueError('seeded flat does not contain both readouts')
        for cut in item['whole_flat_obstructions']:
            replay_coordinate_cut(truth,decoded,p,cut)
            if set(cut['resolving_dictionary_indices'])&set(expected['allowed_dictionary_indices']):
                raise ValueError('whole-flat obstruction does not exclude the whole flat')
    if flat is not None:
        expected=containing_flat(V,flat['seed_support'],p)
        if expected!=flat['flat']or flat['whole_flat_obstructions']:raise ValueError('selected basis-search flat changed')
        if not selected_readouts(V,target,flat['seed_support'],p)['feasible']:
            raise ValueError('selected flat lost the two output readouts')
        field_target=V[:,expected['basis_columns']]
    imported=[]
    for ref in record['imported_legacy_feedback']:
        raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('imported support source changed')
        old=json.loads(raw)
        if inverse_leaf_fingerprint(old['source_parent'])!=inverse_leaf_fingerprint(parent):
            raise ValueError('imported support source parent changed')
        replay_legacy(old,data)
        imported.extend(tuple(c['support'])for c in old['exact_support_cuts'])
    if sorted(set(imported))!=[tuple(S)for S in record['imported_exact_support_exclusions']]:
        raise ValueError('imported exact exclusions changed')
    for cut in record['exact_field_span_cuts']:verify_span_cut(V,field_target,p,cut)
    for cut in record['exact_QUBO_support_exclusions']:
        row=record['records'][cut['record_index']];S=row['selected_support']
        if S!=cut['support']:raise ValueError('QUBO exclusion support changed')
        solution=selected_readouts(V,target,S,p)
        if not solution['feasible']:raise ValueError('QUBO exclusion lacks arithmetic feasibility')
        if cut['kind']=='forced_hidden_decoder_coordinate':
            hidden=[S[i]for i in range(len(S))if not np.any(solution['particular'][i])and not np.any(solution['nullspace'][:,i])]
            if not hidden or hidden!=row['forced_hidden_coordinates']:raise ValueError('forced hidden-coordinate proof changed')
            continue
        if len(solution['nullspace']):raise ValueError('one failed readout cannot exclude a nonunique support')
        W=np.asarray(row['selected_readout_weights'],dtype=np.int64)
        if np.any(V[:,S]@W%p!=target)or np.any(~np.any(W!=0,axis=1)):
            raise ValueError('QUBO cut readout failed exact replay')
        chart=exact_candidate_chart(parent,data,S,W)
        if chart_key(chart)!=chart_key(row['chart']):raise ValueError('QUBO exclusion chart changed')
        _,F,_,valid=cube(chart)
        if not verify_farkas(row['exact_farkas'],F,(~valid).astype(np.int64),chart['mapped_source_zero_words']):
            raise ValueError('QUBO exclusion lacks an exact Farkas identity')
    for deferred in record.get('known_feasible_support_deferrals',[]):
        if deferred['kind']=='source_basis':
            expected=[]
            for i in range(parent['variables']):
                wanted=bits[:,i]^int(bits[0,i]);hits=np.flatnonzero(np.all(truth==wanted[:,None],axis=0))
                if len(hits):expected.append(int(hits[0]))
            if sorted(set(expected))!=deferred['support']:raise ValueError('deferred source basis changed')
        elif deferred['kind']=='verified_positive_basis':
            row=record['records'][deferred['record_index']]
            if row.get('candidate')is None or row['selected_support']!=deferred['support']:
                raise ValueError('feasible basis deferral lacks its verified positive')
        else:raise ValueError('unrecognized feasible-basis deferral')
    positive_points=[]
    for row in record['records']:
        if row.get('candidate')is None:continue
        S=row['selected_support'];W=np.asarray(row['selected_readout_weights'],dtype=np.int64)
        if W.shape!=(len(S),2)or np.any(V[:,S]@W%p!=target):
            raise ValueError('positive coordinate readout changed')
        rebuilt=exact_candidate_chart(parent,data,S,W)
        if chart_key(rebuilt)!=chart_key(row['chart'])or chart_key(row['candidate'])!=chart_key(rebuilt):
            raise ValueError('positive coordinate chart changed')
        audit=verify_shared_leaf(row['candidate'])
        if not set(rebuilt['mapped_source_zero_words'])<=set(audit['all_zero_words']):
            raise ValueError('positive no longer preserves its declared source code')
        positive_points.append(row['candidate'])
    if record['candidate']is not None:positive_points.append(record['candidate'])
    seen_positives=set()
    for point in positive_points:
        identity=inverse_leaf_fingerprint(point)
        if identity in seen_positives:continue
        seen_positives.add(identity)
        from scripts.audit_partial_alias_candidate import gray_audit
        audit=verify_shared_leaf(point)
        if gray_audit(point)['all_zero_words']!=audit['all_zero_words']:
            raise ValueError('field-span positive failed independent integer replay')
    return dict(exact_field_flat_cuts_replayed=len(record['exact_field_span_cuts']),
        exact_semantic_quartet_cuts_replayed=len(record['semantic_support_cut_bank']),
        exact_dynamic_coordinate_cuts_replayed=len(record.get('exact_dynamic_coordinate_cuts',[])),
        whole_seeded_flats_excluded=sum(bool(i['whole_flat_obstructions'])for i in record.get('spanning_flat_inventory',[])),
        exact_QUBO_support_exclusions_replayed=len(record['exact_QUBO_support_exclusions']),
        imported_exact_support_exclusions_replayed=len(set(imported)),
        independently_replayed_positive_QUBOs=len(seen_positives),
        known_feasible_basis_deferrals=len(record.get('known_feasible_support_deferrals',[])),
        verified_positive=record['candidate']is not None)


def run(parent,output,*,seconds=60,iterations=1000,maximum_rank=16,maximum_dictionary=4096,
        maximum_variables=None,legacy_feedback=(),flat_rank=None,flat_index=0,
        defer_source=False,maximum_positives=1):
    import gurobipy as gp
    p=parent['modulus'];n=parent['variables']
    if not isprime(p)or p==2:raise ValueError('odd-prime field-span architecture required')
    if output.exists()or not 1<=seconds<=120 or not 1<=iterations<=5000:
        raise ValueError('fresh finite field-span campaign required')
    if not 1<=maximum_positives<=8:raise ValueError('bounded verified-positive portfolio required')
    budget=min(n-1,15)if maximum_variables is None else maximum_variables
    if not 1<=budget<=15:raise ValueError('one through15 physical selected coordinates required')
    start=time.monotonic();deadline=start+seconds;verify_shared_leaf(parent)
    data=source_dictionary(parent,maximum_dictionary,maximum_rank=maximum_rank)
    bits,C,truth,T,scales,metadata=data;V=C[1:];target=T[1:];d=C.shape[1]
    if np.any(scales!=1):raise AssertionError('field dictionary has a nonunit coordinate scale')
    lower=prime_inverse_variable_lower_bound(p)
    decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+bits@
        np.column_stack((parent['left_weights'],parent['right_weights'])))%p
    geometry=[];census=None
    if len(bits)<=64 and d<=256 and len(set(map(int,decoded[:,0])))==len(decoded):
        geometry,census=support_cuts(truth,decoded,p)
    imported_refs=[];imported=set();arithmetic_seeds=[]
    for path in legacy_feedback:
        raw=path.read_bytes();old=json.loads(raw)
        if inverse_leaf_fingerprint(old['source_parent'])!=inverse_leaf_fingerprint(parent):
            raise ValueError('legacy feedback belongs to a different exact parent')
        replay_legacy(old,data)
        imported.update(tuple(c['support'])for c in old['exact_support_cuts'])
        arithmetic_seeds.extend(r['selected_dictionary_indices']for r in old['records']if r.get('selected_readout_parameters'))
        imported_refs.append(dict(path=path.resolve().relative_to(ROOT).as_posix(),sha256=hashlib.sha256(raw).hexdigest()))
    source_seed=np.zeros(d,dtype=np.int8)
    for i in range(n):
        wanted=bits[:,i]^int(bits[0,i]);hits=np.flatnonzero(np.all(truth==wanted[:,None],axis=0))
        if len(hits):source_seed[hits[0]]=1
    arithmetic_seeds.append(np.flatnonzero(source_seed).tolist())
    dynamic_enabled=len(bits)<=64 and d<=256 and len(set(map(int,decoded[:,0])))==len(decoded)
    inventory=[];flat=None;field_target=target;flat_unavailable=False
    if flat_rank is not None:
        if not lower<=flat_rank<=budget:raise ValueError('flat rank lies outside the requested physical budget')
        seen_flats=set()
        for S in arithmetic_seeds:
            if not selected_readouts(V,target,S,p)['feasible']:continue
            closure=containing_flat(V,S,p)
            if closure['rank']>budget or closure['rank']<lower:continue
            key=(closure['rank'],tuple(map(tuple,closure['annihilator'])))
            if key in seen_flats:continue
            seen_flats.add(key)
            obstruction=coordinate_conflicts(truth,decoded,closure['allowed_dictionary_indices'],p,maximum=1)if dynamic_enabled else[]
            inventory.append(dict(seed_support=S,flat=closure,whole_flat_obstructions=obstruction))
        eligible=sorted((i for i in inventory if i['flat']['rank']==flat_rank and not i['whole_flat_obstructions']),
            key=lambda i:(-len(i['flat']['allowed_dictionary_indices']),i['flat']['annihilator']))
        if not eligible:flat_unavailable=True
        elif not 0<=flat_index<len(eligible):raise ValueError('requested eligible seeded flat index does not exist')
        else:flat=eligible[flat_index];budget=flat_rank;field_target=V[:,flat['flat']['basis_columns']]
    records=[];field_cuts=[];qubo_cuts=[];dynamic=[];candidate=None;seen=set();clause_keys=set();feasible_deferrals=[]
    if defer_source:
        feasible_deferrals.append(dict(kind='source_basis',support=np.flatnonzero(source_seed).tolist(),
            known_feasible_NOT_an_infeasibility_cut=True))
    geometry_keys={tuple(c['resolving_dictionary_indices'])for c in geometry}
    for item in inventory:
        for cut in item['whole_flat_obstructions']:
            key=tuple(cut['resolving_dictionary_indices'])
            if key not in geometry_keys:geometry_keys.add(key);dynamic.append(cut)
    stop='finite_field_span_budget_NOT_infeasibility';master_seconds=field_seconds=separator_seconds=geometry_seconds=0.
    def report():
        return dict(format='cryptoqubo.binary-field-span-master.v1',status=stop,source_parent=parent,
            dictionary=json.loads(json.dumps(metadata)),maximum_dictionary=maximum_dictionary,
            maximum_rank=maximum_rank,physical_support_budget=budget,global_variable_lower_bound=lower,
            records=records,semantic_support_cut_bank=geometry,semantic_support_cut_census=census,
            exact_field_span_cuts=field_cuts,exact_QUBO_support_exclusions=qubo_cuts,
            exact_dynamic_coordinate_cuts=dynamic,selected_spanning_flat=flat,spanning_flat_inventory=inventory,
            basis_only_scope=flat is not None,requested_flat_rank=flat_rank,
            known_feasible_support_deferrals=feasible_deferrals,
            verified_candidate_parent_portfolio=[parent],
            imported_legacy_feedback=imported_refs,imported_exact_support_exclusions=[list(S)for S in sorted(imported)],
            candidate=candidate,master_binary_variables=d,master_modular_weight_or_quotient_variables=0,
            master_seconds=master_seconds,exact_field_seconds=field_seconds,separator_seconds=separator_seconds,
            exact_geometry_seconds=geometry_seconds,
            coefficient_cap_before_feasibility=False,zero_hidden_auxiliaries_required=True,
            source_preserving_fixed_code_class_only=True,nonunique_readout_freedom_NOT_discarded=True,
            global_minimality_proved=False,uniform_linear_recurrence_proved=False,
            public_catalog_mutated=False,seconds=time.monotonic()-start)
    if flat_unavailable:
        matching=[i for i in inventory if i['flat']['rank']==flat_rank]
        stop='all_supplied_rank_flats_excluded_by_exact_geometry'if matching else'no_supplied_seed_at_requested_flat_rank'
        result=report();result['independent_replay']=replay(result,data=data);atomic_json(output,result);return result
    if budget<lower:
        stop='global_prime_variable_lower_bound_exceeds_requested_budget'
        result=report();result['independent_replay']=replay(result,data=data);atomic_json(output,result);return result
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model('binary_prime_field_support',env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.8
        model.Params.FeasibilityTol=model.Params.IntFeasTol=1e-9
        use=model.addMVar(d,vtype=gp.GRB.BINARY);us=use.tolist()
        model.addConstr(use.sum()>=lower);model.addConstr(use.sum()<=budget);model.setObjective(use.sum())
        if flat is not None:
            allowed=set(flat['flat']['allowed_dictionary_indices'])
            for j in range(d):
                if j not in allowed:us[j].UB=0
            model.addConstr(use.sum()==flat['flat']['rank']);model.setObjective(0)
        for cut in geometry:
            indices=cut['resolving_dictionary_indices'];model.addConstr(gp.quicksum(us[j]for j in indices)>=1)
        for cut in dynamic:model.addConstr(gp.quicksum(us[j]for j in cut['resolving_dictionary_indices'])>=1)
        for S in sorted(imported):model.addConstr(exact_support_distance(us,S)>=1)
        for deferred in feasible_deferrals:model.addConstr(exact_support_distance(us,deferred['support'])>=1)
        # The known source is a valid binary-master seed when it fits the
        # requested budget. It is not a coefficient or separator assumption.
        seed=source_seed
        if not defer_source and lower<=seed.sum()<=budget and tuple(np.flatnonzero(seed))not in imported:
            if all(np.any(seed[c['resolving_dictionary_indices']])for c in geometry):use.Start=seed
        model.update()
        if model.NumVars!=d:raise AssertionError('binary master unexpectedly contains weight or quotient variables')
        for iteration in range(iterations):
            remaining=deadline-time.monotonic()
            if remaining<.1:break
            model.Params.TimeLimit=min(1,remaining);before=time.monotonic();model.optimize();master_seconds+=time.monotonic()-before
            row=dict(iteration=iteration,master_numeric_status=int(model.Status),master_numeric_bound=float(model.ObjBound),candidate=None)
            records.append(row)
            if not model.SolCount:
                if model.Status==gp.GRB.INFEASIBLE:stop='numeric_finite_dictionary_master_exhausted_NOT_global_UNSAT';break
                continue
            numeric=np.asarray(use.X);rounded=np.rint(numeric).astype(np.int64)
            if np.any(abs(numeric-rounded)>1e-6):raise ValueError('nonbinary master incumbent')
            S=np.flatnonzero(rounded).tolist();row['selected_support']=S
            key=tuple(S)
            if key in seen:raise AssertionError('master repeated a support after a sound excluding clause')
            seen.add(key)
            if dynamic_enabled:
                before=time.monotonic();conflicts=coordinate_conflicts(truth,decoded,S,p)
                geometry_seconds+=time.monotonic()-before
                if conflicts:
                    added=0
                    for cut in conflicts:
                        signature=tuple(cut['resolving_dictionary_indices'])
                        if signature in geometry_keys:continue
                        geometry_keys.add(signature);dynamic.append(cut)
                        model.addConstr(gp.quicksum(us[j]for j in signature)>=1);added+=1
                    if not added:raise AssertionError('selected code violates an already-present geometric clause')
                    row['new_exact_coordinate_family_cuts']=added
                    if iteration%20==0:atomic_json(output,report())
                    continue
            before=time.monotonic();solution=selected_readouts(V,field_target,S,p)
            row.update(selected_rank=solution['selected_rank'],arithmetic_feasible=solution['feasible'])
            if not solution['feasible']:
                learned=span_cuts(V,field_target,S,p,seed=20261028+iteration)
                added=0
                for cut in learned:
                    signature=tuple(cut['resolving_dictionary_indices'])
                    if signature in clause_keys:continue
                    clause_keys.add(signature);field_cuts.append(cut)
                    model.addConstr(gp.quicksum(us[j]for j in signature)>=1);added+=1
                if not added:raise AssertionError('nonspanning support has no fresh field-flat clause')
                row['new_exact_field_cuts']=added;field_seconds+=time.monotonic()-before
                if iteration%20==0:atomic_json(output,report())
                continue
            if flat is not None:solution=selected_readouts(V,target,S,p)
            field_seconds+=time.monotonic()-before
            W=solution['particular'];N=solution['nullspace']
            row['readout_nullspace_basis']=N.tolist()
            hidden=[S[i]for i in range(len(S))if not np.any(W[i])and not np.any(N[:,i])]
            if hidden:
                row['forced_hidden_coordinates']=hidden
                qubo_cuts.append(dict(record_index=iteration,support=S,kind='forced_hidden_decoder_coordinate'))
                model.addConstr(exact_support_distance(us,S)>=1);continue
            variants=list(readout_variants(solution,p,seed=20261028+iteration))
            if not variants:stop='nonunique_readout_family_unresolved_NO_exclusion';break
            values=variants[0]
            row['selected_readout_weights']=values.tolist()
            chart=exact_candidate_chart(parent,data,S,values);row['chart']=chart
            before=time.monotonic();screen=fixed_code_cube_conflict(chart)
            row['source_cube_screen']=screen
            proof=screen['exact_farkas'];active=None
            if proof is None:
                remaining=deadline-time.monotonic()
                if remaining<.1:break
                active=solve_active(chart,env,seconds=min(4,remaining));row['active_feasibility']=active
                proof=active['exact_farkas']
                if active['candidate']is not None:
                    point=active['candidate'];row['candidate']=point
                    if candidate is None or shared_leaf_rank(point)<shared_leaf_rank(candidate):candidate=point
                    stop='independently_integer_verified_field_span_leaf';separator_seconds+=time.monotonic()-before
                    print(p,iteration,'VERIFIED',metrics(point),flush=True)
                    if sum(r['candidate']is not None for r in records)>=maximum_positives:break
                    feasible_deferrals.append(dict(kind='verified_positive_basis',support=S,record_index=iteration,
                        known_feasible_NOT_an_infeasibility_cut=True))
                    model.addConstr(exact_support_distance(us,S)>=1);atomic_json(output,report());continue
            separator_seconds+=time.monotonic()-before
            if proof is None:stop='separator_unresolved_NO_exclusion';break
            row['exact_farkas']=proof
            if len(N):stop='one_readout_negative_but_nonunique_family_NOT_excluded';break
            qubo_cuts.append(dict(record_index=iteration,support=S,kind='unique_readout_exact_fixed_code_QUBO_negative'))
            model.addConstr(exact_support_distance(us,S)>=1)
            atomic_json(output,report());print(p,iteration,len(S),'exact-QUBO-cut','span-cuts',len(field_cuts),flush=True)
    result=report()
    if candidate is not None:result.update(status='finite_field_span_search_with_verified_positives',stop_reason=stop)
    result['independent_replay']=replay(result,data=data);atomic_json(output,result)
    print(p,stop,'binary-vars',d,'field-cuts',len(field_cuts),'QUBO-cuts',len(qubo_cuts),
        'positive',None if candidate is None else metrics(candidate),flush=True)
    return result


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--modulus',type=int,required=True)
    a.add_argument('--output',type=Path,required=True);a.add_argument('--seconds',type=float,default=60)
    a.add_argument('--iterations',type=int,default=1000);a.add_argument('--maximum-rank',type=int,default=16)
    a.add_argument('--maximum-variables',type=int);a.add_argument('--legacy-source',action='store_true')
    a.add_argument('--flat-rank',type=int);a.add_argument('--flat-index',type=int,default=0)
    a.add_argument('--defer-source-basis',action='store_true');a.add_argument('--maximum-positives',type=int,default=1)
    a.add_argument('--legacy-feedback',type=Path,action='append',default=[]);args=a.parse_args()
    if args.legacy_source:
        from scripts.seed_verified_disjoint_inverse_parents import literal_parent
        from sat_qubo.modular_cache import load_modular_cache
        parent=literal_parent(args.modulus,load_modular_cache()[args.modulus,1,False])
    else:parent=compile_shared_inverse_leaf(args.modulus)
    run(parent,args.output,seconds=args.seconds,iterations=args.iterations,maximum_rank=args.maximum_rank,
        maximum_variables=args.maximum_variables,legacy_feedback=args.legacy_feedback,
        flat_rank=args.flat_rank,flat_index=args.flat_index,defer_source=args.defer_source_basis,
        maximum_positives=args.maximum_positives)
