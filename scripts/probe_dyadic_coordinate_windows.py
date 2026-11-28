"""Finite ring-correct native windows, followed by uncapped real feasibility.

Uses a bounded scaled-Boolean source dictionary and exact two-column
2-adic membership. Only one Howell particular readout per port is tested;
torsion/readout freedom is NOT exhausted. No prime-field geometric bound,
division by a nonunit, or preservation of the old polynomial is assumed.
"""
from pathlib import Path
from itertools import combinations
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.dyadic_coordinate_windows import batch_dyadic_two_column_span
from scripts.propose_minimum_support_dictionary import source_dictionary
from scripts.solve_active_native_chart import solve as feasibility,replay as replay_feasibility
from scripts.probe_small_NAE_merge_charts import solve_chart,chart_key
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient,solve_power_of_two_modular_linear_system
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf,verify_shared_leaf,inverse_leaf_fingerprint,metrics,complement_shared_leaf)


def dictionary(parent):return source_dictionary(parent,maximum=1024)


def compile_windows(parent,data,*,extra_columns=64,per_window=2,removed_width=3):
    n=parent['variables'];m=parent['modulus'];bits,C,truth,T,scales,metadata=data
    if(not 3<=n<=15 or m&(m-1)or not 4<=m<=4096 or
       not 1<=extra_columns<=128 or not 0<=per_window<=64 or not 3<=removed_width<=min(6,n)):
        raise ValueError('bounded small dyadic native windows required')
    native=[]
    for i in range(n):
        hits=np.flatnonzero(np.all(truth==(bits[:,i]^bits[0,i])[:,None],axis=0)&(scales==1))
        if not len(hits):raise ValueError('native unit-scale literal missing from dictionary')
        native.append(int(hits[0]))
    if len(set(native))!=n:raise ValueError('distinct source coordinates required')
    extra_basis=list(metadata.get('additional_source_basis_dictionary_indices',[]))
    extra_directions=metadata.get('additional_source_basis_coefficient_columns',[])
    enrichment_dimensions=len(extra_basis)+len(extra_directions)
    if(enrichment_dimensions>1 or any(j in native or not 0<=j<C.shape[1]for j in extra_basis)or
       C.shape[0]!=n+1+enrichment_dimensions or
       any(len(column)!=C.shape[0]-1 or any(type(v)is not int for v in column)for column in extra_directions)or
       removed_width+enrichment_dimensions>6):
        raise ValueError('one explicit independent nonlinear basis enrichment supported')
    basis=C[1:,[*native,*extra_basis]]
    if extra_directions:basis=np.column_stack((basis,np.asarray(extra_directions,dtype=np.int64).T))
    source=compile_full_rank_power_two_quotient(basis.tolist(),m)
    inv=np.asarray(source.inverse_pivot_matrix,dtype=np.int64);pivot=list(source.pivot_rows)
    R=inv@C[1:][pivot]%m;U=inv@T[1:][pivot]%m
    fresh=[i for i in range(C.shape[1])if i not in native][:extra_columns]
    pool=[*native,*fresh];all_pairs=np.asarray(list(combinations(pool,2)),dtype=np.int64)
    inventory=[];seen=set();stats=dict(native_windows=0,exact_ring_membership_hits=0,
        retained_readouts=0,physical_zero_columns_removed=0,quota_stops=0,
        full_dictionary_columns=C.shape[1],nonnative_columns_tested=len(fresh),
        source_dictionary_complete=metadata['all_source_module_dictionary_columns_included'])
    for removed in combinations(range(n),removed_width):
        stats['native_windows']+=1;keep=[i for i in range(n)if i not in removed]
        keep_native={native[i]for i in keep};pairs=all_pairs[[not(a in keep_native or b in keep_native)for a,b in all_pairs]]
        removed_rows=[*removed,*range(n,n+enrichment_dimensions)]
        M=R[removed_rows];passed,orders=batch_dyadic_two_column_span(M[:,pairs[:,0]].T,M[:,pairs[:,1]].T,U[removed_rows],m)
        hits=np.flatnonzero(passed);stats['exact_ring_membership_hits']+=len(hits);emitted=0
        for index in hits:
            if per_window and emitted>=per_window:stats['quota_stops']+=1;break
            added=list(map(int,pairs[index]));local=M[:,added];G=[]
            for target in U[removed_rows].T:
                solution=solve_power_of_two_modular_linear_system(local.tolist(),target.tolist(),m)
                if solution is None:raise AssertionError('batched ring filter and Howell solver disagree')
                G.append(solution.particular)
            G=np.asarray(G,dtype=np.int64).T
            Z=np.vstack(((U[keep]-R[keep][:,added]@G)%m,G));S=[native[i]for i in keep]+added
            if np.any(C[1:,S]@Z%m!=T[1:]):raise AssertionError('native ring readout identity failed')
            physical=Z*scales[S,None]%m;visible=np.flatnonzero(np.any(physical!=0,axis=1))
            if not 0<len(visible)<n:continue
            removed_hidden=len(S)-len(visible);S=[S[i]for i in visible];Z=Z[visible];physical=physical[visible]
            offsets=(T[0]-C[0,S]@Z)%m
            decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+bits@
                np.column_stack((parent['left_weights'],parent['right_weights'])))%m
            if np.any((offsets+truth[:,S]@physical)%m!=decoded):raise AssertionError('scaled Boolean decoder lost a source unit')
            care=sorted(set(map(int,truth[:,S]@(1<<np.arange(len(S),dtype=np.int64)))))
            chart=dict(modulus=m,target=1,variables=len(S),auxiliary_bits=0,
                left_offset=int(offsets[0]),right_offset=int(offsets[1]),
                left_weights=physical[:,0].tolist(),right_weights=physical[:,1].tolist(),
                mapped_source_zero_words=care,source_variables=int(np.count_nonzero(physical)),
                source_variable_count_meaning='equivalent disjoint COPY roles; adapters excluded',
                source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(parent),
                    construction_type='dyadic_two_column_window_and_fresh_separator',selected_dictionary_indices=S,
                    exact_modular_readout_coefficients=Z.tolist()),
                interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
                global_minimality_proved=False,uniform_linear_recurrence_proved=False)
            key=chart_key(chart)
            if key in seen:continue
            seen.add(key);emitted+=1;stats['physical_zero_columns_removed']+=removed_hidden
            inventory.append(dict(removed_native_coordinates=list(removed),added_dictionary_indices=added,
                local_Smith_pivot_valuations=orders[index].tolist(),selected_support=S,
                selected_readout_coefficients=Z.tolist(),chart=chart))
    stats['retained_readouts']=len(inventory)
    stats['one_particular_per_port_NOT_all_torsion_readouts']=True
    if not per_window:stats['all_eligible_hits_processed_within_bounded_dictionary']=True
    if enrichment_dimensions:stats['independent_nonlinear_source_basis_dimensions']=enrichment_dimensions
    if extra_directions:stats['nonBoolean_primitive_torsion_basis_used_only_for_discovery']=True
    return inventory,stats


def select(inventory,maximum):
    return sorted(range(len(inventory)),key=lambda i:(inventory[i]['chart']['variables'],
        sum(bool(a and b)for a,b in zip(inventory[i]['chart']['left_weights'],inventory[i]['chart']['right_weights'])),i))[:maximum]


def replay(report):
    parent=report['source_parent'];verify_shared_leaf(parent)
    if inverse_leaf_fingerprint(parent)!=report['source_fingerprint']:raise ValueError('dyadic window source changed')
    inventory,stats=compile_windows(parent,dictionary(parent),**report['compilation_parameters'])
    if inventory!=report['window_inventory']or stats!=report['compilation_statistics']:raise ValueError('dyadic window inventory changed')
    selected=select(inventory,report['maximum_selected_windows'])
    if selected!=report['selected_window_indices']:raise ValueError('dyadic window selection changed')
    seen=set();positive=negative=0
    for row in report['records']:
        i=row['inventory_index']
        if i not in selected or i in seen:raise ValueError('unknown or repeated dyadic window')
        seen.add(i);chart=inventory[i]['chart']
        if chart_key(chart)!=chart_key(row['chart'])or chart_key(chart)!=chart_key(row['feasibility']['chart']):raise ValueError('dyadic window chart changed')
        proof=replay_feasibility(row['feasibility']);negative+=int(proof['exact_fixed_code_negative'])
        point=row.get('candidate')
        if point is not None:
            if row['feasibility']['candidate']is None:raise ValueError('dyadic coefficient work preceded feasibility')
            audit=verify_shared_leaf(point)
            if audit['all_zero_words']!=gray_audit(point)['all_zero_words']:raise ValueError('dyadic integer oracles disagree')
            care,_=teacher_words_in_current_frame(point,audit['all_zero_words'])
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            if care!=sorted(w^mask for w in chart['mapped_source_zero_words']):raise ValueError('dyadic teacher code changed')
            actual=complement_shared_leaf(point,mask)if mask else point
            for field in('left_offset','right_offset','left_weights','right_weights'):
                a,b=actual[field],chart[field]
                if isinstance(b,(list,tuple)):a,b=list(a),list(b)
                if a!=b:raise ValueError('dyadic window decoder changed')
            positive+=1
    return dict(exact_dyadic_window_inventory_replayed=len(inventory),fixed_readout_negatives_replayed=negative,
        integer_positive_windows_replayed=positive,source_module_and_readout_quotas_NOT_global_infeasibility=True)


def run(modulus,output,*,seconds=120,maximum=24,extra_columns=64,per_window=2,removed_width=3,parent=None):
    import gurobipy as gp
    if output.exists()or not 1<=seconds<=300 or not 1<=maximum<=64:raise ValueError('fresh bounded dyadic window run required')
    parent=compile_shared_inverse_leaf(modulus)if parent is None else parent
    if parent['modulus']!=modulus:raise ValueError('parent modulus differs')
    started=time.monotonic();parameters=dict(extra_columns=extra_columns,per_window=per_window,removed_width=removed_width)
    inventory,stats=compile_windows(parent,dictionary(parent),**parameters);selected=select(inventory,maximum);records=[]
    def report(status):return dict(format='cryptoqubo.dyadic-two-column-windows.v1',status=status,
        source_parent=parent,source_fingerprint=inverse_leaf_fingerprint(parent),verified_candidate_parent_portfolio=[parent],
        compilation_parameters=parameters,compilation_statistics=stats,window_inventory=inventory,
        selected_window_indices=selected,maximum_selected_windows=maximum,records=records,
        coefficient_cap_before_feasibility=False,public_catalog_mutated=False,uniform_linear_recurrence_proved=False,
        seconds=time.monotonic()-started)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for index in selected:
            if time.monotonic()-started>=seconds:break
            chart=inventory[index]['chart'];result=feasibility(chart,env,seconds=min(4,max(.1,seconds-(time.monotonic()-started))))
            row=dict(inventory_index=index,chart=chart,feasibility=result,candidate=None)
            if result['candidate']is not None:
                row['polish']=solve_chart(chart,env,time.monotonic()+3,seed=result['candidate'],maxQ_seconds=1.5)
                row['candidate']=row['polish']['candidate']
            records.append(row);atomic_json(output,report('running'))
            print(modulus,chart['variables'],index,result['status'],None if row['candidate']is None else metrics(row['candidate']),flush=True)
    final=report('finite_dyadic_two_column_windows_complete');final['independent_replay']=replay(final);atomic_json(output,final);return final


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=120)
    p.add_argument('--maximum',type=int,default=24);p.add_argument('--extra-columns',type=int,default=64)
    p.add_argument('--per-window',type=int,default=2);p.add_argument('--removed-width',type=int,default=3)
    a=p.parse_args();run(a.modulus,a.output,seconds=a.seconds,maximum=a.maximum,extra_columns=a.extra_columns,
        per_window=a.per_window,removed_width=a.removed_width)
