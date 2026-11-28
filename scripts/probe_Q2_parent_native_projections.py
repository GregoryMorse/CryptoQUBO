"""Feasibility-first native coordinate deletions from a verified Q2 parent.

This uses the Q2 parent's actual coordinate module, not the smaller primary
point's module. All parent unit witnesses and affine offsets are preserved.
Field arithmetic and antipodal-safe geometry precede real feasibility;
integer coefficient polishing follows only a verified feasible QUBO.
Failures concern the tried source sections/readouts, never arbitrary ANY.
"""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.propose_minimum_support_dictionary import source_dictionary
from compiler.finite_field_support import selected_readouts
from compiler.modular_boolean_dictionary import independent_column_readout
from compiler.prime_inverse_cube_geometry import coordinate_conflicts,replay_coordinate_cut
from scripts.search_prime_field_span_master import readout_variants
from scripts.search_paired_source_extensions import pair_chart
from scripts.solve_active_native_chart import solve as feasibility,replay as replay_feasibility
from scripts.probe_small_NAE_merge_charts import solve_chart,chart_key
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf,verify_shared_leaf,inverse_leaf_fingerprint,metrics,
    complement_shared_leaf)


def projection_inventory(parent,data,drops):
    bits,C,truth,T,scales,_=data;n=parent['variables'];p=parent['modulus']
    if not 1<=n<=15 or np.any(scales!=1):raise ValueError('small prime field source required')
    literals=[]
    for i in range(n):
        hits=np.flatnonzero(np.all(truth==(bits[:,i]^bits[0,i])[:,None],axis=0))
        if not len(hits):raise ValueError('source literal missing from exact dictionary')
        literals.append(int(hits[0]))
    if len(set(literals))!=n:raise ValueError('distinct nonconstant source coordinates required')
    labels=(np.array([parent['left_offset'],parent['right_offset']])+bits@
        np.column_stack((parent['left_weights'],parent['right_weights'])))%p
    inventory=[]
    for drop in sorted(set(drops),reverse=True):
        if not 0<=drop<=3 or drop>=n:raise ValueError('bounded native deletions required')
        for removed in combinations(range(n),drop):
            keep=[i for i in range(n)if i not in removed];S=[literals[i]for i in keep]
            solution=selected_readouts(C[1:],T[1:],S,p)
            row=dict(removed_native_coordinates=list(removed),selected_support=S,
                arithmetic_feasible=bool(solution['feasible']),geometric_conflicts=[])
            if solution['feasible']:
                row['selected_rank']=solution['selected_rank']
                row['readout_nullity']=len(solution['nullspace'])
                row['geometric_conflicts']=coordinate_conflicts(truth[:,literals],labels,keep,p,maximum=1)
                row['forced_hidden_coordinates']=[S[i]for i in range(len(S))
                    if not np.any(solution['particular'][i])and not np.any(solution['nullspace'][:,i])]
            inventory.append(row)
    return literals,labels,inventory


def rank_one_exchange_inventory(parent,data):
    """Replace two basis coordinates by one Boolean dictionary coordinate.

    In the old basis, both missing decoder rows must be proportional to
    the new column. This exact two-row determinant filter avoids any
    optimization master or repeated rank solve for the rejected windows.
    """
    literals,labels,_=projection_inventory(parent,data,[0])
    bits,C,truth,T,scales,_=data;n=parent['variables'];p=parent['modulus']
    A=C[1:,literals]
    if A.shape!=(n,n):raise ValueError('rank-one window requires an independent native coordinate basis')
    inverse=independent_column_readout(A,np.eye(n,dtype=np.int64),p)
    if inverse is None:raise ValueError('native coordinate basis is singular')
    R=inverse@C[1:]%p;U=inverse@T[1:]%p;inventory=[];seen=set()
    for first,second in combinations(range(n),2):
        keep=[i for i in range(n)if i not in (first,second)]
        for j in range(C.shape[1]):
            if j in [literals[i]for i in keep]:continue
            r=R[:,j]
            if not(r[first]or r[second])or np.any((r[first]*U[second]-r[second]*U[first])%p):continue
            at=first if r[first]else second;w=U[at]*pow(int(r[at]),-1,p)%p
            S=[literals[i]for i in keep]+[j]
            W=np.vstack(((U[keep]-R[keep,j,None]*w)%p,w))
            nonhidden=np.flatnonzero(np.any(W!=0,axis=1));S=[S[i]for i in nonhidden];W=W[nonhidden]
            key=tuple(sorted(S))
            if key in seen:continue
            seen.add(key)
            if np.any(C[1:,S]@W%p!=T[1:]):raise AssertionError('projective window filter lost the readouts')
            solution=selected_readouts(C[1:],T[1:],S,p)
            if not solution['feasible']:raise AssertionError('projective and field arithmetic disagree')
            inventory.append(dict(removed_native_coordinates=[first,second],
                exchange_dictionary_index=j,selected_support=S,arithmetic_feasible=True,
                selected_rank=solution['selected_rank'],readout_nullity=len(solution['nullspace']),
                geometric_conflicts=coordinate_conflicts(truth,labels,S,p,maximum=1),
                forced_hidden_coordinates=[]))
    return literals,labels,inventory


def raw_projection(parent,data,S,W):
    truth=data[2].astype(np.int64)
    care=sorted(set(map(int,truth[:,S]@(1<<np.arange(len(S),dtype=np.int64)))))
    chart=pair_chart(parent,data,S,W,care)
    chart['source_coordinate_proposal']['construction_type']='native_coordinate_deletion_and_fresh_semantic_separator'
    chart['construction_type']='native_coordinate_deletion_and_fresh_semantic_separator'
    return chart


def replay(report):
    parent=report['source_parent'];verify_shared_leaf(parent)
    if inverse_leaf_fingerprint(parent)!=report['source_fingerprint']:raise ValueError('projection parent changed')
    data=source_dictionary(parent)
    literals,labels,inventory=(rank_one_exchange_inventory(parent,data)if report.get('mode')=='rank_one_exchange'
        else projection_inventory(parent,data,report['drops']))
    if inventory!=report['projection_inventory']:raise ValueError('projection inventory changed')
    positives=negatives=0;seen=set()
    for row in report['records']:
        index=row['inventory_index'];variant=row['readout_variant'];key=(index,variant)
        if key in seen or not 0<=index<len(inventory):raise ValueError('repeated or unknown projection')
        seen.add(key);proposal=inventory[index];S=proposal['selected_support']
        if not proposal['arithmetic_feasible']or proposal['geometric_conflicts']or proposal['forced_hidden_coordinates']:
            raise ValueError('projection bypassed exact screening')
        W=np.asarray(row['selected_readout_weights'],dtype=np.int64)
        if W.shape!=(len(S),2)or np.any(data[1][1:,S]@W%parent['modulus']!=data[3][1:])or np.any(~np.any(W!=0,axis=1)):
            raise ValueError('projection readout provenance changed')
        chart=raw_projection(parent,data,S,W)
        if chart_key(chart)!=chart_key(row['chart'])or chart_key(row['feasibility']['chart'])!=chart_key(chart):
            raise ValueError('projection chart provenance changed')
        f=replay_feasibility(row['feasibility']);negatives+=int(f['exact_fixed_code_negative'])
        point=row.get('candidate')
        if point is not None:
            if row['feasibility']['candidate']is None:raise ValueError('coefficient work preceded verified feasibility')
            audit=verify_shared_leaf(point)
            if audit['all_zero_words']!=gray_audit(point)['all_zero_words']:raise ValueError('projection integer oracles disagree')
            care,_=teacher_words_in_current_frame(point,audit['all_zero_words'])
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            if care!=sorted(w^mask for w in chart['mapped_source_zero_words']):raise ValueError('projection teacher care changed')
            unflipped=complement_shared_leaf(point,mask)if mask else point
            for field in ('left_offset','right_offset','left_weights','right_weights'):
                actual=unflipped[field];wanted=chart[field]
                if isinstance(wanted,(list,tuple)):actual,wanted=list(actual),list(wanted)
                if actual!=wanted:raise ValueError('projection final decoder changed')
            positives+=1
    return dict(native_projection_inventory_replayed=len(inventory),
        fixed_readout_exact_negatives_replayed=negatives,integer_positive_projections_replayed=positives,
        no_global_or_unrestricted_ANY_negative_claim=True)


def run(modulus,output,*,drops=(1,2),seconds=180,maximum_variants=2,polish_seconds=3,
        source_cap=2,mode='native_deletion'):
    import gurobipy as gp
    if output.exists()or not 1<=seconds<=600 or not 1<=maximum_variants<=8 or not .2<=polish_seconds<=20:
        raise ValueError('fresh finite Q2-parent projection budget required')
    if mode not in ('native_deletion','rank_one_exchange'):raise ValueError('recognized exact window mode required')
    started=time.monotonic();parent=compile_shared_inverse_leaf(modulus,coefficient_cap=source_cap)
    data=source_dictionary(parent)
    literals,labels,inventory=(rank_one_exchange_inventory(parent,data)if mode=='rank_one_exchange'
        else projection_inventory(parent,data,drops))
    records=[]
    def report(status):
        return dict(format='cryptoqubo.Q2-parent-native-projections.v1',status=status,
            source_parent=parent,source_fingerprint=inverse_leaf_fingerprint(parent),drops=list(drops),
            mode=mode,requested_source_coefficient_cap=source_cap,
            projection_inventory=inventory,records=records,dictionary_columns=data[1].shape[1],
            maximum_nonunique_readouts_tested_per_support=maximum_variants,
            full_nonunique_readout_space_NOT_exhausted=True,
            verified_candidate_parent_portfolio=[parent],public_catalog_mutated=False,
            coefficient_cap_before_feasibility=False,uniform_linear_recurrence_proved=False,
            seconds=time.monotonic()-started)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for index,item in enumerate(inventory):
            if time.monotonic()-started>=seconds:break
            if not item['arithmetic_feasible']or item['geometric_conflicts']or item['forced_hidden_coordinates']:continue
            S=item['selected_support'];solution=selected_readouts(data[1][1:],data[3][1:],S,modulus)
            for variant,W in enumerate(readout_variants(solution,modulus,maximum=32,seed=20261029+index)):
                if variant>=maximum_variants or time.monotonic()-started>=seconds:break
                chart=raw_projection(parent,data,S,W);f=feasibility(chart,env,seconds=2)
                row=dict(inventory_index=index,readout_variant=variant,selected_readout_weights=W.tolist(),
                    chart=chart,feasibility=f,candidate=None)
                if f['candidate']is not None:
                    row['polish']=solve_chart(chart,env,time.monotonic()+polish_seconds,seed=f['candidate'],
                        maxQ_seconds=max(.05,polish_seconds-1.2),secondary=False)
                    row['candidate']=row['polish']['candidate']
                records.append(row);atomic_json(output,report('running'))
                print(modulus,len(S),item['removed_native_coordinates'],variant,f['status'],
                    None if row['candidate']is None else metrics(row['candidate']),flush=True)
    result=report('finite_Q2_parent_native_projections_complete');result['independent_replay']=replay(result)
    atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus',type=int,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--drops',type=int,nargs='+',default=[1,2]);p.add_argument('--seconds',type=float,default=180)
    p.add_argument('--variants',type=int,default=2);p.add_argument('--polish-seconds',type=float,default=3)
    p.add_argument('--source-cap',type=int,default=2)
    p.add_argument('--mode',choices=('native_deletion','rank_one_exchange'),default='native_deletion')
    a=p.parse_args();run(a.modulus,a.output,drops=a.drops,seconds=a.seconds,
        maximum_variants=a.variants,polish_seconds=a.polish_seconds,source_cap=a.source_cap,mode=a.mode)
