"""Three-old/two-new coordinate windows with vectorized exact field filters.

Both rank-two and degenerate rank-one added columns are preserved. Affine
readout freedom is recovered exactly, and a fresh unbounded real separator
must be found before coefficient work. This is a finite, quota-bounded
source dictionary scan, not a global radix or ANY infeasibility decision.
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
from compiler.modular_boolean_dictionary import independent_column_readout
from compiler.finite_field_support import selected_readouts
from compiler.prime_inverse_cube_geometry import coordinate_conflicts,prime_inverse_variable_lower_bound
from scripts.propose_minimum_support_dictionary import source_dictionary
from scripts.probe_Q2_parent_native_projections import projection_inventory,raw_projection
from scripts.search_prime_field_span_master import readout_variants
from scripts.solve_active_native_chart import solve as feasibility,replay as replay_feasibility
from scripts.probe_small_NAE_merge_charts import solve_chart,chart_key
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf,verify_shared_leaf,inverse_leaf_fingerprint,metrics,complement_shared_leaf)


def batch_two_column_span(first,second,target,prime):
    """Exact3-row span test, INCLUDING rank0/1 degeneracies, for many pairs."""
    A=np.asarray(first,dtype=np.int64)%prime;B=np.asarray(second,dtype=np.int64)%prime
    T=np.asarray(target,dtype=np.int64)%prime
    if A.ndim!=2 or A.shape[1]!=3 or B.shape!=A.shape or T.ndim!=2 or T.shape[0]!=3:
        raise ValueError('three-row field columns and targets required')
    normal=np.cross(A,B)%prime;rank2=np.any(normal!=0,axis=1)
    result=rank2&np.all(normal@T%prime==0,axis=1)
    pivot=np.where(np.any(A!=0,axis=1)[:,None],A,B)
    rank1=(~rank2)&np.any(pivot!=0,axis=1)
    compatible=np.ones(len(A),dtype=bool)
    for column in T.T:compatible&=np.all(np.cross(pivot,column)%prime==0,axis=1)
    result|=rank1&compatible
    if not np.any(T):result|=~np.any(pivot!=0,axis=1)
    return result,np.where(rank2,2,np.where(rank1,1,0))


def batch_wide_two_column_span(first,second,target,prime):
    """Exact batched two-column span in3..6 rows, no floating point."""
    A=np.asarray(first,dtype=np.int64)%prime;B=np.asarray(second,dtype=np.int64)%prime
    T=np.asarray(target,dtype=np.int64)%prime
    if A.ndim!=2 or not 3<=A.shape[1]<=6 or B.shape!=A.shape or T.ndim!=2 or len(T)!=A.shape[1]:
        raise ValueError('three through six exact field rows required')
    if A.shape[1]==3:return batch_two_column_span(A,B,T,prime)
    count,rows=A.shape;rank2=np.zeros(count,dtype=bool)
    pi=np.zeros(count,dtype=np.int64);pj=np.zeros(count,dtype=np.int64);det=np.zeros(count,dtype=np.int64)
    for i,j in combinations(range(rows),2):
        values=(A[:,i]*B[:,j]-A[:,j]*B[:,i])%prime
        fresh=(~rank2)&(values!=0);pi[fresh]=i;pj[fresh]=j;det[fresh]=values[fresh];rank2|=fresh
    inverses=np.asarray([0]+[pow(v,-1,prime)for v in range(1,prime)],dtype=np.int64)
    indices=np.arange(count);result=np.ones(count,dtype=bool)
    for t in T.T:
        alpha=(t[pi]*B[indices,pj]-t[pj]*B[indices,pi])*inverses[det]%prime
        beta=(A[indices,pi]*t[pj]-A[indices,pj]*t[pi])*inverses[det]%prime
        result&=np.all((A*alpha[:,None]+B*beta[:,None])%prime==t,axis=1)
    result&=rank2
    pivot=np.where(np.any(A!=0,axis=1)[:,None],A,B);rank1=(~rank2)&np.any(pivot!=0,axis=1)
    at=np.argmax(pivot!=0,axis=1);piv=pivot[indices,at];compatible=np.ones(count,dtype=bool)
    for t in T.T:
        coefficient=t[at]*inverses[piv]%prime
        compatible&=np.all(pivot*coefficient[:,None]%prime==t,axis=1)
    result|=rank1&compatible
    if not np.any(T):result|=~np.any(pivot!=0,axis=1)
    return result,np.where(rank2,2,np.where(rank1,1,0))


def window_dictionary(parent):
    # These larger protected legacy sources were already exactly enumerated
    # at rank20; do not accidentally use the smaller default rank16 guard.
    return source_dictionary(parent,maximum_rank=20 if parent['variables']>15 else 16)


def window_native_context(parent,data):
    if parent['variables']<=15:return projection_inventory(parent,data,[0])[:2]
    bits,C,truth,T,scales,_=data;n=parent['variables'];p=parent['modulus']
    if not 16<=n<=18 or np.any(scales!=1):raise ValueError('bounded larger prime field source required')
    native=[]
    for i in range(n):
        hits=np.flatnonzero(np.all(truth==(bits[:,i]^bits[0,i])[:,None],axis=0))
        if not len(hits):raise ValueError('larger source literal missing from dictionary')
        native.append(int(hits[0]))
    if len(set(native))!=n:raise ValueError('larger source has repeated or fixed coordinates')
    labels=(np.array([parent['left_offset'],parent['right_offset']])+bits@
        np.column_stack((parent['left_weights'],parent['right_weights'])))%p
    return native,labels


def compile_windows(parent,data,*,per_triple=2,checks_per_triple=128,skip_per_triple=0,removed_width=3):
    if not 0<=per_triple<=4 or not 0<=checks_per_triple<=256 or not 0<=skip_per_triple<=16:
        raise ValueError('bounded deterministic window quotas required')
    if not 1<=parent['variables']-removed_width+2<=16:
        raise ValueError('selected dense cube must have at most16 physical coordinates')
    native,labels=window_native_context(parent,data)
    bits,C,truth,T,scales,_=data;n=parent['variables'];p=parent['modulus']
    if not 5<=n<=18 or C.shape[1]>256:raise ValueError('bounded exact two-added field source required')
    A=C[1:,native]
    if not 3<=removed_width<=min(6,n):raise ValueError('three through six native removed coordinates required')
    if A.shape!=(n,n):raise ValueError('independent native field basis required')
    inverse=independent_column_readout(A,np.eye(n,dtype=np.int64),p)
    if inverse is None:raise ValueError('native field basis is singular')
    R=inverse@C[1:]%p;U=inverse@T[1:]%p
    fresh=[j for j in range(C.shape[1])if j not in native]
    if len(fresh)>128:raise ValueError('at most128 nonnative columns in a bounded window scan')
    pairs=np.asarray(list(combinations(fresh,2)),dtype=np.int64).reshape(-1,2)
    stats=dict(native_triples=0,added_dictionary_column_pairs=len(pairs),
        exact_arithmetic_hits=0,rank_one_arithmetic_hits=0,geometry_checks=0,
        geometry_exclusions=0,below_global_variable_bound=0,retained_geometry_supports=0,
        per_triple_quota_stops=0,per_triple_check_limit_stops=0)
    inventory=[];seen=set();lower=prime_inverse_variable_lower_bound(p)
    for removed in combinations(range(n),removed_width):
        stats['native_triples']+=1;keep=[i for i in range(n)if i not in removed]
        M=R[list(removed)]
        passing,ranks=batch_wide_two_column_span(M[:,pairs[:,0]].T,M[:,pairs[:,1]].T,U[list(removed)],p)
        hits=np.flatnonzero(passing);stats['exact_arithmetic_hits']+=len(hits)
        stats['rank_one_arithmetic_hits']+=int(np.count_nonzero(ranks[hits]==1))
        checked=found=0
        for pair_index in hits:
            if checks_per_triple and checked>=checks_per_triple:stats['per_triple_check_limit_stops']+=1;break
            if per_triple and found>=skip_per_triple+per_triple:stats['per_triple_quota_stops']+=1;break
            checked+=1;j,k=map(int,pairs[pair_index]);S=[native[i]for i in keep]+[j,k]
            solution=selected_readouts(C[1:],T[1:],S,p)
            if not solution['feasible']:raise AssertionError('vectorized filter and exact field span disagree')
            forced=[S[i]for i in range(len(S))if not np.any(solution['particular'][i])and not np.any(solution['nullspace'][:,i])]
            S=[i for i in S if i not in forced]
            if len(S)<lower:stats['below_global_variable_bound']+=1;continue
            key=tuple(sorted(S))
            if key in seen:continue
            seen.add(key);stats['geometry_checks']+=1
            cuts=coordinate_conflicts(truth,labels,S,p,maximum=1)
            if cuts:stats['geometry_exclusions']+=1;continue
            found+=1
            if found<=skip_per_triple:continue
            solution=selected_readouts(C[1:],T[1:],S,p)
            inventory.append(dict(removed_native_coordinates=list(removed),
                added_dictionary_indices=[j,k],added_restriction_rank=int(ranks[pair_index]),
                selected_support=S,removed_forced_hidden_dictionary_indices=forced,
                selected_rank=solution['selected_rank'],readout_nullity=len(solution['nullspace']),
                local_geometry_survivor_index=found-1))
    stats['retained_geometry_supports']=len(inventory)
    stats['all_native_triples_considered']=True
    stats['all_arithmetic_hits_geometry_checked']=not(stats['per_triple_quota_stops']or stats['per_triple_check_limit_stops'])
    if removed_width!=3:
        stats['native_windows']=stats.pop('native_triples');stats['removed_native_width']=removed_width
        stats['all_native_windows_considered']=stats.pop('all_native_triples_considered')
    return inventory,stats


def select_windows(inventory,maximum=64,seed=20261029):
    if not 1<=maximum<=128:raise ValueError('bounded LP window portfolio required')
    rng=np.random.default_rng(seed)
    groups=sorted({tuple(row['removed_native_coordinates'])for row in inventory})
    permutation=rng.permutation(len(groups));group_rank={groups[int(i)]:rank for rank,i in enumerate(permutation)}
    return sorted(range(len(inventory)),key=lambda i:(len(inventory[i]['selected_support']),
        inventory[i]['local_geometry_survivor_index'],group_rank[tuple(inventory[i]['removed_native_coordinates'])]))[:maximum]


def replay(report):
    parent=report['source_parent'];verify_shared_leaf(parent)
    if inverse_leaf_fingerprint(parent)!=report['source_fingerprint']:raise ValueError('window source changed')
    data=window_dictionary(parent)
    inventory,stats=compile_windows(parent,data,**report['compilation_parameters'])
    if inventory!=report['window_inventory']or stats!=report['compilation_statistics']:
        raise ValueError('exact window compilation changed')
    selected=select_windows(inventory,report['maximum_selected_windows'])
    if selected!=report['selected_window_indices']:raise ValueError('window portfolio changed')
    positives=negatives=0;seen=set()
    for row in report['records']:
        index=row['inventory_index'];variant=row['readout_variant']
        if index not in selected or(index,variant)in seen:raise ValueError('unknown or repeated selected window')
        seen.add((index,variant));S=inventory[index]['selected_support']
        W=np.asarray(row['selected_readout_weights'],dtype=np.int64)
        if W.shape!=(len(S),2)or np.any(data[1][1:,S]@W%parent['modulus']!=data[3][1:])or np.any(~np.any(W!=0,axis=1)):
            raise ValueError('window field readout changed')
        chart=raw_projection(parent,data,S,W)
        if chart_key(chart)!=chart_key(row['chart'])or chart_key(chart)!=chart_key(row['feasibility']['chart']):
            raise ValueError('window source code changed')
        f=replay_feasibility(row['feasibility']);negatives+=int(f['exact_fixed_code_negative'])
        point=row.get('candidate')
        if point is not None:
            if row['feasibility']['candidate']is None:raise ValueError('coefficient optimization preceded feasibility')
            audit=verify_shared_leaf(point)
            if audit['all_zero_words']!=gray_audit(point)['all_zero_words']:raise ValueError('window integer oracles disagree')
            care,_=teacher_words_in_current_frame(point,audit['all_zero_words'])
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            if care!=sorted(w^mask for w in chart['mapped_source_zero_words']):raise ValueError('window teacher code changed')
            unflipped=complement_shared_leaf(point,mask)if mask else point
            for field in ('left_offset','right_offset','left_weights','right_weights'):
                actual,wanted=unflipped[field],chart[field]
                if isinstance(wanted,(list,tuple)):actual,wanted=list(actual),list(wanted)
                if actual!=wanted:raise ValueError('window final readout changed')
            positives+=1
    return dict(exact_window_inventory_replayed=len(inventory),fixed_readout_exact_negatives_replayed=negatives,
        integer_positive_windows_replayed=positives,quota_bounded_source_class_NOT_global_infeasibility=True)


def run(modulus,source_cap,output,*,seconds=180,maximum=64,per_triple=2,skip_per_triple=0,
        polish_seconds=3,variants=1,removed_width=3,legacy_source=False,checks_per_triple=128):
    import gurobipy as gp
    if output.exists()or not 1<=seconds<=600 or not .2<=polish_seconds<=10 or not 1<=variants<=4:
        raise ValueError('fresh bounded wider-window report required')
    started=time.monotonic()
    if legacy_source:
        from scripts.seed_verified_disjoint_inverse_parents import literal_parent
        from sat_qubo.modular_cache import load_modular_cache
        parent=literal_parent(modulus,load_modular_cache()[modulus,1,False])
    else:parent=compile_shared_inverse_leaf(modulus,coefficient_cap=source_cap)
    data=window_dictionary(parent);params=dict(per_triple=per_triple,checks_per_triple=checks_per_triple,
        skip_per_triple=skip_per_triple,removed_width=removed_width)
    inventory,stats=compile_windows(parent,data,**params);selected=select_windows(inventory,maximum);records=[]
    def report(status):
        return dict(format='cryptoqubo.two-added-coordinate-windows.v2',status=status,
            source_parent=parent,source_fingerprint=inverse_leaf_fingerprint(parent),
            source_is_protected_legacy_disjoint_cache=legacy_source,
            compilation_parameters=params,compilation_statistics=stats,window_inventory=inventory,
            selected_window_indices=selected,maximum_selected_windows=maximum,records=records,
            maximum_readout_variants_per_window=variants,all_nonunique_readouts_NOT_exhausted=True,
            verified_candidate_parent_portfolio=[parent],public_catalog_mutated=False,
            coefficient_cap_before_feasibility=False,uniform_linear_recurrence_proved=False,
            seconds=time.monotonic()-started)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for index in selected:
            if time.monotonic()-started>=seconds:break
            S=inventory[index]['selected_support'];solution=selected_readouts(data[1][1:],data[3][1:],S,modulus)
            for variant,W in enumerate(readout_variants(solution,modulus,maximum=32,seed=20261029+index)):
                if variant>=variants or time.monotonic()-started>=seconds:break
                chart=raw_projection(parent,data,S,W);f=feasibility(chart,env,seconds=2)
                row=dict(inventory_index=index,readout_variant=variant,selected_readout_weights=W.tolist(),
                    chart=chart,feasibility=f,candidate=None)
                if f['candidate']is not None:
                    row['polish']=solve_chart(chart,env,time.monotonic()+polish_seconds,seed=f['candidate'],
                        maxQ_seconds=max(.05,polish_seconds-1.2),secondary=False)
                    row['candidate']=row['polish']['candidate']
                records.append(row);atomic_json(output,report('running'))
                print(modulus,len(S),index,f['status'],None if row['candidate']is None else metrics(row['candidate']),flush=True)
    result=report('finite_two_added_coordinate_windows_complete');result['independent_replay']=replay(result)
    atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus',type=int,required=True);p.add_argument('--source-cap',type=int,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=180)
    p.add_argument('--maximum',type=int,default=64);p.add_argument('--per-triple',type=int,default=2)
    p.add_argument('--checks-per-triple',type=int,default=128,help='zero exhausts arithmetic hits in the bounded dictionary')
    p.add_argument('--skip-per-triple',type=int,default=0);p.add_argument('--polish-seconds',type=float,default=3)
    p.add_argument('--variants',type=int,default=1)
    p.add_argument('--removed-width',type=int,choices=(3,4,5,6),default=3)
    p.add_argument('--legacy-source',action='store_true');a=p.parse_args()
    run(a.modulus,a.source_cap,a.output,seconds=a.seconds,maximum=a.maximum,per_triple=a.per_triple,
        skip_per_triple=a.skip_per_triple,polish_seconds=a.polish_seconds,variants=a.variants,
        removed_width=a.removed_width,legacy_source=a.legacy_source,checks_per_triple=a.checks_per_triple)
