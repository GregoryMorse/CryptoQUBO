"""Pair known Boolean root coordinates and screen decoder-zero retirements.

For each left-only triple, det([A; B; L])=0 modulo M is necessary and
sufficient for decoder cancellation with some unimodular two-coordinate
pivot on that triple. Equivalent pivots give the same remaining coordinates.
All root pairs in this finite library are screened before teacher mapping.
Only bounded, compact, permutation-distinct survivors receive cube tests.
No general radix completeness, minimum, feasibility or recurrence is claimed.
"""
from itertools import combinations
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.rechart_collective_release_states import root_form,rewrite_decoder
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction,replay_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def cancellation_hits(base,forms):
    """Exact vectorized determinant screen; yields one pivot per pair/triple."""
    n=base['width'];m=base['modulus'];A=np.asarray([row for _,row in forms],dtype=np.int64)
    if not 2<=len(A)<=512 or A.shape[1]!=n or np.max(np.abs(A))>2:
        raise ValueError('bounded known-cell coefficient alphabet required')
    left=tuple(i for i,(l,r) in enumerate(zip(base['left_weights'],base['right_weights'])) if l and not r)
    u,v=np.triu_indices(len(A),1);L=np.asarray(base['left_weights'],dtype=np.int64)
    for i,j,k in combinations(left,3):
        mij=A[u,i]*A[v,j]-A[u,j]*A[v,i]
        mik=A[u,i]*A[v,k]-A[u,k]*A[v,i]
        mjk=A[u,j]*A[v,k]-A[u,k]*A[v,j]
        determinant=L[i]*mjk-L[j]*mik+L[k]*mij
        hits=np.flatnonzero((determinant%m==0)&((np.abs(mij)==1)|(np.abs(mik)==1)|(np.abs(mjk)==1)))
        for h in hits:
            if abs(mij[h])==1:pivots=(i,j)
            elif abs(mik[h])==1:pivots=(i,k)
            else:pivots=(j,k)
            yield (int(u[h]),int(v[h])),(i,j,k),pivots


def chart_columns(base,forms):
    words=tuple(base['selected']);n=base['width']
    bits=np.asarray([[w>>i&1 for i in range(n)] for w in words],dtype=np.int64)
    form_values=np.asarray([c+bits@np.asarray(row,dtype=np.int64) for c,row in forms]).T
    if np.any((form_values!=0)&(form_values!=1)):raise ValueError('root coordinate is not Boolean on all source witnesses')
    values=np.column_stack((bits,form_values))
    return tuple(sum(int(value)<<j for j,value in enumerate(values[:,i])) for i in range(values.shape[1]))


def hit_descriptor(base,forms,columns,pair,triple,pivots):
    """Count first; use exact Boolean column signatures instead of word tables."""
    n=base['width'];m=base['modulus'];active_forms=tuple(forms[i] for i in pair)
    L,lo=rewrite_decoder(base['left_weights'],base['left_offset'],m,pivots,active_forms)
    R,ro=rewrite_decoder(base['right_weights'],base['right_offset'],m,pivots,active_forms)
    retired=tuple(i for i in range(n) if not L[i] and not R[i])
    if not retired or not set(triple)-set(pivots)<=set(retired):raise ValueError('determinant screen failed actual decoder cancellation')
    labels=list(range(n))
    for axis,form_index in zip(pivots,pair):labels[axis]=n+form_index
    kept=tuple(i for i in range(n) if i not in retired)
    order=tuple(sorted(kept,key=lambda i:(L[i],R[i],columns[labels[i]])))
    key=(lo,ro,tuple((L[i],R[i],columns[labels[i]]) for i in order))
    score=8+sum(bool(L[i]) for i in kept)+sum(bool(R[i]) for i in kept)
    derivation=dict(pivots=pivots,retired_axes=retired,kept_old_axes=order,forms=active_forms,
        old_cell_indices=pair,cancellation_triple=triple)
    return key,score,derivation


def descriptor_record(base,key,score,derivation):
    lo,ro,coordinates=key;n=len(coordinates)
    selected=tuple(sorted({sum((column>>j&1)<<i for i,(_,_,column) in enumerate(coordinates)) for j in range(len(base['selected']))}))
    case=dict(modulus=base['modulus'],width=n,left_offset=lo,right_offset=ro,
              left_weights=tuple(l for l,_,_ in coordinates),right_weights=tuple(r for _,r,_ in coordinates),selected=selected)
    return dict(id=hashlib.sha256(json.dumps(case,sort_keys=True).encode()).hexdigest(),case=case,
        target_counted_variables=score,derivations=[derivation],actual_required_zero_words=len(selected))


def run(face_proof,cells,weighted_directory,single_census,output,*,maximum_cases=64,prior_censuses=(),screen_cases=None):
    started=time.monotonic();face=json.loads(face_proof.read_text());library=json.loads(cells.read_text())
    digest=hashlib.sha256(face_proof.read_bytes()).hexdigest()
    if library['source_face_sha256']!=digest:raise ValueError('different frozen root library')
    base=dict(face['core_decoder'],selected=tuple(face['zero_face']['selected_zero_words']));n=base['width']
    old=[c for c in library['old_chart_zero_cells'] if c['kind']!='signed_MAJ3_output']
    for axis in range(n):
        d=json.loads((weighted_directory/f'anchor{axis}.json').read_text())
        if d['source_face_sha256']!=digest or d['status']!='complete_anchor':raise ValueError('incomplete or different weighted library')
        old.extend(d['old_chart_zero_cells'])
    forms=tuple(root_form(c,n) for c in old);columns=chart_columns(base,forms)
    previous=json.loads(single_census.read_text())
    if previous['source_face_sha256']!=digest:raise ValueError('different single-root exclusion census')
    excluded={c['id'] for c in previous['cases']}
    for prior_path in prior_censuses:
        prior=json.loads(prior_path.read_text())
        if prior['source_face_sha256']!=digest:raise ValueError('different prior root-census source')
        excluded.update(c['id'] for c in prior['cases'])
    original=8+sum(bool(v) for v in base['left_weights'])+sum(bool(v) for v in base['right_weights'])
    seen=set();best=[];hist={};raw=0;single_equivalent=0
    if not 1<=maximum_cases<=2048 or screen_cases is not None and not 0<=screen_cases<=maximum_cases:
        raise ValueError('bounded compact survivor batch required')
    report=dict(format='cryptoqubo.paired-old-root-retiring-recharts.v1',status='decoder_screen',
        source_face_sha256=digest,root_cells=len(forms),root_pairs=len(forms)*(len(forms)-1)//2,
        grammar='all left-only triples and old-root pairs with a unimodular minor; one equivalent pivot per triple',
        original_counted_variables=original,all_root_pairs_in_this_finite_grammar_screened=False,
        cases=[],public_catalog_mutated=False,global_minimum_or_uniform_compiler_NOT_claimed=True,
        prior_censuses=[str(p) for p in prior_censuses])
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    for pair,triple,pivots in cancellation_hits(base,forms):
        raw+=1;key,score,derivation=hit_descriptor(base,forms,columns,pair,triple,pivots)
        if score>=original or key in seen:continue
        seen.add(key);hist[score]=hist.get(score,0)+1
        # Retain only a bounded set after counting every distinct geometry.
        # Complexity is small root support first AFTER counted variables.
        support=len({i for _,row in derivation['forms'] for i,v in enumerate(row) if v})
        rank=(score,support,pair,triple)
        if len(best)<maximum_cases or rank<best[-1][0]:
            record=descriptor_record(base,key,score,derivation)
            if len(record['case']['selected'])!=len(base['selected']):raise ValueError('source inverse-prefix witnesses collided')
            if record['id'] in excluded:single_equivalent+=1;continue
            best.append((rank,record));best.sort(key=lambda d:d[0]);best=best[:maximum_cases]
    report.update(status='decoder_screen_complete',raw_pair_triple_hits=raw,
        permutation_distinct_compact_geometries=len(seen),counted_variable_histogram=hist,
        encountered_known_single_coordinate_geometries=single_equivalent,
        all_root_pairs_in_this_finite_grammar_screened=True,cases=[record for _,record in best],
        retained_case_limit=maximum_cases)
    save()
    for record in report['cases']:
        record.update(exact_proof=None,status='not_native_cube_screened_NOT_LP_feasible')
    limit=len(report['cases']) if screen_cases is None else min(screen_cases,len(report['cases']))
    report['native_cube_screen_limit']=limit
    for number,record in enumerate(report['cases'][:limit]):
        proof=find_parity_cube_obstruction(record['case'],maximum_triples=500000,maximum_width=25,require_all_invalid=False)
        record.update(exact_proof=proof,status='exact_fixed_teacher_excluded' if proof else 'native_cube_survivor_NOT_LP_feasible')
        if proof:record['independent_scalar_replay']=replay_farkas(record['case'],proof)
        if number%16==15:save()
    report['status']='bounded_paired_root_census_complete';save()
    print(dict(raw_hits=raw,distinct=len(seen),histogram=hist,retained=len(best),
        screened=limit,survivors=sum(c['exact_proof'] is None for c in report['cases'][:limit]),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('face-proof','cells','weighted-directory','single-census','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum-cases',type=int,default=64);p.add_argument('--prior-census',type=Path,action='append',default=[])
    p.add_argument('--screen-cases',type=int);a=p.parse_args()
    run(a.face_proof,a.cells,a.weighted_directory,a.single_census,a.output,
        maximum_cases=a.maximum_cases,prior_censuses=a.prior_census,screen_cases=a.screen_cases)
