"""Screen known-root unimodular pivots for COPY savings or opt-in retirement.

By default every native state stays in at least one decoder. This differs from
the exhausted left-only retirement triples: shared states can become right-
only, and pivots on either operand are allowed. Decoder screening only;
no QUBO feasibility, coefficients, global optimum or width recurrence claimed.
"""
from itertools import combinations
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.rechart_collective_release_states import root_form,rewrite_decoder
from scripts.rechart_pair_zero_cells import chart_columns,descriptor_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def port_hits(base,forms,*,maximum_counted,allow_retirement=False,required_indices=(),maximum_root_coefficient=2,
        common_half_gauge=False):
    """Exact simultaneous cancellation count, before any teacher-word mapping."""
    n=base['width'];m=base['modulus'];A=np.asarray([row for _,row in forms],dtype=np.int64)
    if (not 2<=len(A)<=512 or not 1<=n<=25 or A.shape[1]!=n
            or not 2<=maximum_root_coefficient<=16 or np.max(np.abs(A))>maximum_root_coefficient
            or maximum_root_coefficient>2 and m>1<<20):
        raise ValueError('bounded known-root coordinate grammar required')
    if common_half_gauge and (m<128 or m&(m-1)or not base['left_offset']%2 or not base['right_offset']%2
            or any(v%2 for side in ('left','right')for v in base[side+'_weights'])):
        raise ValueError('common-half port screen needs odd dyadic operands on the whole cube')
    u,v=np.triu_indices(len(A),1)
    if required_indices:
        required=set(required_indices)
        if any(type(i) is not int or not 0<=i<len(A) for i in required):raise ValueError('bounded required root indices needed')
        selected=np.asarray([int(a) in required or int(b) in required for a,b in zip(u,v)])
        u=u[selected];v=v[selected]
    for i,j in combinations(range(n),2):
        determinant=A[u,i]*A[v,j]-A[u,j]*A[v,i]
        valid=np.flatnonzero(np.abs(determinant)==1)
        if not len(valid):continue
        a=u[valid];b=v[valid];d=determinant[valid];sides=[]
        for side in ('left','right'):
            weights=np.asarray(base[side+'_weights'],dtype=np.int64)
            row0=(weights[i]*A[b,j]-weights[j]*A[b,i])//d
            row1=(-weights[i]*A[a,j]+weights[j]*A[a,i])//d
            new=(weights[None,:]-row0[:,None]*A[a]-row1[:,None]*A[b])%m
            new[:,i]=row0%m;new[:,j]=row1%m;sides.append(new)
        L,R=sides;counts=8+np.count_nonzero(L,axis=1)+np.count_nonzero(R,axis=1)
        if common_half_gauge:
            counts-=np.count_nonzero((L!=0)&(R!=0)&((L==m//2)^(R==m//2)),axis=1)
        hits=np.flatnonzero((counts<=maximum_counted)&(True if allow_retirement else np.all((L!=0)|(R!=0),axis=1)))
        for k in hits:
            yield (int(a[k]),int(b[k])),(i,j),int(counts[k])


def port_descriptor(base,forms,columns,pair,pivots,*,allow_retirement=False):
    n=base['width'];m=base['modulus'];active=tuple(forms[k] for k in pair)
    L,lo=rewrite_decoder(base['left_weights'],base['left_offset'],m,pivots,active)
    R,ro=rewrite_decoder(base['right_weights'],base['right_offset'],m,pivots,active)
    retired=tuple(i for i,(l,r) in enumerate(zip(L,R)) if not l and not r)
    if retired and not allow_retirement:raise ValueError('native state cannot be hidden or retired')
    labels=list(range(n))
    for axis,index in zip(pivots,pair):labels[axis]=n+index
    order=tuple(sorted((i for i in range(n) if i not in retired),key=lambda i:(L[i],R[i],columns[labels[i]])))
    key=(lo,ro,tuple((L[i],R[i],columns[labels[i]]) for i in order))
    score=8+sum(map(bool,L))+sum(map(bool,R))
    derivation=dict(pivots=pivots,retired_axes=retired,kept_old_axes=order,forms=active,old_cell_indices=pair)
    return key,score,derivation


def run(face_proof,cells,weighted_directory,output,*,maximum_counted=41,maximum_cases=64,
        include_majority_roots=False,only_majority_pairs=False,allow_retirement=False):
    started=time.monotonic();face=json.loads(face_proof.read_text());library=json.loads(cells.read_text())
    digest=hashlib.sha256(face_proof.read_bytes()).hexdigest()
    if digest!=library['source_face_sha256']:raise ValueError('different frozen source')
    base=dict(face['core_decoder'],selected=face['zero_face']['selected_zero_words']);n=base['width']
    if only_majority_pairs and not include_majority_roots:raise ValueError('majority pair restriction needs the expanded root alphabet')
    old=[c for c in library['old_chart_zero_cells'] if include_majority_roots or c['kind']!='signed_MAJ3_output']
    for axis in range(n):
        d=json.loads((weighted_directory/f'anchor{axis}.json').read_text())
        if d['source_face_sha256']!=digest or d['status']!='complete_anchor':raise ValueError('different or incomplete known-cell library')
        old.extend(d['old_chart_zero_cells'])
    if not 1<=maximum_cases<=1024:raise ValueError('bounded compact candidate set required')
    forms=tuple(root_form(c,n) for c in old);columns=chart_columns(base,forms);seen=set();hist={};best=[];raw=0
    required=tuple(i for i,c in enumerate(old) if c['kind']=='signed_MAJ3_output') if only_majority_pairs else ()
    for pair,pivots,count in port_hits(base,forms,maximum_counted=maximum_counted,allow_retirement=allow_retirement,required_indices=required):
        raw+=1;key,score,derivation=port_descriptor(base,forms,columns,pair,pivots,allow_retirement=allow_retirement)
        if score!=count:raise ValueError('vector and scalar port counts differ')
        if key in seen:continue
        seen.add(key);hist[count]=hist.get(count,0)+1
        support=len({i for k in pair for i,v in enumerate(forms[k][1]) if v})
        rank=(count,support,pair,pivots)
        if len(best)<maximum_cases or rank<best[-1][0]:
            record=descriptor_record(base,key,count,derivation)
            if len(record['case']['selected'])!=len(base['selected']):raise ValueError('invertible chart lost a source witness')
            best.append((rank,record));best.sort(key=lambda x:x[0]);best=best[:maximum_cases]
    report=dict(format='cryptoqubo.paired-root-COPY-port-census.v1',status='finite_decoder_census_complete_NOT_QUBO_certificates',
        source_face_sha256=digest,source_case=base,root_cells=len(forms),root_pairs=len(forms)*(len(forms)-1)//2,
        all_coordinate_pivot_pairs_examined=n*(n-1)//2,raw_compact_derivations=raw,
        root_pairs_actually_examined=(len(forms)*(len(forms)-1)//2 if not required else
            len(forms)*(len(forms)-1)//2-(len(forms)-len(required))*(len(forms)-len(required)-1)//2),
        permutation_distinct_compact_charts=len(seen),counted_variable_histogram=hist,
        maximum_counted=maximum_counted,retained_case_limit=maximum_cases,cases=[r for _,r in best],
        native_state_retirement_NOT_used=not allow_retirement,majority_roots_included=include_majority_roots,
        only_pairs_with_a_majority_parity_root=only_majority_pairs,required_root_indices=required,
        public_catalog_mutated=False,uniform_compiler_NOT_proved=True,
        seconds=time.monotonic()-started)
    atomic_json(output,report);print(dict(raw=raw,distinct=len(seen),histogram=hist,retained=len(best),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('face-proof','cells','weighted-directory','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum-counted',type=int,default=41);p.add_argument('--maximum-cases',type=int,default=64)
    p.add_argument('--include-majority-roots',action='store_true');p.add_argument('--only-majority-pairs',action='store_true');p.add_argument('--allow-retirement',action='store_true')
    a=p.parse_args();run(a.face_proof,a.cells,a.weighted_directory,a.output,maximum_counted=a.maximum_counted,maximum_cases=a.maximum_cases,
        include_majority_roots=a.include_majority_roots,only_majority_pairs=a.only_majority_pairs,allow_retirement=a.allow_retirement)
