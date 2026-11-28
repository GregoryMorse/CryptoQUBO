"""Generate exact arithmetic charts by merging signed-NAE decoder columns.

This is a coordinate proposal generator, NOT a QUBO compiler. The quadratic
separator must be synthesized again: existential coordinate projection need
not preserve a quadratic energy. Every source zero and decoded unit pair is
checked exactly. Only already verified catalog parents are considered.
"""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,inverse_leaf_fingerprint,verify_shared_leaf)
from scripts.polish_streaming_fixed_leaf import atomic_json


def proposals_for_parent(parent,population='primary'):
    return _proposals_for_parent(parent,population,maximum_variables=14)


def proposals_for_medium_parent(parent,population='medium_verified_legacy',*,deadline=None):
    """Explicit streamed-audit18-port profile; legacy14-port guard unchanged."""
    return _proposals_for_parent(parent,population,maximum_variables=18,deadline=deadline)


def _proposals_for_parent(parent,population,*,maximum_variables,deadline=None):
    n=parent['variables'];m=parent['modulus']
    if maximum_variables not in (14,18) or not 2<=n<=maximum_variables:
        raise ValueError('bounded explicitly profiled coordinate source required')
    audit=verify_shared_leaf(parent,deadline=deadline)
    words=audit['all_zero_words']
    bits=((np.asarray(words,dtype=np.int64)[:,None]>>np.arange(n))&1)
    columns=np.asarray(list(zip(parent['left_weights'],parent['right_weights'])),dtype=np.int64)%m
    offsets=np.asarray([parent['left_offset'],parent['right_offset']],dtype=np.int64)%m
    decoded=(offsets+bits@columns)%m
    result=[];seen=set()
    for j,k in combinations(range(n),2):
        for pk in (0,1):
            w=columns[j]
            if not np.array_equal(w,((1-2*pk)*columns[k])%m):continue
            for i in range(n):
                if i in (j,k):continue
                for pi in (0,1):
                    z=1+(bits[:,i]^pi)-bits[:,j]-(bits[:,k]^pk)
                    if np.any((z<0)|(z>1)):continue
                    retained=[r for r in range(n)if r not in(j,k)]
                    new_columns=columns[retained].copy()
                    new_offsets=(offsets+columns[k]*pk+w*(1+pi))%m
                    new_columns[retained.index(i)]=(new_columns[retained.index(i)]+(1-2*pi)*w)%m
                    alias=None;constant=None
                    if np.all(z==z[0]):
                        constant=int(z[0]);new_offsets=(new_offsets-w*constant)%m
                        new_bits=bits[:,retained]
                    else:
                        for r in retained:
                            for phase in(0,1):
                                if np.array_equal(z,bits[:,r]^phase):
                                    alias=(r,phase);break
                            if alias is not None:break
                        if alias is not None:
                            r,phase=alias
                            new_offsets=(new_offsets-w*phase)%m
                            new_columns[retained.index(r)]=(new_columns[retained.index(r)]-(1-2*phase)*w)%m
                            new_bits=bits[:,retained]
                        else:
                            new_columns=np.vstack((new_columns,(-w)%m))
                            new_bits=np.column_stack((bits[:,retained],z))
                    # A coordinate with no decoder role is not silently kept
                    # as an auxiliary. Dropping it preserves all mapped pairs.
                    keep=np.any(new_columns!=0,axis=1)
                    new_columns=new_columns[keep];new_bits=new_bits[:,keep]
                    if not len(new_columns)or len(new_columns)>=n:continue
                    if np.any((new_offsets+new_bits@new_columns)%m!=decoded):
                        raise AssertionError('signed-NAE projection changed a decoded pair')
                    mapped=sorted({sum(int(b)<<r for r,b in enumerate(row))for row in new_bits})
                    L,R=new_columns.T.tolist();lo,ro=map(int,new_offsets)
                    key=(lo,ro,tuple(L),tuple(R),tuple(mapped))
                    if key in seen:continue
                    seen.add(key)
                    result.append(dict(modulus=m,source_population=population,
                        source_fingerprint=inverse_leaf_fingerprint(parent),source_variables=n,
                        proposed_variables=len(new_columns),retained_control=i,merged_pair=[j,k],
                        control_phase=pi,second_pair_phase=pk,alias=alias,constant=constant,
                        dropped_zero_decoder_columns=np.flatnonzero(~keep).tolist(),
                        left_offset=lo,right_offset=ro,left_weights=L,right_weights=R,
                        mapped_source_zero_words=mapped,semantic_pairs_preserved=audit['unit_pairs'],
                        separator_constructed=False,quadraticity_NOT_assumed=True))
    return result


def run(output,exclude_source=None,moduli=None,candidate_sources=()):
    if output.exists():raise ValueError('fresh immutable proposal output required')
    excluded=set()
    if exclude_source:
        sources=[exclude_source]if isinstance(exclude_source,Path)else exclude_source
        for source in sources:
            excluded.update(p['source_fingerprint']for p in json.loads(source.read_bytes())['proposals'])
    proposals=[];examined=[];seen=set();portfolio=[];source_hashes={}
    populations=[]
    for path,population in((SHARED_CATALOG,'primary'),(SHARED_MAXQ2_CATALOG,'maxQ2')):
        payload=json.loads(path.read_bytes())
        for key in('entries','coefficient_frontier_variants'):
            for parent in payload.get(key,[]):
                populations.append((parent,population+(':'+key if key!='entries'else''),False))
    for path in candidate_sources:
        source=json.loads(path.read_bytes())
        if not source['status'].startswith('finite_small_NAE_'):raise ValueError('terminal candidate source required')
        source_hashes[path.relative_to(ROOT).as_posix()]=hashlib.sha256(path.read_bytes()).hexdigest()
        for record in source['records']:
            if record['candidate']is not None:populations.append((record['candidate'],'verified_candidate_portfolio',True))
    for parent,population,is_portfolio in populations:
        if moduli and parent['modulus']not in moduli:continue
        fp=inverse_leaf_fingerprint(parent)
        if fp in seen or fp in excluded or not 2<=parent['variables']<=14:continue
        seen.add(fp)
        found=proposals_for_parent(parent,population)
        proposals.extend(found)
        if found and is_portfolio:portfolio.append(parent)
        examined.append(dict(modulus=parent['modulus'],variables=parent['variables'],
            fingerprint=fp,proposals=len(found)))
    result=dict(status='exact_arithmetic_coordinate_proposals_NOT_quadratic_separators',
        source_catalog_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        source_maxQ2_catalog_sha256=hashlib.sha256(SHARED_MAXQ2_CATALOG.read_bytes()).hexdigest(),
        excluded_source_fingerprints=len(excluded),source_points_examined=examined,
        verified_candidate_parent_portfolio=portfolio,candidate_source_sha256=source_hashes,
        proposals=proposals,polynomial_feasibility_NOT_established=True,
        source_zero_words_used_for_coordinate_hypotheses_only=True)
    atomic_json(output,result)
    print(json.dumps(dict(parents=len(examined),proposals=len(proposals),
        points=[(p['modulus'],p['variables'],p['proposals'])for p in examined])),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--exclude-source',type=Path,action='append')
    p.add_argument('--moduli',type=int,nargs='+')
    p.add_argument('--candidate-source',type=Path,action='append',default=[])
    a=p.parse_args();run(a.output,a.exclude_source,set(a.moduli)if a.moduli else None,
        [path.resolve()for path in a.candidate_source])
