"""Optimize a fixed shared leaf's COMPLETE COPY interface in bounded chunks.

This only changes literal complements, not variable/coupler counts or the
arithmetic family. Score the assembled disjoint polynomial, not the shared
core alone. Independently audit the winning source and every COPY/offset
restriction. This is not a linear-width compiler or a new graph embedding.
"""
from __future__ import annotations
import time
import numpy as np
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import complement_shared_leaf,verify_shared_leaf,metrics
from scripts.polish_streaming_fixed_leaf import features
from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf


def optimize_copy_gauge(source,*,chunk=1024):
    n=source['variables'];p=source['modulus']
    if (not 1<=n<=15 or not 4<=p<=1024 or p&(p-1) or source['target']!=1 or
        source['auxiliary_bits'] or not 1<=chunk<=1024 or
        any(source[s+'_offset']%2!=1 or any(w%2 for w in source[s+'_weights']) for s in ('left','right')) or
        sum(map(abs,source['coefficients']))>=2**48):
        raise ValueError('finite <=15-bit always-odd dyadic shared source required')
    started=time.monotonic();source_audit=verify_shared_leaf(source)
    constant,linear,pairs=_zero_auxiliary_terms(source['coefficients'],n)
    adjacency=np.zeros((n,n),dtype=np.int64)
    for (i,j),v in pairs.items():adjacency[i,j]=adjacency[j,i]=v
    copy=np.asarray([bool(a and b) for a,b in zip(source['left_weights'],source['right_weights'])],dtype=np.int64)
    count=int(copy.sum());pair_floor=max(max(map(abs,pairs.values()),default=0),2 if count else 0,1)
    fixed_nnz=sum(v!=0 for v in pairs.values())+2*count+2
    fixed_l1=sum(map(abs,pairs.values()))+3*count+1
    best=None;at_minimum_Q=0;minimum_Q=None
    for start in range(0,1<<n,chunk):
        words=np.arange(start,min(start+chunk,1<<n),dtype=np.uint64)
        bits,matrix=features(words,n);assert len(words)<=1024 and matrix.nbytes<=1024*121
        bits=bits.astype(np.int64)
        energy=matrix.astype(np.int64) @ np.asarray(source['coefficients'],dtype=np.int64)
        if np.any(energy<0):raise AssertionError('audited source gauge has negative energy')
        home=(1-2*bits)*(np.asarray(linear)+bits @ adjacency)+copy
        maximum=np.maximum(np.maximum(np.max(np.abs(home),axis=1),energy+1),pair_floor)
        nnz=np.count_nonzero(home,axis=1)+fixed_nnz
        l1=np.sum(np.abs(home),axis=1)+fixed_l1+energy+1
        value=int(maximum.min())
        if minimum_Q is None or value<minimum_Q:minimum_Q=value;at_minimum_Q=0
        if value==minimum_Q:at_minimum_Q+=int(np.count_nonzero(maximum==minimum_Q))
        index=int(np.lexsort((words,l1,nnz,maximum))[0])
        rank=tuple(map(int,(maximum[index],nnz[index],l1[index],words[index])))
        if best is None or rank<best:best=rank
    leaf=complement_shared_leaf(source,best[-1]);leaf['verification']=verify_shared_leaf(leaf)
    leaf['metrics']=metrics(leaf);copy_record=compile_copy_compositional_leaf(leaf)
    actual=(copy_record['max_abs_coefficient'],copy_record['nonzero_coefficients'],copy_record['coefficient_l1'])
    if actual!=best[:3]:raise AssertionError('streamed prediction disagrees with exact COPY construction')
    return dict(format='cryptoqubo.fixed-copy-gauge-census.v1',status='verified_fixed_interface_optimum',
        modulus=p,shared_variables=n,disjoint_variables=copy_record['existing_variables'],
        complete_literal_gauges_tested=1<<n,chunk_rows=chunk,maximum_int64_feature_chunk_bytes=chunk*len(source['coefficients'])*8,
        rank=list(best),gauges_at_minimum_Q=at_minimum_Q,full_source_verification=source_audit,
        best_shared_certificate=leaf,best_copy_certificate=copy_record,
        optimum_scope='all literal complements of this one fixed shared leaf and this fixed COPY/offset adapter',
        quadratic_interaction_graph_unchanged=True,uniform_linear_recurrence_proved=False,
        public_catalog_mutated=False,seconds=time.monotonic()-started)
