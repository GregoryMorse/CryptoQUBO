#!/usr/bin/env python3
"""Coverage-first, solver-free signed integer chart census for prime unit leaves.

Every source receives a streamed complete integer audit. For each signed
three/five-port same-operand change z'=z+sum(s_i*x_i)+c, intersect offset sets allowed by EVERY
semantic unit group, keeping ANY old zero alias rather than assuming ALL.
The integer-domain penalty constructively transfers feasibility. Offsets are
removed only through an explicit Boolean gauge at an actual decoder-zero code.
Dedup includes canonical radices AND the complete retained raw zero chart.
Research-only: this script never writes a public catalog.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from sat_qubo.integer_qubo_rechart import integer_coordinate_pullback,exact_integer_coordinate_pullback,permute_qubo_coordinates
from scripts.polish_streaming_fixed_leaf import atomic_json,features,side_residues,separate,score


def canonicalize(q,left,right,lo,ro,bits):
    nl=len(left);li=sorted(range(nl),key=lambda i:(left[i],i))
    ri=sorted(range(len(right)),key=lambda i:(right[i],i))
    left_new=tuple(left[i] for i in li);right_new=tuple(right[i] for i in ri)
    order=(*li,*(nl+i for i in ri))
    if (ro,right_new)<(lo,left_new):
        order=(*(nl+i for i in ri),*li);left_new,right_new=right_new,left_new;lo,ro=ro,lo
    q=permute_qubo_coordinates(q,order);bits=bits[:,order]
    zeros=sorted(map(int,bits.astype(np.uint64)@(1<<np.arange(len(order),dtype=np.uint64))))
    signature=dict(left=left_new,right=right_new,lo=lo,ro=ro,zero_words=zeros)
    key=hashlib.sha256(json.dumps(signature,sort_keys=True).encode()).hexdigest()[:24]
    return q,left_new,right_new,lo,ro,zeros,key


def signed_forms(width,ports):
    for z in range(width):
        for indices in itertools.combinations([i for i in range(width) if i!=z],ports-1):
            for signs in itertools.product((-1,1),repeat=ports-1):
                yield z,indices,signs,None


def census(modulus,output,cache=DEFAULT_MODULAR_CACHE,retain=16,*,ports=3,balanced_only=False,tighten=0,interpolate=False):
    if modulus<3 or any(modulus%p==0 for p in range(2,math.isqrt(modulus)+1)):
        raise ValueError('prime unit-only census required')
    if not 1<=retain<=32:
        raise ValueError('finite retained chart budget required')
    if ports not in (3,5) or not 0<=tighten<=retain or (interpolate and balanced_only):
        raise ValueError('finite three/five-port and tightening budgets required')
    began=time.monotonic();entry=load_modular_cache(cache)[modulus,1,False]
    source_sha256=hashlib.sha256(cache.read_bytes()).hexdigest()
    if entry[7]:raise ValueError('no hidden auxiliary source permitted')
    left0,right0=tuple(entry[2]),tuple(entry[3]);n=len(left0)+len(right0);q0=tuple(entry[6])
    if n>20:raise ValueError('streamed source audit limited to20 original variables')
    lv0,rv0=side_residues(left0,modulus),side_residues(right0,modulus)
    bad,source=separate(q0,lv0,rv0,modulus,1,chunk=4096,exact=True)
    if bad or source['status']!='verified' or source['covered_semantics']!=modulus-1:
        raise AssertionError('source did not pass complete integer unit coverage audit')
    words=np.asarray(source['all_zero_words'],dtype=np.uint64)
    bits=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    residues=lv0[(words&((1<<len(left0))-1)).astype(int)]
    groups=[np.flatnonzero(residues==residue) for residue in sorted(set(map(int,residues)))]
    word_set=set(map(int,words));complement_closed=all(((1<<n)-1)^int(word) in word_set for word in words)
    # Exact rank, not a floating tolerance. With complement-closed unique
    # representatives and full affine rank, even-port shears cannot be Boolean:
    # paired outputs sum to 1+sum(signs)+2*c. A sum !=1 forces a constant output,
    # contradicting full affine rank. This does NOT exclude other zero charts.
    from sympy import Matrix
    affine_rank=Matrix(np.column_stack((np.ones(len(bits),dtype=np.int64),bits)).tolist()).rank()
    source_geometry=dict(complement_closed=complement_closed,
        every_semantic_group_has_one_zero=all(len(group)==1 for group in groups),
        exact_affine_rank=affine_rank,full_affine_rank=affine_rank==n+1,
        even_port_preserving_shear_excluded=bool(complement_closed and affine_rank==n+1 and all(len(group)==1 for group in groups)),
        scope='This source raw-zero chart only; not a radix feasibility or QUBO lower bound')
    candidates={};interpolation_proofs=[];counts=dict(signed_forms=0,signed_three_port_forms=0,group_coverage_survivors=0,
        zero_weight_rejections=0,zero_offset_gauges=0,affine_only=0,canonical_duplicates=0)
    for side,basis,start in ((0,left0,0),(1,right0,len(left0))):
        width=len(basis);side_bits,_=features(np.arange(1<<width,dtype=np.uint64),width)
        if interpolate:
            from sat_qubo.affine_boolean_chart import unimodular_single_coordinate_forms
            forms,form_proof=unimodular_single_coordinate_forms(bits[:,start:start+width])
            form_proof['side']=side;interpolation_proofs.append(form_proof)
        else:forms=signed_forms(width,ports)
        for z,indices,signs,forced_offset in forms:
                    counts['signed_forms']+=1
                    if len(indices)==2 and all(abs(s)==1 for s in signs):counts['signed_three_port_forms']+=1
                    values=bits[:,start+z]+sum(sign*bits[:,start+i] for i,sign in zip(indices,signs))
                    offsets=None
                    for group in groups:
                        allowed={c for value in values[group] for c in (-int(value),1-int(value))}
                        offsets=allowed if offsets is None else offsets&allowed
                        if not offsets:break
                    if balanced_only:offsets=set(offsets or ())&{-sum(signs)//2}
                    if forced_offset is not None:offsets=set(offsets or ())&{forced_offset}
                    for offset in sorted(offsets or ()):
                        counts['group_coverage_survivors']+=1
                        changed=list(basis)
                        for i,sign in zip(indices,signs):changed[i]=(changed[i]-basis[z]*sign)%modulus
                        if not all(changed):counts['zero_weight_rejections']+=1;continue
                        keep=(values+offset>=0)&(values+offset<=1)
                        changed_bits=bits[keep].copy();changed_bits[:,start+z]=values[keep]+offset
                        addends=tuple((start+i,sign) for i,sign in zip(indices,signs))
                        side_offset=(-basis[z]*offset)%modulus
                        decoder_values=(side_offset+side_bits@np.asarray(changed))%modulus
                        gauges=np.flatnonzero(decoder_values==0)
                        best=None
                        for word in gauges if len(gauges) else (None,):
                            mask=[0]*n
                            if word is not None:
                                for i in range(width):mask[start+i]=int(word)>>i&1
                            shifted_q,proof=integer_coordinate_pullback(q0,start+z,addends,offset,gauge_mask=mask,optimize=True)
                            shifted_basis=tuple(value*(1-2*mask[start+i])%modulus for i,value in enumerate(changed))
                            shifted_offset=(side_offset+sum(value*mask[start+i] for i,value in enumerate(changed)))%modulus
                            rank=score(shifted_q)
                            if best is None or rank<best[0]:best=(rank,shifted_q,shifted_basis,shifted_offset,tuple(mask),proof)
                        _rank,q,new_basis,new_offset,mask,proof=best
                        changed_bits^=np.asarray(mask)
                        left,right=(new_basis,right0) if side==0 else (left0,new_basis)
                        lo,ro=(new_offset,0) if side==0 else (0,new_offset)
                        if lo or ro:counts['affine_only']+=1
                        else:counts['zero_offset_gauges']+=1
                        q,left,right,lo,ro,zero_words,key=canonicalize(q,left,right,lo,ro,changed_bits)
                        record=dict(status='sat',mode='product',modulus=modulus,target=1,variables=n,
                            existing_variables=n,auxiliary_bits=0,left_offset=lo,left_basis=left,
                            right_offset=ro,right_basis=right,coefficients=q,score=score(q),
                            expected_raw_zero_words=zero_words,semantic_unit_pairs=modulus-1,
                            primary_zero_offset_eligible=not(lo or ro),chart_id=key,
                            source_sha256=source_sha256,
                            coordinate_change=dict(side=side,z=z,indices=indices,signs=signs,offset=offset,
                                Boolean_gauge_mask=mask),constructive_feasibility_proof=proof,
                            retained_raw_aliases=len(zero_words),all_old_zero_aliases_retained=bool(np.all(keep)),
                            all_semantic_groups_retained=True,uniform_width_recurrence_proved=False,
                            exact_full_new_cube_audited=False,global_coefficient_optimality_proved=False)
                        old=candidates.get(key)
                        if old is not None:counts['canonical_duplicates']+=1
                        if old is None or record['score']<old['score']:candidates[key]=record
    ranked=sorted(candidates.values(),key=lambda row:(not row['primary_zero_offset_eligible'],
        row['score'], -row['retained_raw_aliases'],row['chart_id']))
    for record in ranked[:tighten]:
        change=record['coordinate_change'];side=change['side'];start=0 if side==0 else len(left0)
        q,proof=exact_integer_coordinate_pullback(q0,start+change['z'],
            tuple((start+i,sign) for i,sign in zip(change['indices'],change['signs'])),
            change['offset'],gauge_mask=change['Boolean_gauge_mask'])
        # Reapply exactly the saved coordinate order; the gauge already acts on Q.
        values=bits[:,start+change['z']]+sum(sign*bits[:,start+i] for i,sign in zip(change['indices'],change['signs']))+change['offset']
        keep=(values>=0)&(values<=1);new_bits=bits[keep].copy();new_bits[:,start+change['z']]=values[keep]
        mask=change['Boolean_gauge_mask'];new_bits^=np.asarray(mask)
        basis=left0 if side==0 else right0;new_basis=list(basis)
        for i,sign in zip(change['indices'],change['signs']):new_basis[i]=(new_basis[i]-basis[change['z']]*sign)%modulus
        side_offset=(-basis[change['z']]*change['offset']+sum(value*mask[start+i] for i,value in enumerate(new_basis)))%modulus
        new_basis=tuple(value*(1-2*mask[start+i])%modulus for i,value in enumerate(new_basis))
        left,right=(new_basis,right0) if side==0 else (left0,new_basis)
        lo,ro=(side_offset,0) if side==0 else (0,side_offset)
        q,left,right,lo,ro,zeros,key=canonicalize(q,left,right,lo,ro,new_bits)
        if key!=record['chart_id'] or zeros!=record['expected_raw_zero_words']:
            raise AssertionError('tightening changed the decoder or retained raw zero chart')
        record.update(coefficients=q,score=score(q),constructive_feasibility_proof=proof,
                      exact_full_new_cube_audited=True)
    ranked.sort(key=lambda row:(not row['primary_zero_offset_eligible'],row['score'],-row['retained_raw_aliases'],row['chart_id']))
    report=dict(format='cryptoqubo.integer-radix-rechart-census.v1',status='complete',
        modulus=modulus,target=1,source_variables=n,source_score=score(q0),source_verification=source,
        source_left_basis=left0,source_right_basis=right0,source_geometry=source_geometry,counts=counts,
        port_count=None if interpolate else ports,balanced_only=balanced_only,
        exact_interpolation_used=interpolate,interpolation_proofs=interpolation_proofs,
        all_ANY_source_preserving_integer_shears_enumerated=bool(interpolate and source_geometry['every_semantic_group_has_one_zero']),
        exact_penalty_tightened_charts=min(tighten,len(candidates)),
        distinct_charts=len(candidates),retained_candidates=ranked[:retain],seconds=time.monotonic()-began,
        primary_catalog_mutated=False,coefficient_solver_used=False,
        scope=('All unimodular one-coordinate integer-affine maps Boolean on ALL supplied raw zeros, exact interpolation' if interpolate else f'All signed {ports}-port same-operand integer-affine shears'+(' with balanced signs/offsets' if balanced_only else ''))+' of this verified finite zero chart, up to stated canonicalization; not all radix pairs or all quadratizations')
    atomic_json(output,report)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('modulus',type=int);parser.add_argument('--cache',type=Path,default=DEFAULT_MODULAR_CACHE)
    parser.add_argument('--retain',type=int,default=16);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--ports',type=int,choices=(3,5),default=3)
    parser.add_argument('--balanced-only',action='store_true')
    parser.add_argument('--tighten',type=int,default=0)
    parser.add_argument('--interpolate',action='store_true',help='exact full-rank interpolation of all integer-affine Boolean forms on the supplied zero chart')
    args=parser.parse_args();row=census(args.modulus,args.output,args.cache,args.retain,
        ports=args.ports,balanced_only=args.balanced_only,tighten=args.tighten,interpolate=args.interpolate)
    print({key:row[key] for key in ('modulus','source_variables','source_score','counts','distinct_charts','seconds')})
