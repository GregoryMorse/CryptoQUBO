#!/usr/bin/env python3
"""Replace five exposed inverse states COLLECTIVELY, not by invertible shears.

Choose up to four affine Boolean coordinates from a complete supplied chart
census. A finite meet-in-the-middle search matches the entire state decoder;
old states need not be reconstructible. Source-zero images provide semantic
coverage. The quadratic separator is then tested LP FIRST, without a maxQ
box. Only independently integer-verified separators are certificates.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_qubo import _assemble_coefficients
from sat_qubo.copy_shared_qubo import copy_shared_cell_coefficients
from scripts.compile_ternary243_merged_leaf import verify_full_cell
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates,features
from scripts.wrap_affine_unit_leaf import exact_sparse_affine_audit


def decoder_projections(forms,decoder,*,input_ports=7,modulus=9,maximum=96,source_bits=None,groups=None,deadline=None):
    """Exact decoder matching; bounded output shortlist, explicit completeness.

    Complements are the same coordinate up to an offset and a weight sign.
    Input-only functions add no information. Enumerate all nonzero modular
    weights and all distinct coordinate pairs, then match 1+1, 1+2, 2+2.
    No coefficient solver and no guessed weight alphabet are used.
    """
    if not 1<=maximum<=256 or not 2<=modulus<=243:
        raise ValueError('finite projection search budget required')
    width=len(decoder)-1
    if not input_ports<width<=12:raise ValueError('state width budget required')
    canonical=[]
    for raw in forms:
        form=tuple(map(int,raw))
        if len(form)!=width+1:raise ValueError('coordinate width mismatch')
        complement=(1-form[0],*(-a for a in form[1:]))
        if form>complement or not any(form[1+input_ports:]):continue
        canonical.append(form)
    canonical=sorted(set(canonical),key=lambda f:(sum(map(abs,f)),f))
    if len(canonical)>192 or modulus**(width-input_ports)>=1<<64:
        raise ValueError('finite affine coordinate alphabet exceeded')
    if source_bits is not None:
        source_bits=np.asarray(source_bits,dtype=np.int64)
        if source_bits.shape[1]!=width or not groups:raise ValueError('semantic source groups required')
        values=[f[0]+source_bits@np.asarray(f[1:]) for f in canonical]
        masks=[sum(1<<int(i) for i in np.flatnonzero((v==0)|(v==1))) for v in values]
        group_masks=[sum(1<<int(i) for i in group) for group in groups]
        whole_mask=(1<<len(source_bits))-1
    else:
        masks=None;group_masks=None;whole_mask=None
    components=[(i,w,tuple(w*a%modulus for a in form[1+input_ports:]))
                for i,form in enumerate(canonical) for w in range(1,modulus)]
    target=tuple(a%modulus for a in decoder[1+input_ports:])
    # Numeric arrays rather than millions of Python tuple/dictionary objects.
    # Codes fit uint32; each component index fits sixteen bits. Even the full
    # mandatory-row alphabet stays comfortably inside the child RAM ceiling.
    count=len(components);weights=modulus-1
    if count>=1<<16:raise ValueError('packed coordinate-index budget exceeded')
    code_dtype=np.uint32 if modulus**(width-input_ports)<1<<32 else np.uint64
    vectors=np.asarray([v for i,w,v in components],dtype=code_dtype)
    powers=np.asarray([modulus**i for i in range(width-input_ports)],dtype=code_dtype)
    pair_count=(count*count-len(canonical)*weights*weights)//2
    if pair_count>90_000_000:raise ValueError('numeric pair budget exceeded; do not allocate beyond child RAM plan')
    codes=np.empty(pair_count,dtype=code_dtype);packed=np.empty(pair_count,dtype=np.uint32);at=0
    for a in range(count):
        start=(a//weights+1)*weights
        indices=np.arange(start,count,dtype=np.uint32);size=len(indices)
        if not size:continue
        codes[at:at+size]=((vectors[a]+vectors[start:])%modulus)@powers
        packed[at:at+size]=(a<<16)|indices;at+=size
    if at!=pair_count:raise AssertionError('pair count mismatch')
    order=np.argsort(codes,kind='stable');codes=codes[order];packed=packed[order];del order
    signatures=np.unique(codes)

    def encode(vector):return sum(int(v)*int(p) for v,p in zip(vector,powers))
    def lookup(key):
        # Match dtype: a Python/int64 key can trigger a copy of the entire
        # uint32 array on every lookup in older NumPy releases.
        code=code_dtype(encode(key));low=int(np.searchsorted(codes,code,side='left'));high=int(np.searchsorted(codes,code,side='right'))
        return packed[low:high]
    def unpack(value):return int(value)>>16,int(value)&65535
    result=[];seen=set();tested_by_size={};stopped=False

    def accept(indices):
        nonlocal stopped
        selected=tuple(sorted((components[k][0],components[k][1]) for k in indices))
        if len({i for i,w in selected})!=len(selected) or selected in seen:return
        seen.add(selected)
        compatible=whole_mask
        if masks is not None:
            for i,w in selected:compatible&=masks[i]
            if any(not compatible&mask for mask in group_masks):return
        chosen=[canonical[i] for i,w in selected];weights=[w for i,w in selected]
        decoded=[(decoder[j]-sum(w*f[j] for w,f in zip(weights,chosen)))%modulus
                 for j in range(input_ports+1)]
        decoded.extend(weights)
        # Check the coefficient identity, not only sampled decoder values.
        if any((decoder[j]-sum(w*f[j] for w,f in zip(weights,chosen)))%modulus
               for j in range(input_ports+1,width+1)):
            raise AssertionError('decoder state mismatch')
        result.append(dict(forms=chosen,weights=weights,decoder=decoded,state_ports=len(chosen),
            decoder_unit=243//modulus if modulus in (27,81,243) else None,
            surviving_source_rows=([i for i in range(len(source_bits)) if compatible>>i&1]
                                   if masks is not None else None)))
        stopped=len(result)>=maximum

    for size in (1,2,3,4):
        before=len(result)
        if size==1:
            for a,(_,_,v) in enumerate(components):
                if v==target:accept((a,))
                if stopped:break
        elif size==2:
            for pair in lookup(target):
                accept(unpack(pair))
                if stopped:break
        elif size==3:
            for a,(_,_,v) in enumerate(components):
                needed=tuple((x-y)%modulus for x,y in zip(target,v))
                for pair in lookup(needed):
                    accept((a,*unpack(pair)))
                    if stopped:break
                if stopped:break
        else:
            for signature in signatures:
                if deadline is not None and time.monotonic()>=deadline:
                    stopped=True;break
                key=tuple((int(signature)//int(p))%modulus for p in powers)
                needed=tuple((x-y)%modulus for x,y in zip(target,key))
                if key>needed:continue
                for first in lookup(key):
                    for second in lookup(needed):
                        accept((*unpack(first),*unpack(second)))
                        if stopped:break
                    if stopped:break
                if stopped:break
        tested_by_size[size]=dict(returned=len(result)-before,enumeration_complete=not stopped)
        if stopped:break
    return result,dict(canonical_state_coordinates=len(canonical),weighted_coordinates=len(components),
        pair_entries=pair_count,pair_signatures=len(signatures),numeric_pair_storage=True,
        pair_signature_dtype=str(np.dtype(code_dtype)),
        conservative_pair_working_bytes=pair_count*(3*np.dtype(code_dtype).itemsize+24),
        projections_by_state_count=tested_by_size,shortlist_limit=maximum,
        complete_up_to_four_states=not stopped,coefficient_solver_used=False,
        joint_semantic_alias_compatibility_checked=masks is not None,
        scope='Affine images within supplied source-zero envelope only; not all arithmetic transversals')


def full_decoder_unit9(decoder):
    """Include the low-product Mt contribution, not merely the W correction.

    The original 243 right radix contains an additional 180*Mt. All state
    weights are multiples of 9, not necessarily 27. Dividing the correction
    by 9 gives coefficients modulo 27; dropping 180*Mt is NOT valid.
    """
    return full_decoder(decoder,9)


def full_decoder(decoder,unit):
    if len(decoder)!=13 or unit not in (1,3,9):raise ValueError('twelve-port decoder and exact divisor of nine required')
    modulus=243//unit
    result=[(27//unit)*int(d)%modulus for d in decoder]
    result[8]=(result[8]+180//unit)%modulus
    return tuple(result)


class ProjectedWindow:
    def __init__(self,parent,projection):
        q=tuple(parent['source_coefficients']);decoder=tuple(parent['source_decoder'])
        audit,_=verify_full_cell(q,decoder)
        self.projection=projection;self.decoder=tuple(projection['decoder'])
        self.decoder_unit=projection.get('decoder_unit') or 9
        if self.decoder_unit not in (1,3,9):raise ValueError('exact decoder unit divisor required')
        self.state_ports=projection['state_ports'];self.width=7+self.state_ports
        if not 1<=self.state_ports<=5:raise ValueError('finite projected state window required')
        self.bits,self.matrix=features(np.arange(1<<self.width,dtype=np.uint64),self.width)
        self.bits=self.bits.astype(np.int64)
        self.left=(241,3,3,9,9,27,27,81,81);self.lo=124
        base=(61,123,123,234,234,216,216,162,162)
        self.right=tuple((base[i]+self.decoder_unit*self.decoder[i+1])%243 if i<7 else base[i]
                         for i in range(9))+tuple(self.decoder_unit*w%243 for w in self.decoder[8:])
        self.ro=(238+self.decoder_unit*self.decoder[0])%243
        if not all(self.right[9:]):raise ValueError('projected decoder contains a hidden zero-weight state')
        self.full_right=self.right
        self.raw_right_indices=tuple(i for i in range(9) if self.full_right[i])
        self.removed_copy_ports=tuple(i for i in range(9) if not self.full_right[i])
        if any(i>=7 for i in self.removed_copy_ports):raise ValueError('free high-trit copy interface changed')
        self.total_variables=18+self.state_ports-len(self.removed_copy_ports)
        x=(self.lo+81+self.bits[:,:7]@np.asarray(self.left[:7]))%243
        y=(self.ro+162+self.bits[:,:7]@np.asarray(self.right[:7])+
           self.bits[:,7:]@np.asarray(self.right[9:]))%243
        self.valid=(x*y)%243==1
        # A unit inverse modulo3 has the same sign. Only valid zero states
        # require this property; unrestricted new radix weights may give
        # nonunit right values on invalid states, which must NOT be rejected.
        if np.any(x[self.valid]%3!=y[self.valid]%3):raise AssertionError('valid inverse unit sign mismatch')
        source_words=np.asarray(audit['raw_zero_words'],dtype=np.uint64)
        source=((source_words[:,None]>>np.arange(12,dtype=np.uint64))&1).astype(np.int64)
        states=np.column_stack([f[0]+source@np.asarray(f[1:]) for f in projection['forms']])
        good=np.all((states==0)|(states==1),axis=1)
        self.surviving_source_rows=np.flatnonzero(good).tolist()
        mapped=np.column_stack((source[good,:7],states[good]))
        self.seed_zeros=tuple(sorted(set(map(int,mapped@np.asarray([1<<i for i in range(self.width)])))))
        if not np.all(self.valid[list(self.seed_zeros)]):raise AssertionError('projection lost decoded product')
        residues=x%81
        self.groups=[list(np.flatnonzero(self.valid&(residues==r))) for r in sorted(set(map(int,residues)))]
        if len(self.groups)!=54 or any(not g for g in self.groups):raise AssertionError('missing semantic fibers')
        if any(not set(g).intersection(self.seed_zeros) for g in self.groups):raise AssertionError('source images lost coverage')
        self.source_zero_count=len(source)
        self.right=tuple(self.full_right[i] for i in self.raw_right_indices)+self.full_right[9:]
        self.shift=np.asarray(tuple(int(i in self.raw_right_indices) for i in range(7))+
                              (0,)*(self.matrix.shape[1]-7))

    def score(self,q):
        shifted=np.asarray(q,dtype=np.int64)+self.shift
        removed=len(self.removed_copy_ports)
        return max(2,int(np.abs(shifted).max())),20-2*removed+int(np.count_nonzero(shifted)),29-3*removed+int(np.abs(shifted).sum())

    def verify(self,q,require_all_source_images=False):
        if len(q)!=self.matrix.shape[1] or any(type(v) is not int for v in q) or max(map(abs,q))>10**6:return None
        energy=self.matrix@np.asarray(q,dtype=np.int64)
        if np.any(energy<(~self.valid).astype(int)):return None
        if require_all_source_images and np.any(energy[list(self.seed_zeros)]):return None
        if any(np.min(energy[g])!=0 for g in self.groups):return None
        return dict(exact_integer_cube_verified=True,assignments=1<<self.width,
            raw_zero_words=np.flatnonzero(energy==0).tolist(),minimum_invalid_energy=int(energy[~self.valid].min()),
            semantic_lower_unit_groups=54,
            surviving_source_images_retained=bool(np.all(energy[list(self.seed_zeros)]==0)),
            all_source_images_retained=bool(len(self.surviving_source_rows)==self.source_zero_count and
                                           np.all(energy[list(self.seed_zeros)]==0)),
            all_projected_source_images_retained=bool(np.all(energy[list(self.seed_zeros)]==0)))

    def compile(self,q):
        audit=self.verify(q)
        if audit is None:raise AssertionError('unverified projected separator')
        total=self.total_variables
        assembled,sharing=copy_shared_cell_coefficients(q,self.full_right[:9],self.full_right[9:])
        if sharing['total_variables']!=total:raise AssertionError('copy-sharing count mismatch')
        zeros=[];covered=set()
        for word in audit['raw_zero_words']:
            cell=tuple(word>>i&1 for i in range(self.width))
            for h,i in itertools.product((0,1),repeat=2):
                raw=(*cell[:7],h,i);right=(*(raw[j] for j in self.raw_right_indices),*cell[7:]);bits=(*raw,*right)
                x=(self.lo+sum(w*b for w,b in zip(self.left,raw)))%243
                y=(self.ro+sum(w*b for w,b in zip(self.right,right)))%243
                if x*y%243!=1:raise AssertionError('free high-trit alias changed product')
                covered.add((x,y));zeros.append(sum(b<<j for j,b in enumerate(bits)))
        if covered!={(u,pow(u,-1,243)) for u in range(243) if u%3}:raise AssertionError('missing unit pairs')
        if self.score(q)!=(max(map(abs,assembled)),sum(v!=0 for v in assembled),sum(map(abs,assembled))):
            raise AssertionError('copy-aware score mismatch')
        return dict(status='sat',mode='product',modulus=243,target=1,variables=total,existing_variables=total,
            auxiliary_bits=0,left_offset=self.lo,left_basis=self.left,right_offset=self.ro,right_basis=self.right,
            coefficients=assembled,cell_coefficients=q,cell_verification=audit,state_projection=self.projection,
            max_abs_coefficient=self.score(q)[0],nonzero_coefficients=self.score(q)[1],coefficient_l1=self.score(q)[2],
            expected_raw_zero_words=sorted(zeros),semantic_unit_pairs=162,
            removed_zero_weight_copy_ports=self.removed_copy_ports,
            removed_ports_replaced_by_existing_left_factor_bits=True,
            copy_sharing_polynomial_proof=sharing,
            source='collective state projection with exact decoder identity; nine copy penalties',
            composition_nonnegativity_proved=True,uniform_linear_recurrence_proved=False,
            global_variable_minimality_proved=False)


def source_transversals(window,maximum=32):
    groups=[sorted(set(g).intersection(window.seed_zeros),key=lambda w:(int(w).bit_count(),int(w)))
            for g in window.groups]
    count=math.prod(map(len,groups));charts=[window.seed_zeros];seen={window.seed_zeros}
    for selected in itertools.product(*groups):
        chart=tuple(sorted(selected))
        if chart in seen:continue
        seen.add(chart);charts.append(chart)
        if len(charts)>=maximum+1:break
    return charts,count


def solve(window,env,seconds,maximum_charts=32):
    import gurobipy as gp
    began=time.monotonic();row=dict(status='unknown',artificial_coefficient_box=False,
        variables=window.total_variables,cell_ports=window.width,projected_seed_zeros=len(window.seed_zeros),
        removed_zero_weight_copy_ports=window.removed_copy_ports,chart_checks=[])
    charts,count=source_transversals(window,maximum_charts);row['source_transversal_count']=count
    best=None
    with gp.Model('collective_state_projection',env=env) as model:
        model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
        model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=seconds
        coef=model.addMVar(window.matrix.shape[1],lb=-gp.GRB.INFINITY)
        model.addMConstr(window.matrix.astype(float),coef,gp.GRB.GREATER_EQUAL,(~window.valid).astype(float))
        zero_rows=None;selected_chart=None
        for chart in charts:
            remaining=seconds-(time.monotonic()-began)
            if remaining<=.02:break
            zero_rows=model.addMConstr(window.matrix[list(chart)].astype(float),coef,gp.GRB.EQUAL,np.zeros(len(chart)))
            model.setObjective(0);model.Params.TimeLimit=remaining;model.optimize()
            row['chart_checks'].append(dict(zero_rows=len(chart),numeric_status=int(model.Status),
                                           selected_zero_words=chart))
            row['feasibility_numeric_status']=int(model.Status)
            if model.SolCount:
                selected_chart=chart;break
            model.remove(zero_rows);model.update();zero_rows=None
        row['all_shortlisted_source_transversals_tested']=len(row['chart_checks'])==len(charts)
        for stage in ('feasibility','LP_copy_aware_maxQ'):
            if selected_chart is None or not model.SolCount:break
            for q in common_denominator_candidates(coef.X,window.matrix[list(selected_chart)],denominator_limit=256,maximum=10000):
                if window.verify(q) and (best is None or window.score(q)<window.score(best)):best=q
            remaining=seconds-(time.monotonic()-began)
            if stage=='feasibility' and remaining>.05:
                maximum=model.addVar(lb=2);model.addConstr(coef+window.shift<=maximum)
                model.addConstr(coef+window.shift>=-maximum);model.setObjective(maximum)
                model.Params.TimeLimit=remaining;model.optimize();row['norm_numeric_status']=int(model.Status)
                if model.SolCount:row['LP_assembled_maxQ']=float(maximum.X)
            else:break
    if best is not None:row.update(status='sat',coefficients=best,score=window.score(best),verification=window.verify(best))
    row['seconds']=time.monotonic()-began
    return row


def probe(source,output,*,seconds=75,maximum=96,per_window=.75,parent_name='merged',any_aliases=False,decoder_unit=9):
    import gurobipy as gp
    if not 0<seconds<=120 or not .1<=per_window<=3:raise ValueError('finite projection solve budget required')
    began=time.monotonic();parent=next(r for r in json.loads(source.read_text())['cells'] if r['name']==parent_name)
    form_key='mandatory_integer_affine_boolean_forms' if any_aliases else 'integer_affine_boolean_forms'
    source_bits=None;groups=None
    if any_aliases:
        source_words=np.asarray(parent['source_verification']['raw_zero_words'],dtype=np.uint64)
        source_bits=((source_words[:,None]>>np.arange(12,dtype=np.uint64))&1).astype(np.int64)
        groups=parent['semantic_source_groups']
    projections,proof=decoder_projections(parent[form_key],full_decoder(parent['source_decoder'],decoder_unit),
        maximum=maximum,modulus=243//decoder_unit,source_bits=source_bits,groups=groups,
        deadline=began+min(30,seconds/3))
    report=dict(format='cryptoqubo.collective-prime-power-state-projection.v1',status='running',parent=parent_name,
        projection_proof=proof,projections=projections,windows=[],public_catalog_mutated=False,any_source_aliases=any_aliases,
        full_state_decoder_includes_low_product_coefficient_180=True,
        decoder_weight_unit=decoder_unit,
        numerical_infeasibility_is_exact_proof=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report);best=None;best_window=None;seen=set()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for index,projection in enumerate(projections):
            remaining=seconds-(time.monotonic()-began)
            if remaining<=3:break
            window=ProjectedWindow(parent,projection)
            key=(window.decoder,window.seed_zeros)
            if key in seen:continue
            seen.add(key);row=solve(window,env,min(per_window,remaining-2));row['projection_index']=index
            report['windows'].append(row)
            if row['status']=='sat' and (best is None or (row['variables'],*row['score'])<(best['variables'],*best['score'])):
                best=row;best_window=window
            report['seconds']=time.monotonic()-began;atomic_json(output,report)
    if best is not None:
        leaf=best_window.compile(tuple(best['coefficients']))
        leaf['verification']=exact_sparse_affine_audit(leaf,maximum_width=24)
        if leaf['verification']['all_zero_words']!=leaf['expected_raw_zero_words']:
            raise AssertionError('complete leaf integer audit disagrees with composition')
        report.update(best_certificate=leaf,best_score=(leaf['variables'],*best['score']))
    report.update(status='complete',seconds=time.monotonic()-began,distinct_windows_tested=len(seen))
    atomic_json(output,report)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',required=True,type=Path);parser.add_argument('--output',required=True,type=Path)
    parser.add_argument('--seconds',default=75,type=float);parser.add_argument('--maximum',default=96,type=int)
    parser.add_argument('--per-window',default=.75,type=float);parser.add_argument('--parent',default='merged',choices=('merged','recharted'))
    parser.add_argument('--any-aliases',action='store_true')
    parser.add_argument('--decoder-unit',type=int,choices=(1,3,9),default=9)
    args=parser.parse_args();r=probe(args.source,args.output,seconds=args.seconds,maximum=args.maximum,
        per_window=args.per_window,parent_name=args.parent,any_aliases=args.any_aliases,decoder_unit=args.decoder_unit)
    print({k:r.get(k) for k in ('status','seconds','distinct_windows_tested','best_score')})
