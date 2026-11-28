#!/usr/bin/env python3
"""Test majority/parity coordinate changes on verified compact243 zero charts.

On each seed zero, sigma=a+b+c-2Mt and tau=a+d+e-2Mu are Boolean.
The even parent radix weights permit exact affine substitutions without any
additional variable. This does NOT preserve nonnegativity off the seed chart:
we re-solve the full4096-word separator, with the actual decoded modular
product as the validity contract. Numeric infeasibility is not an exact proof.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.modular_qubo import _assemble_coefficients
from scripts.compile_ternary243_merged_leaf import compile_leaf,verify_full_cell
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.polish_ternary243_parent_portfolio import full_leaf_score,COPY_LINEAR_SHIFT
from scripts.search_ternary_merged_inverse_cell import complete_geometry
from scripts.wrap_affine_unit_leaf import exact_sparse_affine_audit


class RechartedWindow:
    def __init__(self,q,decoder,replace_mt=False,replace_mu=False,integer_shear=None):
        parent_audit,_=verify_full_cell(tuple(q),tuple(decoder))
        parent=compile_leaf(tuple(q),tuple(decoder))
        self.left=tuple(parent['left_basis']);self.lo=parent['left_offset']
        self.right=list(parent['right_basis']);self.ro=parent['right_offset']
        self.replacements=tuple(name for name,enabled in (('Mt',replace_mt),('Mu',replace_mu)) if enabled)
        for node,inputs,enabled in ((9,(0,1,2),replace_mt),(10,(0,3,4),replace_mu)):
            if not enabled:
                continue
            weight=self.right[node]
            if weight%2:
                raise ValueError('exact majority-to-parity rechart needs an even integer radix weight')
            half=weight//2
            for i in inputs:
                self.right[i]=(self.right[i]+half)%243
            self.right[node]=(-half)%243
        if integer_shear is not None:
            if replace_mt or replace_mu:
                raise ValueError('test integer shears separately from parity recharting')
            z,i,j=integer_shear
            if not (7<=z<12 and 0<=i<12 and 0<=j<12 and len({z,i,j})==3):
                raise ValueError('state shear requires three distinct existing ports')
            node=lambda k:k if k<7 else k+2
            weight=self.right[node(z)]
            self.right[node(i)]=(self.right[node(i)]-weight)%243
            self.right[node(j)]=(self.right[node(j)]+weight)%243
            self.replacements=(f'bit{z}+=bit{i}-bit{j}',)
        self.right=tuple(self.right)
        if not all(self.right):
            raise AssertionError('rechart introduced a hidden zero-weight auxiliary')
        self.bits,self.matrix,_=complete_geometry()
        seed=[]
        for word in parent_audit['raw_zero_words']:
            row=[word>>i&1 for i in range(12)]
            for node,inputs,enabled in ((7,(0,1,2),replace_mt),(8,(0,3,4),replace_mu)):
                if enabled:
                    parity=sum(row[i] for i in inputs)-2*row[node]
                    if parity not in (0,1):
                        raise AssertionError('seed majority did not decode a Boolean parity')
                    row[node]=parity
            if integer_shear is not None:
                z,i,j=integer_shear
                value=row[z]+row[i]-row[j]
                if value not in (0,1):
                    raise ValueError('integer shear is not Boolean on the complete seed zero chart')
                row[z]=value
            seed.append(sum(v<<i for i,v in enumerate(row)))
        self.seed_zeros=tuple(sorted(seed))
        if len(set(seed))!=len(seed):
            raise AssertionError('seed coordinate transformation must be bijective')
        # Choose h=1,i=0, i.e. the free high trit w=0. All high-trit aliases
        # preserve the modular relation since Y-X is divisible by3.
        self.x=self.lo+81+self.bits[:,:7]@np.asarray(self.left[:7])
        self.y=self.ro+162+self.bits[:,:7]@np.asarray(self.right[:7])+self.bits[:,7:]@np.asarray(self.right[9:])
        if np.any(self.x%3!=self.y%3):
            raise AssertionError('high-trit independence requires common unit sign')
        self.valid=(self.x*self.y-1)%243==0
        if not np.all(self.valid[list(self.seed_zeros)]):
            raise AssertionError('affine coordinate change failed to preserve the seed modular product')
        self.groups=[list(np.flatnonzero(self.valid&(self.x%81==residue))) for residue in sorted(set(map(int,self.x%81)))]
        if len(self.groups)!=54 or any(not group for group in self.groups):
            raise AssertionError('recharted coordinates must cover all54 lower-unit fibers')

    def verify(self,q,retain_seed=True):
        if len(q)!=79 or any(type(v) is not int for v in q) or max(map(abs,q))>10**6:
            return None
        energy=self.matrix@np.asarray(q,dtype=np.int64)
        if np.any(energy<(~self.valid).astype(int)):
            return None
        if retain_seed and np.any(energy[list(self.seed_zeros)]):
            return None
        if any(np.min(energy[group])!=0 for group in self.groups):
            return None
        zeros=np.flatnonzero(energy==0)
        return dict(assignments=4096,raw_zero_words=zeros.tolist(),
            semantic_lower_unit_groups=54,minimum_invalid_energy=int(energy[~self.valid].min()),
            exact_integer_cube_verified=True,seed_zero_image_retained=retain_seed)

    def compile(self,q,retain_seed=True):
        audit=self.verify(q,retain_seed)
        if audit is None:
            raise AssertionError('unverified recharted coefficients')
        nodes=(*range(9,16),*range(18,23))
        linear=[1]*18+[0]*5;pairs={(i,9+i):-2 for i in range(9)}
        for node,value in zip(nodes,q[:12]):
            linear[node]+=value
        for (i,j),value in zip(itertools.combinations(nodes,2),q[12:-1]):
            pairs[i,j]=pairs.get((i,j),0)+value
        assembled=tuple(_assemble_coefficients(23,0,linear,pairs,q[-1]))
        zeros=[];covered=set()
        for word in audit['raw_zero_words']:
            cell=tuple(word>>i&1 for i in range(12))
            for h,i in itertools.product((0,1),repeat=2):
                raw=(*cell[:7],h,i);right=(*raw,*cell[7:]);bits=(*raw,*right)
                x=(self.lo+sum(w*b for w,b in zip(self.left,raw)))%243
                y=(self.ro+sum(w*b for w,b in zip(self.right,right)))%243
                if x*y%243!=1:
                    raise AssertionError('free high-trit alias invalidated the modular product')
                covered.add((x,y));zeros.append(sum(b<<j for j,b in enumerate(bits)))
        if covered!={(u,pow(u,-1,243)) for u in range(243) if u%3}:
            raise AssertionError('recharted leaf missed a243 unit pair')
        score=full_leaf_score(q)
        if score!=(max(map(abs,assembled)),sum(v!=0 for v in assembled),sum(map(abs,assembled))):
            raise AssertionError('copy-aware score mismatch')
        return dict(status='sat',mode='product',modulus=243,target=1,variables=23,existing_variables=23,
            auxiliary_bits=0,left_offset=self.lo,left_basis=self.left,right_offset=self.ro,right_basis=self.right,
            coefficients=assembled,max_abs_coefficient=score[0],nonzero_coefficients=score[1],coefficient_l1=score[2],
            state_coordinate_replacements=self.replacements,cell_coefficients=q,cell_verification=audit,
            expected_raw_zero_words=sorted(zeros),semantic_unit_pairs=162,
            source='finite exact Boolean state-coordinate rechart and nine copy penalties',
            uniform_linear_recurrence_proved=False,global_variable_minimality_proved=False,
            global_coefficient_optimality_proved=False,raw_input_aliases_need_not_all_be_accepted=True)

    def technology(self):
        def audit(q,_labels):
            verified=self.verify(q,retain_seed=False)
            if verified is None:
                return None
            return dict(status='sat',coefficients=q,score=full_leaf_score(q),
                verification=verified,state_coordinate_replacements=self.replacements,
                fixed_seed_zero_equations_enforced=False,hidden_auxiliaries=0)
        return (),lambda _labels:(self.bits,self.matrix,self.valid,self.groups),audit,3,1,23


def integer_state_shears(q,decoder):
    base=RechartedWindow(q,decoder);bits=base.bits[list(base.seed_zeros)]
    result=[]
    for z in range(7,12):
        for i,j in itertools.permutations([v for v in range(12) if v!=z],2):
            changed=bits[:,z]+bits[:,i]-bits[:,j]
            if not np.all((changed==0)|(changed==1)) or not np.any(changed!=bits[:,z]):
                continue
            try:
                RechartedWindow(q,decoder,integer_shear=(z,i,j))
            except (ValueError,AssertionError):
                continue
            result.append((z,i,j))
    return result


def solver_free_integer_state_shear(q,shear):
    """Pull back a CERTIFIED nonnegative12-bit QUBO through z'=z+u-v.

    The inverse old coordinate t=z'-u+v is integer. Other old coordinates
    stay Boolean. If t is outside{0,1}, compare Q(t) with Q(0) or Q(1):
    its possible decrease is at most B*dist(t,{0,1}), where B bounds the
    affine coefficient of t. Adding K*t*(t-1), K=ceil((B+1)/2), makes every
    such point strictly positive. The result remains quadratic, has NO new
    variable, and its zeros are exactly the Boolean pullback of old zeros.
    Semantic completeness still needs the seed-image coverage check above.
    This is a finite coordinate compiler, NOT a modulus/width-lift theorem.
    """
    if len(q)!=79 or any(type(value) is not int for value in q):
        raise ValueError('integer twelve-port QUBO required')
    z,u,v=shear
    if not (0<=min(shear) and max(shear)<12 and len(set(shear))==3):
        raise ValueError('three distinct existing coordinates required')
    old_pairs=dict(zip(itertools.combinations(range(12),2),q[12:-1]))
    row=[value for (i,j),value in old_pairs.items() if z in (i,j)]
    slope_min=q[z]+sum(value for value in row if value<0)
    slope_max=q[z]+sum(value for value in row if value>0)
    bound=max(abs(slope_min),abs(slope_max));weight=(bound+2)//2
    linear=[0]*12;pairs={}

    def add_product(i,j,value):
        if i==j:linear[i]+=value
        else:
            key=tuple(sorted((i,j)));pairs[key]=pairs.get(key,0)+value

    def expression(node):
        return ((z,1),(u,-1),(v,1)) if node==z else ((node,1),)

    for node,value in enumerate(q[:12]):
        for target,sign in expression(node):linear[target]+=value*sign
    for (i,j),value in old_pairs.items():
        for a,sa in expression(i):
            for b,sb in expression(j):add_product(a,b,value*sa*sb)
    # (z'-u+v)^2-(z'-u+v) on the Boolean cube.
    linear[u]+=2*weight
    add_product(z,u,-2*weight);add_product(z,v,2*weight);add_product(u,v,-2*weight)
    result=tuple(_assemble_coefficients(12,0,linear,pairs,q[-1]))
    return result,dict(inverse_integer_coordinate=(z,u,v),slope_bound=bound,
        integer_domain_penalty_weight=weight,variables_added=0,coefficient_solver_used=False,
        requires_certified_nonnegative_source=True,uniform_width_recurrence_proved=False)


def solve(window,env,seconds=2):
    import gurobipy as gp
    began=time.monotonic();record=dict(status='unknown',state_coordinate_replacements=window.replacements,
        seed_zero_count=len(window.seed_zeros),arithmetic_valid_words=int(window.valid.sum()),
        artificial_coefficient_box=False,numeric_infeasibility_is_exact_proof=False)
    best=None
    # Feasibility first; no maxQ restriction. Then minimize the assembled norm.
    with gp.Model('recharted243_full_cube',env=env) as model:
        model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
        model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=seconds
        coef=model.addMVar(79,lb=-gp.GRB.INFINITY)
        model.addMConstr(window.matrix.astype(float),coef,gp.GRB.GREATER_EQUAL,(~window.valid).astype(float))
        model.addMConstr(window.matrix[list(window.seed_zeros)].astype(float),coef,gp.GRB.EQUAL,np.zeros(len(window.seed_zeros)))
        model.setObjective(0);model.optimize();record['feasibility_numeric_status']=int(model.Status)
        if model.SolCount:
            for stage in ('feasibility','LP_copy_aware_maxQ'):
                for candidate in common_denominator_candidates(coef.X,window.matrix[list(window.seed_zeros)],denominator_limit=256,maximum=10**6):
                    q=tuple(map(int,candidate))
                    if window.verify(q) is not None and (best is None or full_leaf_score(q)<full_leaf_score(best)):
                        best=q
                remaining=seconds-(time.monotonic()-began)
                if stage=='feasibility' and remaining>.1:
                    maximum=model.addVar(lb=2)
                    model.addConstr(coef+COPY_LINEAR_SHIFT<=maximum)
                    model.addConstr(coef+COPY_LINEAR_SHIFT>=-maximum)
                    model.setObjective(maximum);model.Params.TimeLimit=remaining;model.optimize()
                    record['norm_numeric_status']=int(model.Status)
                    if model.SolCount:
                        record['LP_assembled_maxQ']=float(maximum.X)
                    else:
                        break
                else:
                    break
    if best is not None:
        record.update(status='sat',coefficients=best,score=full_leaf_score(best),cell_verification=window.verify(best))
    record['seconds']=time.monotonic()-began
    return record


def probe(source,output,seconds=75,per_window=2):
    import gurobipy as gp
    if not 0<seconds<=90 or not .25<=per_window<=5:
        raise ValueError('finite bounded window probe required')
    began=time.monotonic();parents=json.loads(source.read_text())['parents']
    report=dict(format='cryptoqubo.ternary243-state-rechart.v1',status='running',windows=[],
        scope='Fixed23-variable majority/parity coordinate rechart; every seed zero retained; no global infeasibility claim',
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    best=None;best_window=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for parent in parents:
            for mt,mu in ((False,False),(True,False),(False,True),(True,True)):
                remaining=seconds-(time.monotonic()-began)
                if remaining<=2:
                    break
                try:
                    window=RechartedWindow(parent['coefficients'],parent['decoder_coefficients'],mt,mu)
                except ValueError as exc:
                    report['windows'].append(dict(parent_id=parent['id'],replacements=[mt,mu],status='inapplicable',reason=str(exc)))
                    continue
                row=solve(window,env,min(per_window,remaining-1));row['parent_id']=parent['id']
                report['windows'].append(row)
                if row['status']=='sat' and (best is None or tuple(row['score'])<tuple(best['score'])):
                    best=row;best_window=window
                report['seconds']=time.monotonic()-began;atomic_json(output,report)
            if seconds-(time.monotonic()-began)<=2:
                break
    if best is not None:
        leaf=best_window.compile(tuple(best['coefficients']))
        leaf['verification']=exact_sparse_affine_audit(leaf,maximum_width=24)
        if leaf['verification']['all_zero_words']!=leaf['expected_raw_zero_words']:
            raise AssertionError('full8388608-word audit disagrees with recharted copy composition')
        report.update(best_score=best['score'],best_certificate=leaf)
    report.update(status='complete',seconds=time.monotonic()-began)
    atomic_json(output,report)
    return report


def probe_any(source,output,seconds=75,per_window=3,offset=0,stride=1):
    from scripts.search_ternary_any_energy_faces import search
    if not 0<seconds<=90 or not 2<per_window<=8 or not 0<=offset<stride<=4:
        raise ValueError('bounded ANY coordinate probe required')
    began=time.monotonic();parents=json.loads(source.read_text())['parents'][offset::stride]
    report=dict(format='cryptoqubo.ternary243-state-rechart-any.v1',status='running',windows=[],
        scope='Fixed23-variable parity coordinate changes; only ANY54 lower-unit coverage required, not the old zero chart',
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    best=None;best_window=None
    for parent in parents:
        for mt,mu in ((True,False),(False,True),(True,True)):
            remaining=seconds-(time.monotonic()-began)
            if remaining<=2.1:
                break
            try:
                window=RechartedWindow(parent['coefficients'],parent['decoder_coefficients'],mt,mu)
            except ValueError as exc:
                report['windows'].append(dict(parent_id=parent['id'],replacements=[mt,mu],status='inapplicable',reason=str(exc)))
                continue
            result=search('243-rechart',seconds=min(per_window,remaining),random_seed=17+len(report['windows']),
                max_charts=1,restarts=8,technology=window.technology())
            row=dict(parent_id=parent['id'],state_coordinate_replacements=window.replacements,face_search=result)
            report['windows'].append(row)
            if result['status']=='sat':
                certificate=result['certificates'][0]
                if best is None or tuple(certificate['score'])<tuple(best['score']):
                    best=certificate;best_window=window
            report['seconds']=time.monotonic()-began;atomic_json(output,report)
        if seconds-(time.monotonic()-began)<=2.1:
            break
    if best is not None:
        leaf=best_window.compile(tuple(best['coefficients']),retain_seed=False)
        leaf['verification']=exact_sparse_affine_audit(leaf,maximum_width=24)
        if leaf['verification']['all_zero_words']!=leaf['expected_raw_zero_words']:
            raise AssertionError('full8388608-word audit disagrees with ANY recharted copy composition')
        report.update(best_score=best['score'],best_certificate=leaf)
    report.update(status='complete',seconds=time.monotonic()-began)
    atomic_json(output,report)
    return report


def probe_shears(output,seconds=75):
    import gurobipy as gp
    from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL as q,TERNARY243_MERGED_CORRECTION_DECODER as decoder
    from scripts.search_ternary_any_energy_faces import search
    if not 0<seconds<=90:
        raise ValueError('finite state-shear window probe required')
    began=time.monotonic();candidates=integer_state_shears(q,decoder)
    report=dict(format='cryptoqubo.ternary243-integer-state-shear.v1',status='running',
        candidates=candidates,windows=[],public_catalog_mutated=False,
        scope='All single z+=u-v Boolean integer shears on the published64-zero chart; nonzero radix ports only',
        uniform_linear_recurrence_proved=False)
    best=None;best_window=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for shear in candidates:
            remaining=seconds-(time.monotonic()-began)
            if remaining<5:
                break
            window=RechartedWindow(q,decoder,integer_shear=shear)
            row=solve(window,env,min(2,remaining-1));row['integer_shear']=shear
            if row['status']!='sat':
                face=search('243-integer-shear',seconds=min(3,remaining-2),random_seed=len(report['windows']),
                    max_charts=1,restarts=8,technology=window.technology())
                row['ANY_face_search']=face
                if face['status']=='sat':
                    cert=face['certificates'][0]
                    row.update(status='sat',coefficients=cert['coefficients'],score=cert['score'],retain_seed=False)
            else:
                row['retain_seed']=True
            report['windows'].append(row)
            if row['status']=='sat' and (best is None or tuple(row['score'])<tuple(best['score'])):
                best=row;best_window=window
            report['seconds']=time.monotonic()-began;atomic_json(output,report)
    if best is not None:
        leaf=best_window.compile(tuple(best['coefficients']),retain_seed=best['retain_seed'])
        leaf['verification']=exact_sparse_affine_audit(leaf,maximum_width=24)
        if leaf['verification']['all_zero_words']!=leaf['expected_raw_zero_words']:
            raise AssertionError('full8388608-word audit disagrees with integer-shear copy composition')
        report.update(best_score=best['score'],best_certificate=leaf)
    report.update(status='complete',seconds=time.monotonic()-began)
    atomic_json(output,report)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=75);parser.add_argument('--per-window',type=float,default=2)
    parser.add_argument('--any-coverage',action='store_true');parser.add_argument('--offset',type=int,default=0)
    parser.add_argument('--stride',type=int,default=1)
    parser.add_argument('--integer-shears',action='store_true')
    args=parser.parse_args()
    if args.integer_shears:
        result=probe_shears(args.output,args.seconds)
    elif args.source is None:
        parser.error('--source required unless --integer-shears')
    elif args.any_coverage:
        result=probe_any(args.source,args.output,args.seconds,args.per_window,args.offset,args.stride)
    else:
        result=probe(args.source,args.output,args.seconds,args.per_window)
    print({key:result.get(key) for key in ('status','seconds','best_score')})
