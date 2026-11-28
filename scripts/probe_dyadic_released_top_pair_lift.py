"""Collectively resynthesize the two high states of the verified512 leaf.

Retain only the verified256 parent penalty; release the two subsequent gate
meanings. ALL512 decoded-valid words are then available, not just the256 old
zeros. Conditional LPs and a native ANY master select one representative per
unit. An exact integer domain multiplier repairs every omitted assignment;
the complete child cube and all unit pairs must pass an independent audit.
This finite architecture is not an all-width recurrence or a lower bound.
"""
from __future__ import annotations
import argparse
from dataclasses import fields
import itertools
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,restrict_coefficients,metrics
from scripts.probe_dyadic_joint_orbit_lift import geometry,certificate,required_semantic,child_decoder
from scripts.probe_dyadic_one_state_chart_lift import embed_parent,restore_parent_penalty
from scripts.derive_dyadic_contextual_gate_lift import gate_polynomial,apply_core_gauge,run as derive_two_cells
from scripts.derive_dyadic_quadratic_gate_lift import Signal
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates


def embed(q,width,target):
    return restrict_coefficients(q,tuple((i,0,1) for i in range(width)),target)


def released_domain(parent,states=1):
    if parent['modulus']!=512 or parent['variables']!=12 or parent.get('parent_modulus')!=256:
        raise ValueError('current independently verified contextual512 parent required')
    if states not in (1,2,3):raise ValueError('one/two target coordinates or three-coordinate positive control required')
    if len(parent.get('two_gate_cells',()))!=2:raise ValueError('exact two-cell provenance required')
    lower=compile_shared_inverse_leaf(256);lg=geometry(lower,2)
    retained=embed_parent(lg);assembled=list(retained)
    for j,row in enumerate(parent['two_gate_cells']):
        gate=Signal(**{f.name:row[f.name] for f in fields(Signal)})
        added=gate_polynomial(lg,gate,lg['old']+j)
        assembled=[int(a)+int(b) for a,b in zip(assembled,added)]
    mask=int(parent['selected_complement_gauge_word']);old=parent['variables']
    aliases=tuple((i,(mask>>i)&1,1-2*((mask>>i)&1)) for i in range(old))
    whole=restrict_coefficients(embed(tuple(assembled),lg['core'],old),aliases,old)
    if whole!=tuple(parent['coefficients']):raise AssertionError('cell decomposition no longer matches published parent')
    retained=restrict_coefficients(embed(retained,lg['core'],old),aliases,old)
    g=geometry(parent,states)
    old_words=np.arange(1 << old,dtype=np.uint64);_,old_matrix=features(old_words,old)
    domain_energy=old_matrix.astype(np.int64) @ np.asarray(retained,dtype=np.int64)
    if np.any(domain_energy<0):raise AssertionError('retained parent is not nonnegative')
    domain=domain_energy==0
    if np.any(g['parent_valid'] & ~domain):raise AssertionError('retained penalty excludes a valid semantic representation')
    care=(old_words[domain,None]+(np.arange(1 << states,dtype=np.uint64)[None,:] << old)).reshape(-1)
    _,care_matrix=features(care,g['core'])
    invalid=~g['parent_valid'][(care & ((1 << old)-1)).astype(np.int64)]
    repair_g=dict(g,parent=dict(variables=old,coefficients=retained))
    return dict(g=g,retained_old_coefficients=retained,repair_g=repair_g,
        care_words=care,care_matrix=care_matrix,invalid_matrix=care_matrix[invalid],
        retained_old_zero_words=int(domain.sum()),all_valid_old_words=int(g['parent_valid'].sum()),
        old_zero_words=len(g['parent_audit']['all_zero_words']),
        released_ports=(lg['old'],lg['old']+1),coefficient_decomposition_exact=True,
        every_decoded_valid_parent_representation_retained=True)


def branch_functions(case):
    g=case['g'];bits=g['phase_matrix'][:,1:]
    released=set(case['released_ports']);allowed=[i for i in range(g['old']) if i not in released]
    choices=[('zero',np.zeros(len(bits),dtype=np.int8)),('one',np.ones(len(bits),dtype=np.int8))]
    choices.extend((f'coordinate{i}',bits[:,i]) for i in allowed)
    priority=[(0,1,5),(0,2,4),(1,2,4),(0,1,4),(0,2,3)]
    triples=priority+[c for c in itertools.combinations(allowed,3) if c not in priority]
    for indices in triples:
        for phase in itertools.product((0,1),repeat=3):
            choices.append((f'maj{indices}/{phase}',((bits[:,indices]^np.asarray(phase)).sum(axis=1)>=2).astype(np.int8)))
    seen=set()
    for name,values in choices:
        key=np.packbits(values,bitorder='little').tobytes()
        if key not in seen:seen.add(key);yield name,values


def selected_face(case,phase,branch):
    """Choose a CORRECT semantic row, never an arbitrary invalid state."""
    g=case['g'];rhs=required_semantic(g,phase)
    desired=branch[g['parent_rows']]
    port=case['released_ports'][0]
    matches=(((g['words'] >> np.uint64(port)) & 1)==desired) & (rhs==0)
    selected=[]
    for rows in g['groups'].values():
        candidates=rows[matches[rows]]
        if not len(candidates):return None
        selected.append(int(candidates[0]))
    return np.asarray(selected,dtype=np.int64)


def accept(case,phase,values,selected):
    g=case['g'];matrix=g['matrix'];invalid=case['invalid_matrix']
    for bare in common_denominator_candidates(values,matrix[selected],maximum=100000,denominator_limit=256):
        q=np.asarray(bare,dtype=np.int64)
        if np.any(matrix.astype(np.int64) @ q < required_semantic(g,phase)):continue
        if len(invalid) and np.any(invalid.astype(np.int64) @ q < 1):continue
        restored,multiplier=restore_parent_penalty(case['repair_g'],bare)
        try:leaf=certificate(g,phase,restored)
        except ValueError:continue
        leaf.update(construction='collective_released_top_pair_any_parent_lift',
            retained_domain_parent_modulus=256,released_parent_cell_outputs=case['released_ports'],
            inherited_parent_zero_chart_required=False,
            all_decoded_valid_parent_representations_available=True,
            retained_domain_integer_multiplier=multiplier,
            uniform_linear_recurrence_proved=False,global_minimality_proved=False)
        return leaf
    return None


def control_seed(parent,output):
    record=derive_two_cells(parent,output,seconds=10)
    if record['status']!='verified_finite_lift':raise AssertionError('known two-state control not constructed')
    leaf=record['best_certificate'];mask=int(leaf['selected_complement_gauge_word'])
    un=apply_core_gauge(leaf,mask);phase=tuple(leaf['affine_high_lift_phase'])
    g=geometry(parent,2);decoder=child_decoder(g,phase)
    for k in ('left_offset','right_offset','left_weights','right_weights'):
        differs=(tuple(un[k])!=tuple(decoder[k]) if k.endswith('weights') else un[k]!=decoder[k])
        if differs:
            raise AssertionError('control geometry not aligned')
    aliases=tuple((i,0,1) for i in range(g['core']))+((None,0,0),)
    q=restrict_coefficients(un['coefficients'],aliases,g['core'])
    certificate(g,phase,q)
    energy=g['matrix'].astype(np.int64) @ np.asarray(q)
    selected=np.asarray([rows[np.flatnonzero(energy[rows]==0)[0]] for rows in g['groups'].values()])
    return q,phase,selected


def run(parent,output,seconds=95,states=1,joint_only=False,control=False):
    import gurobipy as gp
    if not 1 <= seconds <= 120 or control!=(states==2):
        raise ValueError('finite one-state target or explicit two-state control required')
    started=time.monotonic();deadline=started+seconds;case=released_domain(parent,states)
    g=case['g'];matrix=g['matrix'];invalid=case['invalid_matrix'];best=None;stages=[]
    seed=control_seed(parent,output.with_name(output.stem+'_seed.json')) if control else None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        counts={};tested=0
        phase_masks=[0,1<<9,1<<10,(1<<9)|(1<<10),1<<7,1<<8,1,2,3]
        # The existing free256 orbit flips the1024 carry. Adding512 to its
        # output weight cancels this and keeps it an energy-free controller.
        # This is a seed family ONLY; the joint master retains all phases.
        phases=[(0,*tuple((mask>>i)&1 for i in range(g['old'])))
                for mask in [m^(1<<11) for m in phase_masks]+phase_masks]
        for name,branch in (() if joint_only or control else branch_functions(case)):
            if time.monotonic()-started >= min(12,seconds/4) or best is not None:break
            for phase in phases:
                if deadline-time.monotonic()<.1:break
                selected=selected_face(case,phase,branch)
                if selected is None:continue
                with gp.Model('released_top_pair_fixed_face_LP',env=env) as model:
                    model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1
                    model.Params.TimeLimit=min(.5,deadline-time.monotonic());model.Params.FeasibilityTol=1e-9
                    q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                    model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,required_semantic(g,phase).astype(float))
                    model.addMConstr(invalid.astype(float),q,gp.GRB.GREATER_EQUAL,np.ones(len(invalid)))
                    model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                    model.setObjective(0);model.optimize();tested+=1
                    status=str(int(model.Status));counts[status]=counts.get(status,0)+1
                    if model.SolCount:
                        best=accept(case,phase,q.X,selected)
                        stages.append(dict(name='fixed_face_point',branch=name,phase=phase,verified=best is not None))
                    if best is not None:break
        stages.insert(0,dict(name='unbounded_ANY_transversal_LPs',tested=tested,numeric_status_counts=counts,
            all_old_zero_words_forced=False,complete_face_enumeration=False))
        if best is None and deadline-time.monotonic()>.2:
            with gp.Model('released_top_pair_joint_ANY',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.MIPFocus=1
                model.Params.TimeLimit=deadline-time.monotonic();model.Params.PreSOS1BigM=0
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                delta=model.addMVar(g['old']+1,vtype=gp.GRB.BINARY)
                residual=model.addMVar(len(g['carry']),vtype=gp.GRB.BINARY)
                wrap=model.addMVar(len(g['carry']),lb=0,ub=(g['old']+2)//2,vtype=gp.GRB.INTEGER)
                model.addConstr(g['phase_matrix'].astype(float) @ delta+g['carry']==residual+2*wrap)
                sign=1-2*g['state_parity'].astype(float)
                model.addConstr(matrix.astype(float) @ q >= sign*residual[g['parent_rows']]+g['state_parity'])
                model.addMConstr(invalid.astype(float),q,gp.GRB.GREATER_EQUAL,np.ones(len(invalid)))
                choose=model.addMVar(len(matrix),vtype=gp.GRB.BINARY)
                model.addConstr(choose <= (1-g['state_parity'])-sign*residual[g['parent_rows']])
                scalar_q=q.tolist()
                for row in range(len(matrix)):
                    model.addGenConstrIndicator(choose[row].item(),True,
                        gp.LinExpr(matrix[row].astype(float).tolist(),scalar_q),gp.GRB.EQUAL,0)
                for rows in g['groups'].values():model.addConstr(choose[rows].sum()==1)
                if not control:
                    # The retained lower domain ignores both released ports;
                    # their left weights are equal and both right weights0.
                    a,b=case['released_ports']
                    if (g['output_weights'][a],g['input_weights'][a])!=(g['output_weights'][b],g['input_weights'][b]):
                        raise AssertionError('unsafe exchange symmetry')
                    model.addConstr(q[a]<=q[b])
                if seed:
                    sq,sp,ss=seed;q.Start=np.asarray(sq,dtype=float);delta.Start=np.asarray(sp,dtype=float)
                    sr=(g['carry']+g['phase_matrix'].astype(np.int64) @ np.asarray(sp))%2
                    residual.Start=sr;wrap.Start=(g['carry']+g['phase_matrix'].astype(np.int64) @ np.asarray(sp)-sr)//2
                    chosen=np.zeros(len(matrix));chosen[ss]=1;choose.Start=chosen
                model.setObjective(0);model.optimize()
                stage=dict(name='joint_affine_ANY_released_pair',numeric_status=int(model.Status),
                    solutions=int(model.SolCount),nodes=float(model.NodeCount),seconds=float(model.Runtime),
                    seed_supplied=seed is not None,exact_UNSAT_certificate_exported=False)
                if model.SolCount:
                    phase=tuple(map(int,np.rint(delta.X)));selected=np.flatnonzero(choose.X>.5)
                    best=accept(case,phase,q.X,selected);stage['integer_certificate_recovered']=best is not None
                stages.append(stage)
    report=dict(format='cryptoqubo.released-top-pair-lift.v1',
        status='verified_finite_lift' if best else 'no_verified_incumbent',
        parent_modulus=512,modulus=1024,physical_variables=g['core']+1,states=states,auxiliary_bits=0,
        old_parent_zero_words=case['old_zero_words'],all_decoded_valid_parent_words=case['all_valid_old_words'],
        retained_lower_domain_words=case['retained_old_zero_words'],conditional_care_rows=len(case['care_words']),
        semantic_rows=len(matrix),conditional_invalid_rows=len(invalid),released_ports=case['released_ports'],
        coefficient_decomposition_exact=True,retained_domain_covers_every_valid_parent_word=True,
        representative_selection='ANY one zero per unit; all old two-state meanings released',
        stages=stages,control=control,joint_only=joint_only,
        global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,
        public_catalog_mutated=False,seconds=time.monotonic()-started)
    if best is not None:report['best_certificate']=best
    atomic_json(output,report)
    print({k:report[k] for k in ('status','physical_variables','conditional_care_rows','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seconds',type=float,default=95);p.add_argument('--control',action='store_true')
    p.add_argument('--joint-only',action='store_true');p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(compile_shared_inverse_leaf(512),a.output,a.seconds,2 if a.control else 1,a.joint_only,a.control)
