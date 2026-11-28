"""Project paired high controllers out of a released-state feasibility search.

For odd XY=1 mod2**r, X=Y mod8. A paired shift (X,Y)->
(X-a,Y+a), with a divisible by2**(r-3) and a*a divisible by2**r,
does not change the child predicate. This removes two energy coordinates,
NOT two physical decoder bits. The finite family fixes their lift phases
accordingly; it is a restricted subfamily, not a general infeasibility test.
All accepted points are reconstructed as integer FULL-width polynomials and
audited on the complete child cube, including every omitted assignment.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,restrict_coefficients
from scripts.probe_dyadic_joint_orbit_lift import geometry,required_semantic,certificate
from scripts.probe_dyadic_one_state_chart_lift import restore_parent_penalty
from scripts.probe_dyadic_released_top_pair_lift import released_domain,branch_functions,selected_face,control_seed
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates


def project_words(words,indices):
    result=np.zeros(len(words),dtype=np.uint64)
    for j,i in enumerate(indices):result |= ((words >> np.uint64(i)) & 1) << np.uint64(j)
    return result


def zero_state_arithmetic_certificates(parent):
    """Export exact arithmetic obstructions, not numerical QUBO negatives.

    Split by delta9 XORdelta10. When both adjusted carries agree, unit
    coverage forces an affine equation; otherwise one representative works.
    A checked XOR of necessary equations yielding0=1 rules out ONLY this
    fixed decoder/affine-orbit architecture with no new correction state.
    """
    g=geometry(parent,0);a,b=(9,10);records=[]
    if g['old']!=12 or g['modulus']!=512:raise ValueError('current512 decoder geometry required')
    for difference in (0,1):
        equations=[dict(kind='released_pair_phase',mask=(1<<(a+1))|(1<<(b+1)),rhs=difference)]
        for unit,rows in g['groups'].items():
            if len(rows)!=2:raise AssertionError('expected exactly two semantic representatives per old unit')
            x,y=map(int,rows);wa,wb=int(g['words'][x]),int(g['words'][y])
            if wa^wb!=(1<<a)|(1<<b):raise AssertionError('released-port pair is not the complete representative fiber')
            if int(g['carry'][x])^int(g['carry'][y])==difference:
                equations.append(dict(kind='necessary_unit_coverage',unit=int(unit),mask=1|(wa<<1),
                    rhs=int(g['carry'][x]),representative_words=(wa,wb),carry_pair=(int(g['carry'][x]),int(g['carry'][y]))))
        pivots={};witness=None
        for j,row in enumerate(equations):
            mask=int(row['mask']);rhs=int(row['rhs']);trail=1<<j
            while mask:
                pivot=mask.bit_length()-1
                if pivot not in pivots:pivots[pivot]=(mask,rhs,trail);break
                pm,pr,pt=pivots[pivot];mask^=pm;rhs^=pr;trail^=pt
            if not mask and rhs:
                witness=[equations[i] for i in range(len(equations)) if (trail>>i)&1]
                break
        xm=xr=0
        for row in witness or ():xm^=int(row['mask']);xr^=int(row['rhs'])
        if witness is not None and (xm!=0 or xr!=1):raise AssertionError('invalid XOR contradiction export')
        records.append(dict(released_phase_difference=difference,necessary_equations=len(equations),
            elimination_rank_before_contradiction=len(pivots),exact_contradiction=witness is not None,
            contradiction_equations=witness,xor_coefficient_mask=xm,xor_rhs=xr))
    return dict(format='cryptoqubo.zero-state-arithmetic-certificates.v1',parent_modulus=512,modulus=1024,
        physical_variables=13,parent_decoder_variables=12,correction_state_bits=0,free_inverse_orbit_bits=1,
        both_phase_difference_cases_exactly_contradict=all(r['exact_contradiction'] for r in records),
        cases=records,scope='fixed published512 decoders, arbitrary Boolean affine high-lift phase, no new correction state',
        quadratic_separator_not_needed_for_this_negative=True,global_leaf_minimality_proved=False,
        public_catalog_mutated=False)


def projected_domain(parent,states=1):
    full=released_domain(parent,states);g=full['g'];m=g['modulus'];child=2*m
    fixed=np.zeros(g['old']+1,dtype=np.int8);controllers=[]
    for i,(x,y) in enumerate(zip(g['output_weights'],g['input_weights'])):
        magnitude=min(int(y)%child,(-int(y))%child)
        if magnitude==0 or magnitude<child//8:continue
        if magnitude & (magnitude-1) or magnitude*magnitude%child:continue
        if int(x)%m != (-int(y))%m:continue
        difference=(-int(y)-int(x))%child
        if difference not in (0,m):raise AssertionError('non-Boolean controller phase')
        fixed[i+1]=difference//m;controllers.append(i)
    if tuple(controllers)!=(6,11):
        raise AssertionError('this finite current512 projection requires precisely the verified two controllers')
    active_old=tuple(i for i in range(g['old']) if i not in controllers)
    active=active_old+tuple(range(g['old'],g['core']))
    # Prove the retained polynomial is independent of the projected ports,
    # coefficientwise, not merely on its observed zero chart.
    aliases=tuple((None,0,0) if i in controllers else (i,0,1) for i in range(g['old']))
    if restrict_coefficients(full['retained_old_coefficients'],aliases,g['old'])!=tuple(full['retained_old_coefficients']):
        raise AssertionError('retained domain depends on a proposed free controller')
    old_words=g['words'][::1<<states]
    projected_old=project_words(old_words,active_old)
    unique,first,inverse,counts=np.unique(projected_old,return_index=True,return_inverse=True,return_counts=True)
    adjusted=(g['carry']+g['phase_matrix'].astype(np.int64) @ fixed)%2
    if np.any(adjusted!=adjusted[first][inverse]) or np.any(counts!=4):
        raise AssertionError('controller projection is not an exact arithmetic orbit')
    old=len(active_old);core=len(active)
    words=(unique[:,None]+(np.arange(1<<states,dtype=np.uint64)[None,:] << old)).reshape(-1)
    _,matrix=features(words,core)
    old_bits=((unique[:,None] >> np.arange(old,dtype=np.uint64)) & 1).astype(np.int8)
    # Removing the top two signed binary input bits leaves one group per
    # bounded odd input below128. Every group lifts to four parent units.
    original_bits=g['phase_matrix'][first,1:].astype(np.int64)
    inputs=(g['input_offset']+original_bits @ np.asarray(g['input_weights']))%(m//4)
    groups={int(a):np.flatnonzero(np.repeat(inputs==a,1<<states)) for a in range(1,m//4,2)}
    if any(not len(rows) for rows in groups.values()):raise AssertionError('projected input coverage incomplete')
    reduced=dict(old=old,core=core,states=states,words=words,matrix=matrix,
        phase_matrix=np.column_stack((np.ones(len(unique),dtype=np.int8),old_bits)),
        carry=adjusted[first].astype(np.int8),parent_rows=np.repeat(np.arange(len(unique)),1<<states),
        state_parity=np.tile(np.asarray([s.bit_count()%2 for s in range(1<<states)],dtype=np.int8),len(unique)),
        groups=groups)
    care_projection=project_words(full['care_words'],active)
    care,care_first,care_inverse,care_counts=np.unique(care_projection,return_index=True,return_inverse=True,return_counts=True)
    invalid=~g['parent_valid'][(full['care_words'] & ((1<<g['old'])-1)).astype(np.int64)]
    if np.any(invalid!=invalid[care_first][care_inverse]) or np.any(care_counts!=4):
        raise AssertionError('projected invalid care words are not complete or uniform')
    _,care_matrix=features(care,core)
    reduced_case=dict(g=reduced,invalid_matrix=care_matrix[invalid[care_first]],care_words=care,
        released_ports=tuple(active_old.index(i) for i in full['released_ports']))
    return dict(full=full,reduced=reduced_case,active_old=active_old,active=active,
        controllers=tuple(controllers),fixed_phase=tuple(map(int,fixed)),
        semantic_projection_inverse=inverse,semantic_projection_first=first,
        controller_orbit_size=4,physical_variables=g['core']+1)


def expand_phase(case,phase):
    reduced=case['reduced']['g']
    if len(phase)!=reduced['old']+1 or any(int(v) not in (0,1) for v in phase):raise ValueError('Boolean reduced phase required')
    result=list(case['fixed_phase']);result[0]=int(phase[0])
    for j,i in enumerate(case['active_old']):result[i+1]=int(phase[j+1])
    return tuple(result)


def expand_polynomial(case,q):
    return restrict_coefficients(tuple(map(int,q)),tuple((i,0,1) for i in case['active']),case['full']['g']['core'])


def accept(case,phase,values,selected):
    reduced=case['reduced'];g=reduced['g'];fg=case['full']['g']
    for q in common_denominator_candidates(values,g['matrix'][selected],maximum=100000,denominator_limit=256):
        energy=g['matrix'].astype(np.int64) @ np.asarray(q,dtype=np.int64)
        if np.any(energy<required_semantic(g,phase)):continue
        if np.any(reduced['invalid_matrix'].astype(np.int64) @ np.asarray(q,dtype=np.int64)<1):continue
        bare=expand_polynomial(case,q);fp=expand_phase(case,phase)
        # Independently recheck FULL care rows, not just the projected model.
        if np.any(fg['matrix'].astype(np.int64) @ np.asarray(bare)<required_semantic(fg,fp)):continue
        if np.any(case['full']['invalid_matrix'].astype(np.int64) @ np.asarray(bare)<1):continue
        restored,multiplier=restore_parent_penalty(case['full']['repair_g'],bare)
        try:leaf=certificate(fg,fp,restored)
        except ValueError:continue
        leaf.update(construction='projected_collective_released_top_pair_any_lift',
            retained_domain_parent_modulus=256,projected_energy_controller_ports=case['controllers'],
            controller_bits_retained_in_physical_variable_count=True,
            exact_controller_orbit_size=4,retained_domain_integer_multiplier=multiplier,
            all_decoded_valid_parent_representations_available=True,
            inherited_parent_zero_chart_required=False,
            uniform_linear_recurrence_proved=False,global_minimality_proved=False)
        return leaf
    return None


def projected_control(case,parent,output):
    if case['reduced']['g']['states']!=2:raise ValueError('two-state positive control required')
    q,phase,_=control_seed(parent,output)
    if any(phase[i+1]!=case['fixed_phase'][i+1] for i in case['controllers']):
        raise AssertionError('known control has incompatible paired high-bit lifts')
    aliases=tuple((None,0,0) if i not in case['active'] else (case['active'].index(i),0,1)
                  for i in range(case['full']['g']['core']))
    reduced_q=restrict_coefficients(q,aliases,case['reduced']['g']['core'])
    if expand_polynomial(case,reduced_q)!=tuple(q):raise AssertionError('control energy depends on projected controllers')
    rp=(phase[0],*tuple(phase[i+1] for i in case['active_old']))
    g=case['reduced']['g'];energy=g['matrix'].astype(np.int64) @ np.asarray(reduced_q)
    selected=np.asarray([rows[np.flatnonzero(energy[rows]==0)[0]] for rows in g['groups'].values()])
    return reduced_q,rp,selected


def run(parent,output,seconds=95,control=False,joint_only=False):
    import gurobipy as gp
    if not 1<=seconds<=120:raise ValueError('finite bounded campaign required')
    started=time.monotonic();deadline=started+seconds;case=projected_domain(parent,2 if control else 1)
    reduced=case['reduced'];g=reduced['g'];matrix=g['matrix'];invalid=reduced['invalid_matrix']
    stages=[];best=None;seed=projected_control(case,parent,output.with_name(output.stem+'_seed.json')) if control else None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        counts={};tested=0
        masks=[0,1<<8,1<<9,(1<<8)|(1<<9),1<<6,1<<7,1,2,3]
        phases=[(0,*tuple((mask>>i)&1 for i in range(g['old']))) for mask in masks]
        for name,branch in (() if joint_only or control else branch_functions(reduced)):
            if time.monotonic()-started>=min(15,seconds/4) or best is not None:break
            for phase in phases:
                if deadline-time.monotonic()<.1:break
                selected=selected_face(reduced,phase,branch)
                if selected is None:continue
                with gp.Model('projected_any_fixed_face_LP',env=env) as model:
                    model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
                    model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=min(.5,deadline-time.monotonic())
                    q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                    model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,required_semantic(g,phase).astype(float))
                    model.addMConstr(invalid.astype(float),q,gp.GRB.GREATER_EQUAL,np.ones(len(invalid)))
                    model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                    model.setObjective(0);model.optimize();tested+=1
                    key=str(int(model.Status));counts[key]=counts.get(key,0)+1
                    if model.SolCount:
                        best=accept(case,phase,q.X,selected)
                        stages.append(dict(name='fixed_face_point',branch=name,phase=phase,integer_verified=best is not None))
                    if best is not None:break
        stages.insert(0,dict(name='unbounded_projected_ANY_face_LPs',tested=tested,numeric_status_counts=counts,
            complete_face_enumeration=False,old_zero_chart_not_forced=True))
        if best is None and deadline-time.monotonic()>.2:
            with gp.Model('projected_joint_affine_ANY',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.MIPFocus=1
                model.Params.PreSOS1BigM=0;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                model.Params.TimeLimit=deadline-time.monotonic()
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                delta=model.addMVar(g['old']+1,vtype=gp.GRB.BINARY)
                residual=model.addMVar(len(g['carry']),vtype=gp.GRB.BINARY)
                wrap=model.addMVar(len(g['carry']),lb=0,ub=(g['old']+2)//2,vtype=gp.GRB.INTEGER)
                model.addConstr(g['phase_matrix'].astype(float) @ delta+g['carry']==residual+2*wrap)
                sign=1-2*g['state_parity'].astype(float)
                model.addConstr(matrix.astype(float) @ q>=sign*residual[g['parent_rows']]+g['state_parity'])
                model.addMConstr(invalid.astype(float),q,gp.GRB.GREATER_EQUAL,np.ones(len(invalid)))
                choose=model.addMVar(len(matrix),vtype=gp.GRB.BINARY)
                model.addConstr(choose<=(1-g['state_parity'])-sign*residual[g['parent_rows']])
                scalar_q=q.tolist()
                for i in range(len(matrix)):
                    model.addGenConstrIndicator(choose[i].item(),True,
                        gp.LinExpr(matrix[i].astype(float).tolist(),scalar_q),gp.GRB.EQUAL,0)
                for rows in g['groups'].values():model.addConstr(choose[rows].sum()==1)
                if not control:
                    # Complementing the NEW correction state toggles the
                    # constant high phase. Fix that exact gauge, not maxQ.
                    model.addConstr(delta[0]==0)
                    a,b=reduced['released_ports'];model.addConstr(q[a]<=q[b])
                if seed:
                    sq,sp,ss=seed;q.Start=np.asarray(sq,dtype=float);delta.Start=np.asarray(sp,dtype=float)
                    sr=(g['carry']+g['phase_matrix'].astype(np.int64) @ np.asarray(sp))%2
                    residual.Start=sr;wrap.Start=(g['carry']+g['phase_matrix'].astype(np.int64) @ np.asarray(sp)-sr)//2
                    sc=np.zeros(len(matrix));sc[ss]=1;choose.Start=sc
                model.setObjective(0);model.optimize()
                stage=dict(name='projected_joint_affine_ANY',numeric_status=int(model.Status),solutions=int(model.SolCount),
                    nodes=float(model.NodeCount),seconds=float(model.Runtime),seed_supplied=seed is not None,
                    exact_UNSAT_certificate_exported=False)
                if model.SolCount:
                    phase=tuple(map(int,np.rint(delta.X)));selected=np.flatnonzero(choose.X>.5)
                    best=accept(case,phase,q.X,selected);stage['integer_certificate_recovered']=best is not None
                stages.append(stage)
    report=dict(format='cryptoqubo.projected-top-pair-lift.v1',status='verified_finite_lift' if best else 'no_verified_incumbent',
        parent_modulus=512,modulus=1024,physical_variables=case['physical_variables'],auxiliary_bits=0,
        projected_core_variables=g['core'],projected_energy_controller_ports=case['controllers'],
        controller_bits_retained_in_physical_variable_count=True,exact_controller_orbit_size=4,
        full_semantic_rows=len(case['full']['g']['matrix']),projected_semantic_rows=len(matrix),
        full_conditional_care_rows=len(case['full']['care_words']),projected_care_rows=len(reduced['care_words']),
        projected_coefficient_variables=matrix.shape[1],projected_affine_phase_bits=g['old']+1,
        projected_unit_groups=len(g['groups']),conditional_invalid_rows=len(invalid),
        coefficient_envelope=None,representative_selection='ANY one zero per projected binary input group; full audit required',
        scope='fixed paired-controller lift phases and controller-independent energy; all other affine phases and all valid parent representatives',
        global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,public_catalog_mutated=False,
        control=control,joint_only=joint_only,stages=stages,seconds=time.monotonic()-started)
    if best is not None:report['best_certificate']=best
    atomic_json(output,report)
    print({k:report[k] for k in ('status','physical_variables','projected_semantic_rows','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seconds',type=float,default=95);p.add_argument('--control',action='store_true')
    p.add_argument('--joint-only',action='store_true');p.add_argument('--diagnostics-only',action='store_true')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();parent=compile_shared_inverse_leaf(512)
    if a.diagnostics_only:
        report=zero_state_arithmetic_certificates(parent);atomic_json(a.output,report)
        print(dict(exact_contradictions=report['both_phase_difference_cases_exactly_contradict'],physical_variables=13),flush=True)
    else:run(parent,a.output,a.seconds,a.control,a.joint_only)
