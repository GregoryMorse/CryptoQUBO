"""Let a repeated input digit exchange its role with a correction state.

The previous necessary obstruction concerns a PURE output state. Here the
new digit shifts (X,Y) by (-64+512*d,64). On old512 inverse words this
preserves the lower congruence but changes the next carry condition. Neither
the old zero chart nor the old meanings of the top two states are pinned.
Feasibility first: unbounded LP faces then a native ANY-indicator master.
All positive points require exact integer recovery and FULL child audits.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,restrict_coefficients,verify_shared_leaf,metrics
from scripts.probe_dyadic_projected_top_pair_lift import projected_domain,expand_phase,expand_polynomial,projected_control
from scripts.probe_dyadic_one_state_chart_lift import restore_parent_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json,features,common_denominator_candidates


def repeated_digit_carry_effect(x,y,r,d=0,multiplier=1):
    """Uniform exact arithmetic rule, NOT a quadratic-separator theorem.

    m=2**r,w=m/8 and X'=X-b*w+m*d,Y'=Y+b*w give
      (X'Y'-XY)/m = b*(X-Y)/8 - b*b*m/64 + d*Y + d*b*w.
    For r>=7 the last constant terms are even and Y is odd. Since
    XY=1(mod16), (X-Y)/8 mod2 = bit1(Y) XOR bit2(Y).
    Thus the carry effect is those two low bits XORd at EVERY such width.
    """
    if (type(r) is not int or r<7 or d not in (0,1) or
        type(multiplier) is not int or multiplier not in range(1,16,2)):
        raise ValueError('r>=7, Boolean d and odd multiplier1..15 required')
    m=1<<r;w=m//8
    if x*y%m!=1 or x%2!=1 or y%2!=1:raise ValueError('odd inverse pair required')
    difference=(x-multiplier*w+m*d)*(y+multiplier*w)-x*y
    if difference%m:raise AssertionError('lower congruence not preserved')
    effect=(difference//m)%2
    formula=((y>>1)^(y>>2)^d)&1
    if effect!=formula:raise AssertionError('uniform carry rule violated')
    return effect


def make_case(parent,d=0,control=False):
    if d not in (0,1):raise ValueError('Boolean new-digit high lift required')
    case=projected_domain(parent,2 if control else 1)
    full=case['full']['g'];g=case['reduced']['g'];m=full['modulus']
    additions=((m,0),(m,0)) if control else (((-64+m*d)%(2*m),64),)
    first=case['semantic_projection_first']
    old_bits=full['phase_matrix'][first,1:].astype(np.int64)
    x=full['output_offset']+old_bits @ np.asarray(full['output_weights'],dtype=np.int64)
    y=full['input_offset']+old_bits @ np.asarray(full['input_weights'],dtype=np.int64)
    patterns=np.arange(1<<g['states'],dtype=np.uint64)
    new_bits=((patterns[:,None] >> np.arange(g['states'],dtype=np.uint64))&1).astype(np.int64)
    dx=new_bits @ np.asarray([p[0] for p in additions],dtype=np.int64)
    dy=new_bits @ np.asarray([p[1] for p in additions],dtype=np.int64)
    products=(x[:,None]+dx[None,:])*(y[:,None]+dy[None,:])
    if np.any((products-1)%m):raise AssertionError('new input digit does not preserve the lower congruence')
    base=((x*y-1)//m)%2
    transition=(((products-1)//m)%2 ^ base[:,None]).astype(np.int8).reshape(-1)
    # Existing paired128/256 controllers remain energy-free. Test the new
    # arithmetic over EVERY old valid word, not just one projected sample.
    all_bits=full['phase_matrix'][:,1:].astype(np.int64)
    ax=full['output_offset']+all_bits @ np.asarray(full['output_weights'])
    ay=full['input_offset']+all_bits @ np.asarray(full['input_weights'])
    lifted=(ax[:,None]+dx)*(ay[:,None]+dy)
    phase_fixed=(full['phase_matrix'].astype(np.int64) @ np.asarray(case['fixed_phase']))%2
    full_carry=((((lifted-1)//m)%2)^phase_fixed[:,None]).astype(np.int8)
    adjusted=(g['carry'][g['parent_rows']] ^ transition).reshape(-1,1<<g['states'])
    if not np.array_equal(full_carry,adjusted[case['semantic_projection_inverse']]):
        raise AssertionError('new-digit controller projection is not exact')
    inputs=((y[:,None]+dy)%128).reshape(-1)
    groups={a:np.flatnonzero(inputs==a) for a in range(1,128,2)}
    if any(not len(rows) for rows in groups.values()):raise AssertionError('repeated-input arithmetic coverage absent')
    result=dict(case=case,g=g,additions=additions,transition=transition,groups=groups,d=d,control=control)
    # Independently verify that NO child-valid representation was excluded by
    # the old semantic domain, for both values of the new digit(s).
    words=np.arange(1<<full['old'],dtype=np.uint64)
    bits=((words[:,None] >> np.arange(full['old'],dtype=np.uint64))&1).astype(np.int64)
    ox=full['output_offset']+bits @ np.asarray(full['output_weights'])
    oy=full['input_offset']+bits @ np.asarray(full['input_weights'])
    for delta0 in (0,1):
        lower_valid=((ox[:,None]+dx+m*delta0)*(oy[:,None]+dy)-1)%(2*m)==0
        if np.any(lower_valid & ~full['parent_valid'][:,None]):
            raise AssertionError('old domain hides a valid child witness')
    return result


def required(case,phase):
    g=case['g']
    residual=(g['carry']+g['phase_matrix'].astype(np.int64) @ np.asarray(phase))%2
    return (residual[g['parent_rows']] ^ case['transition']).astype(np.int8)


def decoder(case,phase):
    projection=case['case'];full=projection['full']['g'];m=full['modulus']
    fp=expand_phase(projection,phase)
    return dict(modulus=2*m,target=1,variables=full['core']+1,auxiliary_bits=0,
        left_offset=(full['output_offset']+m*fp[0])%(2*m),right_offset=full['input_offset'],
        left_weights=tuple((int(w)+m*p)%(2*m) for w,p in zip(full['output_weights'],fp[1:]))+
            tuple(p[0] for p in case['additions'])+(m,),
        right_weights=tuple(full['input_weights'])+tuple(p[1] for p in case['additions'])+(m,),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction='repeated_input_digit_conditional_state_role_lift',parent_modulus=m,
        parent_physical_variables=full['old'],affine_high_lift_phase=fp,
        new_digit_decoder_weights=case['additions'],binary_input_preserved=case['control'],
        input_decoder_repeated_digit=not case['control'],
        inherited_parent_zero_chart_required=False,
        all_decoded_valid_parent_representations_available=True,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)


def accept(case,phase,values,selected):
    g=case['g'];projection=case['case'];matrix=g['matrix'];invalid=projection['reduced']['invalid_matrix']
    for q in common_denominator_candidates(values,matrix[selected],maximum=100000,denominator_limit=256):
        energy=matrix.astype(np.int64) @ np.asarray(q,dtype=np.int64)
        if np.any(energy<required(case,phase)):continue
        if any(not np.any(energy[rows]==0) for rows in case['groups'].values()):continue
        if np.any(invalid.astype(np.int64) @ np.asarray(q,dtype=np.int64)<1):continue
        bare=expand_polynomial(projection,q)
        restored,multiplier=restore_parent_penalty(projection['full']['repair_g'],bare)
        leaf=decoder(case,phase)
        leaf['coefficients']=restrict_coefficients(restored,
            tuple((i,0,1) for i in range(projection['full']['g']['core'])),leaf['variables'])
        try:leaf['verification']=verify_shared_leaf(leaf)
        except ValueError:continue
        leaf['metrics']=metrics(leaf)
        leaf['retained_domain_integer_multiplier']=multiplier
        return leaf
    return None


def ordered_phases(width,paired_bit):
    masks=[0,1<<paired_bit]+[1<<j for j in range(width) if j!=paired_bit]
    masks += [(1<<paired_bit)|(1<<j) for j in range(width) if j!=paired_bit]
    masks += [3,(1<<(width-2))|(1<<(width-1))]
    for mask in dict.fromkeys(masks):
        for constant in (0,1):
            yield (constant,*tuple((mask>>j)&1 for j in range(width)))


def run(parent,output,d=0,seconds=95,control=False,joint_only=False):
    import gurobipy as gp
    if not 1<=seconds<=120:raise ValueError('bounded finite deadline required')
    started=time.monotonic();deadline=started+seconds;case=make_case(parent,d,control)
    g=case['g'];matrix=g['matrix'];invalid=case['case']['reduced']['invalid_matrix'];best=None;stages=[]
    seed=projected_control(case['case'],parent,output.with_name(output.stem+'_seed.json')) if control else None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        counts={};tested=0;coverage_rejections=0
        paired=case['case']['active_old'].index(5)
        for phase in (() if control or joint_only else ordered_phases(g['old'],paired)):
            if best is not None or time.monotonic()-started>=min(15,seconds/4):break
            rhs=required(case,phase)
            if any(not np.any(rhs[rows]==0) for rows in case['groups'].values()):
                coverage_rejections+=1;continue
            for reverse in (False,True):
                selected=np.asarray([rows[np.flatnonzero(rhs[rows]==0)[-1 if reverse else 0]]
                    for rows in case['groups'].values()])
                if deadline-time.monotonic()<=.1:break
                with gp.Model('repeated_input_unbounded_face',env=env) as model:
                    model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
                    model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=min(.5,deadline-time.monotonic())
                    q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                    model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,rhs.astype(float))
                    model.addMConstr(invalid.astype(float),q,gp.GRB.GREATER_EQUAL,np.ones(len(invalid)))
                    model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                    model.setObjective(0);model.optimize();tested+=1
                    key=str(int(model.Status));counts[key]=counts.get(key,0)+1
                    if model.SolCount:
                        best=accept(case,phase,q.X,selected)
                        stages.append(dict(name='fixed_face_point',integer_verified=best is not None))
                    if best is not None:break
        stages.insert(0,dict(name='unbounded_feasibility_faces',tested=tested,numeric_status_counts=counts,
            arithmetic_phase_rejections=coverage_rejections,complete_face_enumeration=False))
        if best is None and deadline-time.monotonic()>.2:
            with gp.Model('repeated_input_joint_ANY',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.MIPFocus=1
                model.Params.PreSOS1BigM=0;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                model.Params.TimeLimit=deadline-time.monotonic()
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                delta=model.addMVar(g['old']+1,vtype=gp.GRB.BINARY)
                residual=model.addMVar(len(g['carry']),vtype=gp.GRB.BINARY)
                wrap=model.addMVar(len(g['carry']),lb=0,ub=(g['old']+2)//2,vtype=gp.GRB.INTEGER)
                model.addConstr(g['phase_matrix'].astype(float) @ delta+g['carry']==residual+2*wrap)
                sign=1-2*case['transition'].astype(float)
                model.addConstr(matrix.astype(float) @ q>=sign*residual[g['parent_rows']]+case['transition'])
                model.addMConstr(invalid.astype(float),q,gp.GRB.GREATER_EQUAL,np.ones(len(invalid)))
                choose=model.addMVar(len(matrix),vtype=gp.GRB.BINARY)
                model.addConstr(choose<=1-case['transition']-sign*residual[g['parent_rows']])
                scalar_q=q.tolist()
                for row in range(len(matrix)):
                    model.addGenConstrIndicator(choose[row].item(),True,
                        gp.LinExpr(matrix[row].astype(float).tolist(),scalar_q),gp.GRB.EQUAL,0)
                for rows in case['groups'].values():model.addConstr(choose[rows].sum()==1)
                if not control:
                    a,b=case['case']['reduced']['released_ports'];model.addConstr(q[a]<=q[b])
                if seed:
                    sq,sp,ss=seed;q.Start=np.asarray(sq,dtype=float);delta.Start=np.asarray(sp,dtype=float)
                    sr=(g['carry']+g['phase_matrix'].astype(np.int64) @ np.asarray(sp))%2
                    residual.Start=sr;wrap.Start=(g['carry']+g['phase_matrix'].astype(np.int64) @ np.asarray(sp)-sr)//2
                    sc=np.zeros(len(matrix));sc[ss]=1;choose.Start=sc
                model.setObjective(0);model.optimize()
                stage=dict(name='joint_repeated_input_ANY',numeric_status=int(model.Status),solutions=int(model.SolCount),
                    nodes=float(model.NodeCount),seconds=float(model.Runtime),seed_supplied=seed is not None,
                    exact_UNSAT_certificate_exported=False)
                if model.SolCount:
                    phase=tuple(map(int,np.rint(delta.X)));selected=np.flatnonzero(choose.X>.5)
                    best=accept(case,phase,q.X,selected);stage['integer_certificate_recovered']=best is not None
                stages.append(stage)
    report=dict(format='cryptoqubo.repeated-input-state-lift.v1',
        status='verified_finite_lift' if best else 'no_verified_incumbent',
        modulus=1024,parent_modulus=512,physical_variables=case['case']['physical_variables'],auxiliary_bits=0,
        new_digit_decoder_weights=case['additions'],old_complete_zero_chart_required=False,
        projected_coefficient_variables=matrix.shape[1],projected_semantic_rows=len(matrix),
        projected_energy_core_variables=g['core'],projected_unit_groups=len(case['groups']),
        right_decoder_no_longer_pure_binary=not control,coefficient_envelope=None,
        feasibility_before_coefficient_optimization=True,stages=stages,control=control,
        global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,
        public_catalog_mutated=False,seconds=time.monotonic()-started)
    if best:report['best_certificate']=best
    atomic_json(output,report)
    print({k:report[k] for k in ('status','physical_variables','new_digit_decoder_weights','seconds')},flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--portfolio',type=Path);parser.add_argument('--index',type=int)
    parser.add_argument('--d',type=int,choices=(0,1),default=0)
    parser.add_argument('--seconds',type=float,default=95);parser.add_argument('--control',action='store_true')
    parser.add_argument('--joint-only',action='store_true');parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.portfolio:
        parent=json.loads(args.portfolio.read_text())['representatives'][args.index]['certificate']
    else:parent=compile_shared_inverse_leaf(512)
    run(parent,args.output,args.d,args.seconds,args.control,args.joint_only)
