"""Joint compact inverse-cell synthesis, without enumerating radix pairs.

The fixed opposite port is a bijective unit radix. Pure-port state digits,
affine residual-prefix shifts, zero witnesses and unbounded real quadratic
coefficients are chosen jointly. Three exact spectator conditions certify
the final full-cube lift. A numeric MIP negative is not a portable proof.
"""
from pathlib import Path
import argparse,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.decoder_spectator_quotient import quotient,lift_candidate
from scripts.probe_small_NAE_merge_charts import cube
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,inverse_leaf_fingerprint,metrics


def problem(parent,digits):
    m=parent['modulus'];n=parent['variables']
    if not 8<=m<=4096 or m&(m-1)or not 1<=digits<=6:raise ValueError('bounded dyadic local-cell problem required')
    states=[i for i,(a,b)in enumerate(zip(parent['left_weights'],parent['right_weights']))if a and not b]
    keep=[i for i in range(n)if i not in states]
    if not 1<=len(states)<=6:raise ValueError('bounded pure-left state component required')
    divisor=math.gcd(m,*[parent['left_weights'][i]for i in states]);order=m//divisor
    if not 2<=order<=16:raise ValueError('local cyclic state group through16 required')
    reduction=quotient(parent);spectators=reduction['proof']['spectator_axes']
    if any(i in states for i in spectators):raise ValueError('state digit cannot be an input spectator')
    active=[i for i in keep if i not in spectators];width=len(active)
    if not 1<=width<=6 or len(keep)+digits>16:raise ValueError('at most6 active inputs and16 full variables required')
    all_words=np.arange(1<<len(keep),dtype=np.int64);bits=(all_words[:,None]>>np.arange(len(keep)))&1
    R=(parent['right_offset']+bits@np.asarray([parent['right_weights'][i]for i in keep]))%m
    if len(set(map(int,R)))!=len(R)or set(map(int,R))!={a for a in range(m)if math.gcd(a,m)==1}:
        raise ValueError('opposite input decoder must bijectively cover all units')
    patterns=np.arange(1<<width,dtype=np.int64);inputs=(patterns[:,None]>>np.arange(width))&1
    left=(parent['left_offset']+inputs@np.asarray([parent['left_weights'][i]for i in active]))%m
    right=(parent['right_offset']+inputs@np.asarray([parent['right_weights'][i]for i in active]))%m
    residual=np.asarray([(pow(int(r),-1,m)-int(l))%m for l,r in zip(left,right)],dtype=np.int64)
    if np.any(residual%divisor):raise ValueError('parent prefix lacks the required low-digit inverse identity')
    return dict(modulus=m,states=states,kept=keep,spectators=spectators,active=active,input_variables=width,
        target_state_digits=digits,divisor=divisor,order=order,residual=(residual//divisor).tolist(),
        target_variables=len(keep)+digits,old_variables=n,opposite_radix_bijective=True,
        old_fixed_decoder_quotient_proof=reduction['proof'])


def selected_chart(parent,p,weights,shears,base):
    m=p['modulus'];d=p['divisor'];by_input=dict(zip(p['active'],shears));keep=p['kept']
    ancestor=inverse_leaf_fingerprint(parent)if 'coefficients'in parent else'nonpublication_arithmetic_control'
    return dict(modulus=m,target=1,variables=p['target_variables'],auxiliary_bits=0,
        left_offset=(parent['left_offset']+d*base)%m,right_offset=parent['right_offset'],
        left_weights=[(parent['left_weights'][i]+d*by_input.get(i,0))%m for i in keep]+[d*w for w in weights],
        right_weights=[parent['right_weights'][i]%m for i in keep]+[0]*len(weights),
        source_coordinate_proposal=dict(source_fingerprint=ancestor,
            construction_type='joint_cyclic_radix_affine_prefix_and_quadratic_inverse_cell',
            target_local_weights=weights,active_prefix_shifts=shears,local_offset=base,
            all_old_assignments_arithmetic_map_claimed=False),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        source_polynomial_restriction_claimed=False,global_minimality_proved=False,
        uniform_linear_recurrence_proved=False)


def normalized_parent_seed(parent,p):
    verify_shared_leaf(parent);order=p['order'];d=p['divisor'];states=p['states'];active=p['active']
    old=[parent['left_weights'][i]//d%order for i in states]
    flips=[int(w>order//2)for w in old]
    order_states=sorted(range(len(states)),key=lambda j:(min(old[j],order-old[j]),j))
    weights=[min(old[j],order-old[j])for j in order_states];base=sum(w*f for w,f in zip(old,flips))%order
    k=len(active)+len(states);bits,F=features(range(1<<k),k)
    full_words=sum(bits[:,j].astype(np.int64)<<i for j,i in enumerate(active))
    for output,j in enumerate(order_states):
        full_words+=(bits[:,len(active)+output].astype(np.int64)^flips[j])<<states[j]
    _,fullF,_,_=cube(parent);energy=fullF.astype(np.int64)@np.asarray(parent['coefficients'],dtype=np.int64)
    values=energy[full_words];constant=int(values[0]);linear=[int(values[1<<i])-constant for i in range(k)]
    pairs={(i,j):int(values[(1<<i)|(1<<j)])-linear[i]-linear[j]-constant for i in range(k)for j in range(i+1,k)}
    q=np.asarray(_zero_auxiliary_vector(constant,linear,pairs),dtype=np.int64)
    if not np.array_equal(F.astype(np.int64)@q,values):raise AssertionError('NOT/permutation parent cell was not quadratic')
    return dict(weights=weights,shears=[0]*len(active),base=base,coefficients=q.tolist())


def solve(parent,digits,env,*,seconds=60,fixed_weights=None,seed_parent=False,method='indicator',geometry_bank=None,cube_limit=512):
    if method=='geometry_sat':
        from scripts.synthesize_cyclic_cell_geometry_sat import solve_geometry_sat
        return solve_geometry_sat(parent,digits,env,seconds=seconds,fixed_weights=fixed_weights,seed_parent=seed_parent,
            geometry_bank=geometry_bank,cube_limit=cube_limit)
    if method=='geometry_benders':
        from scripts.synthesize_cyclic_cell_geometry_benders import solve_geometry
        return solve_geometry(parent,digits,env,seconds=seconds,fixed_weights=fixed_weights,seed_parent=seed_parent,
            geometry_bank=geometry_bank,cube_limit=cube_limit)
    if method!='indicator':raise ValueError('reviewed joint-cell method required')
    import gurobipy as gp
    if not 1<=seconds<=120:raise ValueError('finite joint-cell budget required')
    started=time.monotonic();p=problem(parent,digits);a=p['input_variables'];order=p['order'];n=a+digits
    bits,F=features(range(1<<n),n);F=F.astype(np.int64);input_words=np.arange(1<<n)&((1<<a)-1)
    h=np.asarray(p['residual'],dtype=np.int64)[input_words]
    if fixed_weights is not None and(len(fixed_weights)!=digits or list(fixed_weights)!=sorted(fixed_weights)or
        any(type(w)is not int or not 1<=w<=order//2 for w in fixed_weights)):
        raise ValueError('sorted nonzero canonical state weights required')
    if seed_parent and digits!=len(p['states']):raise ValueError('parent seed needs its original state width')
    if 'coefficients'in parent:verify_shared_leaf(parent)
    candidate=None;chosen=None;care=[];seed=normalized_parent_seed(parent,p)if seed_parent else None
    with gp.Model('joint_cyclic_inverse_radix_prefix_AND_separator',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
        model.Params.TimeLimit=seconds;model.Params.PreSOS1BigM=0;model.Params.MIPFocus=1
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
        weights=model.addMVar(digits,lb=1,ub=order//2,vtype=gp.GRB.INTEGER)
        if fixed_weights is not None:weights.LB=fixed_weights;weights.UB=fixed_weights
        for j in range(digits-1):model.addConstr(weights[j]<=weights[j+1])
        shears=model.addMVar(a,lb=0,ub=order-1,vtype=gp.GRB.INTEGER)
        base=model.addVar(lb=0,ub=order-1,vtype=gp.GRB.INTEGER)
        quotient_bound=((a+1)*(order-1)+digits*(order//2))//order
        modular_carry=model.addMVar(len(F),lb=0,ub=quotient_bound,vtype=gp.GRB.INTEGER)
        zero=model.addMVar(len(F),vtype=gp.GRB.BINARY)
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
        model.addMConstr(F.astype(float),q,'>',np.zeros(len(F)))
        qvars=q.tolist();wvars=weights.tolist();svars=shears.tolist()
        for row in range(len(F)):
            energy=gp.LinExpr(F[row].astype(float).tolist(),qvars)
            model.addGenConstrIndicator(zero[row].item(),True,energy,gp.GRB.EQUAL,0)
            model.addGenConstrIndicator(zero[row].item(),False,energy,gp.GRB.GREATER_EQUAL,1)
            residue=base+gp.LinExpr(bits[row,:a].astype(float).tolist(),svars)+gp.LinExpr(bits[row,a:].astype(float).tolist(),wvars)-order*modular_carry[row]
            model.addGenConstrIndicator(zero[row].item(),True,residue,gp.GRB.EQUAL,int(h[row]))
        for pattern in range(1<<a):model.addConstr(zero[np.flatnonzero(input_words==pattern)].sum()>=1)
        if seed is not None:
            q.Start=seed['coefficients'];weights.Start=seed['weights'];shears.Start=seed['shears'];base.Start=seed['base']
            zeros=F@np.asarray(seed['coefficients'])==0;zero.Start=zeros.astype(float)
            labels=seed['base']+bits[:,a:]@np.asarray(seed['weights'])
            if np.any((labels[zeros]-h[zeros])%order):raise AssertionError('normalized parent seed lost modular labels')
            modular_carry.Start=np.where(zeros,(labels-h)//order,0)
        model.setObjective(0);model.optimize()
        if model.SolCount:
            W=np.rint(weights.X).astype(np.int64).tolist();S=np.rint(shears.X).astype(np.int64).tolist();C=int(round(base.X))
            if np.max(abs(weights.X-W))>1e-7 or np.max(abs(shears.X-S))>1e-7 or abs(base.X-C)>1e-7:
                raise ValueError('joint discrete readout was not integral')
            chosen=dict(weights=W,shears=S,base=C);care=np.flatnonzero(zero.X>.5).tolist()
            labels=C+bits[:,:a]@np.asarray(S)+bits[:,a:]@np.asarray(W)
            if np.any((labels[care]-h[care])%order):raise AssertionError('joint selected zero has an invalid residue')
            chart=selected_chart(parent,p,W,S,C);axes=[p['kept'].index(i)for i in p['spectators']]
            for point in common_denominator_candidates(q.X,F[care],maximum=10**7,denominator_limit=4096):
                if np.any(F[care]@np.asarray(point)):continue
                try:candidate=lift_candidate(chart,list(point),axes)
                except ValueError:continue
                candidate['joint_inverse_cell_problem']=p;break
        result=dict(status='independently_integer_verified_joint_inverse_cell'if candidate else
            'unresolved_or_numeric_negative_NOT_portable_infeasibility',candidate=candidate,
            problem=p,chosen_readout=chosen,reduced_selected_zero_words=care,fixed_weights=fixed_weights,
            normalized_verified_parent_seed_supplied=seed is not None,numeric_status=int(model.Status),
            numeric_solutions=int(model.SolCount),node_count=float(model.NodeCount),runtime=float(model.Runtime),
            coefficient_cap_before_feasibility=False,canonical_NOT_and_digit_order_gauges_only=True,
            no_cyclic_coverage_assumption_on_state_weights=True,seconds=time.monotonic()-started)
    return result


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('joint inverse-cell source changed')
    parent=json.loads(raw)['source_parent'];row=report['records'][0];p=problem(parent,row['problem']['target_state_digits'])
    if p!=row['problem']:raise ValueError('joint inverse-cell problem changed')
    candidate=row['candidate']
    if candidate is not None:
        chosen=row['chosen_readout'];chart=selected_chart(parent,p,chosen['weights'],chosen['shears'],chosen['base'])
        axes=[p['kept'].index(i)for i in p['spectators']]
        checked=lift_candidate(chart,candidate['spectator_cell_coefficients'],axes)
        if inverse_leaf_fingerprint(checked)!=inverse_leaf_fingerprint(candidate):raise ValueError('joint inverse-cell lift changed')
    return dict(source_bound_integer_positive=candidate is not None,global_or_family_minimality_NOT_claimed=True)


def run(source,output,digits,*,seconds=60,fixed_weights=None,seed_parent=False):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable joint-cell report required')
    raw=source.read_bytes();parent=json.loads(raw)['source_parent']
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=solve(parent,digits,env,seconds=seconds,fixed_weights=fixed_weights,seed_parent=seed_parent)
    report=dict(format='cryptoqubo.joint-cyclic-inverse-cell.v1',status='finite_joint_inverse_cell_search_complete',
        source=dict(path=source.as_posix(),sha256=hashlib.sha256(raw).hexdigest()),records=[result],
        verified_candidate_parent_portfolio=[parent],public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    report['independent_replay']=replay(report);atomic_json(output,report)
    print('JOINT_INVERSE_CELL',parent['modulus'],digits,result['status'],None if result['candidate']is None else metrics(result['candidate']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--digits',type=int,required=True)
    p.add_argument('--seconds',type=float,default=60);p.add_argument('--fixed-weights',type=int,nargs='+')
    p.add_argument('--seed-parent',action='store_true');a=p.parse_args()
    run(a.source,a.output,a.digits,seconds=a.seconds,fixed_weights=a.fixed_weights,seed_parent=a.seed_parent)
