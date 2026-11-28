"""LP-first, constraint-generating two-output count-band learner.

No output truth table or spectral side is prescribed. Full domain/inside
constraints are linear; only activated outside rows get a side binary.
The full care checker adds violated outside rows. Every positive integer
form is replayed exactly. LP rejection/timeouts and coefficient-capped
solver infeasibility do not prove general leaf infeasibility.

Both binary carry weights(2,4) and redundant weights(2,2) are supported.
The latter permits two valid odd-output codes; uniqueness is NOT required.
"""
import time
import numpy as np
from compiler.quaternary_carry_fit import data
from compiler.affine_root_qubo import adjacent_root_penalty
from compiler.zero_chart_dyadic_lift import energy

FAMILIES={
    'binary':dict(sum=7,radius=7,inside=3,outside=5,weights=(2,4)),
    'redundant':dict(sum=5,radius=5,inside=1,outside=3,weights=(2,2)),
    'bridge':dict(sum=6,radius=6,inside=2,outside=4,weights=(2,3)),
}


def family_spec(name):
    if name not in FAMILIES:raise ValueError('known bounded two-output count family required')
    return FAMILIES[name]


def zero_codes(total,family):
    a,b=family_spec(family)['weights']
    return tuple(code for code in range(4)if total-a*(code&1)-b*(code>>1)in(0,1))


def verify_band_form(B,target,form,family):
    A,z=data(B,target);spec=family_spec(family)
    if (len(form)!=A.shape[1]or any(type(v)is not int for v in form)
            or sum(map(abs,form))>=2**40):raise ValueError('aligned bounded exact count form required')
    if 2*form[0]+sum(form[1:])!=spec['sum']:return False
    S=A@np.asarray(form,dtype=np.int64)
    for s,t in zip(S,z):
        codes=zero_codes(int(s),family)
        if not codes or any(code.bit_count()%2!=t for code in codes):return False
    return True


def five_input_redundant_cell():
    form=(0,1,1,1,1,1);q=adjacent_root_penalty(0,(1,1,1,1,1,-2,-2))
    coverage={};zeros=0
    for word in range(128):
        S=(word&31).bit_count();u=word>>5&1;v=word>>6&1;E=energy(q,7,word)
        if E<0 or(E==0)!=(S-2*u-2*v in(0,1)):raise ValueError('redundant counter full-cube identity failed')
        if not E:
            zeros+=1;coverage.setdefault(word&31,[]).append(word>>5)
    if len(coverage)!=32 or zeros!=52:raise ValueError('redundant counter misses inputs or has false zeros')
    return dict(format='cryptoqubo.five-input-redundant-carry.v1',variables=7,input_ports=5,new_carry_bits=2,
        carry_radix=[1,1],root_output_weights=[2,2],coefficients=list(q),
        integer_readout_identity='S=T+2*u+2*v; T=S-2*u-2*v is Boolean at every zero',
        parity_wire_is_affine_NOT_an_additional_variable=True,full_cube_assignments_checked=128,
        input_assignments_covered=32,zero_assignments=zeros,maxQ=max(map(abs,q)),
        consumers_must_use_aggregate_carry_u_plus_v_NOT_binary_digits=True,
        nonunique_zero_extensions_are_intentional=True)


def learn(B,target,environment,*,family='redundant',seconds=8,coefficient_cap=16,
          initial_sides=8,maximum_sides=192,batch=24):
    from scipy.optimize import linprog
    import gurobipy as gp
    if (not .1<=seconds<=30 or (coefficient_cap is not None and not 1<=coefficient_cap<=64) or not 1<=initial_sides<=32
            or not initial_sides<=maximum_sides<=512 or not 1<=batch<=64):
        raise ValueError('finite lazy count-band budget required')
    A,z=data(B,target);Z=2*A[:,1:]-1;n=Z.shape[1];spec=family_spec(family)
    R,I,O=spec['radius'],spec['inside'],spec['outside'];inside=np.flatnonzero(z==1);outside=np.flatnonzero(z==0)
    if not len(inside)or not len(outside):raise ValueError('nonconstant count-band target required')
    start=time.monotonic();deadline=start+seconds;anchor=int(outside[0])
    # Global sign reversal maps S to C-S and preserves both families' parity,
    # so fixing one outside point to the positive side loses no feasible form.
    inequalities=np.vstack((Z,-Z,Z[inside],-Z[inside],-Z[anchor:anchor+1]))
    rhs=np.concatenate((np.full(2*len(Z),R),np.full(2*len(inside),I),[-O]))
    lp=linprog(np.zeros(n),A_ub=inequalities,b_ub=rhs,bounds=[(None,None)]*n,
               method='highs',options={'threads':1,'time_limit':min(1,seconds/4)})
    report=dict(status='lazy_count_band_started',family=family,coefficient_scout_cap=coefficient_cap,
        LP_status=int(lp.status),iterations=[],form=None,all_care_rows=len(Z),side_binaries=0,
        exact_global_infeasibility_proved=False)
    if not lp.success:
        report.update(status='anchor_LP_screen_no_positive_NOT_exact_UNSAT',seconds=time.monotonic()-start)
        return report
    with gp.Model('lazy_two_output_count_band',env=environment)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.6
        model.Params.SolutionLimit=1;model.Params.MIPFocus=1;model.Params.Seed=1998
        bound=gp.GRB.INFINITY if coefficient_cap is None else coefficient_cap
        w=model.addMVar(n,lb=-bound,ub=bound,vtype=gp.GRB.INTEGER)
        parity_bound=gp.GRB.INFINITY if coefficient_cap is None else n*bound
        parity=model.addVar(vtype=gp.GRB.INTEGER,lb=-parity_bound,ub=parity_bound)
        model.addConstr(w.sum()==2*parity+(spec['sum']%2))
        model.addMConstr(Z,w,gp.GRB.LESS_EQUAL,np.full(len(Z),R))
        model.addMConstr(Z,w,gp.GRB.GREATER_EQUAL,np.full(len(Z),-R))
        model.addMConstr(Z[inside],w,gp.GRB.LESS_EQUAL,np.full(len(inside),I))
        model.addMConstr(Z[inside],w,gp.GRB.GREATER_EQUAL,np.full(len(inside),-I))
        active={}
        def activate(indices):
            for i in indices:
                i=int(i)
                if i in active:continue
                b=model.addVar(vtype=gp.GRB.BINARY,name='side_'+str(i));active[i]=b
                projection=Z[i]@w
                model.addConstr(projection>=-R+(R+O)*b)
                model.addConstr(projection<=-O+(R+O)*b)
                if i==anchor:model.addConstr(b==1)
        activate(outside[np.linspace(0,len(outside)-1,min(initial_sides,len(outside)),dtype=int)])
        activate([anchor]);model.setObjective(0)
        for iteration in range(32):
            remaining=deadline-time.monotonic()
            if remaining<.05:report['status']='lazy_count_band_wall_budget_NOT_infeasibility';break
            model.Params.TimeLimit=min(2,remaining);model.optimize()
            trace=dict(iteration=iteration,status=int(model.Status),solutions=int(model.SolCount),active_sides=len(active))
            report['iterations'].append(trace)
            if not model.SolCount:
                report['status']=('bounded_count_model_reported_infeasible_NOT_global'if model.Status==gp.GRB.INFEASIBLE
                                  else'no_integer_incumbent_within_budget_NOT_infeasibility')
                break
            weights=np.rint(w.X).astype(np.int64);projection=Z@weights
            if (int(sum(weights))%2!=spec['sum']%2 or np.any(np.abs(projection)>R)
                    or np.any(np.abs(projection[inside])>I)or projection[anchor]<O):
                raise ValueError('integer master incumbent violates exact retained constraints')
            bad=outside[np.abs(projection[outside])<O]
            if any(int(i)in active for i in bad):raise ValueError('master violated an already active outside row')
            trace.update(outside_violations=len(bad),integer_weights=list(map(int,weights)))
            if not len(bad):
                form=((spec['sum']-int(sum(weights)))//2,*map(int,weights))
                if not verify_band_form(B,target,form,family):raise ValueError('full care count verification failed')
                report.update(status='exact_integer_count_band_verified',form=list(form));break
            room=maximum_sides-len(active)
            if room<=0:report['status']='active_side_budget_NOT_infeasibility';break
            # Alternate central violations and spread-out source indices;
            # no quadratic pair table is allocated.
            order=bad[np.argsort(np.abs(projection[bad]),kind='stable')]
            chosen=order[np.linspace(0,len(order)-1,min(batch,room,len(order)),dtype=int)]
            activate(chosen)
            for j in range(n):w[j].VarHintVal=int(weights[j])
        else:report['status']='lazy_iteration_budget_NOT_infeasibility'
        report['side_binaries']=len(active)
    report['seconds']=time.monotonic()-start
    return report
