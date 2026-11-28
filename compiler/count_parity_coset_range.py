"""All parity adjustments in one class, jointly, via exact minor-value MILP.

No guessed coefficient cap. Integer minor labels b in0..3 determine f=N*b/D.
Require f = representative + U*t (mod2), with divisibility explicit. The
eleven t bits are SEARCH variables, never physical QUBO auxiliaries.
"""
import time
import numpy as np
from compiler.streamed_count_context import _validate_problem
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def prepare(problem,basis,representative,*,center=None):
    _validate_problem(problem)
    n = problem['A'].shape[1]-1
    basis = tuple(basis)
    if (not 1 <= len(basis) <= 20 or any(type(u) is not int or not 0 < u < 1 << n for u in basis)
            or len(BinarySpan(basis).basis) != len(basis) or type(representative) is not int
            or not 0 <= representative < 1 << n or center not in (None,3)):
        raise ValueError('bounded independent parity coset and optional centered count required')
    bits = np.asarray([[u >> i & 1 for u in basis] for i in range(n)],dtype=np.int64)
    rep = np.asarray([representative >> i & 1 for i in range(n)],dtype=np.int64)
    C,N,D = (problem[k] for k in ('C','numerator','denominator'))
    height = (3*np.abs(N[1:]).sum(axis=1)+D-1)//D
    wrap_bounds = (height+bits.sum(axis=1)+1)//2+1
    return dict(problem=problem,basis=basis,representative=representative,bits=bits,rep=rep,
        center=center,wrap_bounds=wrap_bounds,constant_bound=int(3*np.abs(N[0]).sum()//(2*D)+1))


def verify_form(prepared,form):
    p = prepared['problem']
    if (len(form) != p['A'].shape[1] or any(type(v) is not int for v in form)
            or sum(map(abs,form)) >= 2**40 or form[0]%2):
        raise ValueError('literal integer count with even reflection gauge required')
    values = p['A']@np.asarray(form,dtype=np.int64)
    mask = sum((v%2) << i for i,v in enumerate(form[1:]))
    if (np.any((values<0)|(values>3)) or BinarySpan(prepared['basis']).reduce(mask^prepared['representative'])[0]
            or prepared['center'] == 3 and 2*form[0]+sum(form[1:]) != 3):
        raise ValueError('count failed full-care integer range, coset, or center replay')
    return mask


def enumerate_forms(prepared,environment,*,seconds=15,maximum=4,seed_forms=()):
    import gurobipy as gp
    if not .1 <= seconds <= 30 or not 1 <= maximum <= 8:
        raise ValueError('bounded joint count-coset range enumeration required')
    started = time.monotonic()
    p = prepared['problem']
    A,N,C,D = (p[k] for k in ('A','numerator','C','denominator'))
    d,k = A.shape[1],len(prepared['basis'])
    if len(seed_forms)>8:
        raise ValueError('bounded verified count seeds required')
    for f in seed_forms:verify_form(prepared,f)
    result = dict(status='joint_parity_coset_range_budget_NOT_exclusion',forms=[],parity_masks=[],
        search_coset_dimension=k,simultaneous_mask_adjustments=1 << k,
        physical_QUBO_auxiliaries_ADDED=0,complete_original_care_rows=len(A),
        arbitrary_coefficient_cap_used=False,enumeration_nogoods_NOT_feasibility_cuts=True)
    with gp.Model('joint_integer_count_parity_coset',env=environment) as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
        model.Params.SolutionLimit=1;model.Params.MIPFocus=1;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
        b = model.addMVar(d,lb=0,ub=3,vtype=gp.GRB.INTEGER)
        t = model.addMVar(k,vtype=gp.GRB.BINARY)
        w = model.addMVar(d-1,lb=-prepared['wrap_bounds'],ub=prepared['wrap_bounds'],vtype=gp.GRB.INTEGER)
        c = model.addVar(lb=-prepared['constant_bound'],ub=prepared['constant_bound'],vtype=gp.GRB.INTEGER)
        model.addMConstr(C,b,gp.GRB.GREATER_EQUAL,np.zeros(len(C)))
        model.addMConstr(C,b,gp.GRB.LESS_EQUAL,np.full(len(C),3*D))
        model.addConstr(N[1:]@b == D*prepared['rep']+D*prepared['bits']@t+2*D*w)
        model.addConstr(N[0]@b == 2*D*c)
        if prepared['center'] == 3:
            model.addConstr((2*N[0]+N[1:].sum(axis=0))@b == 3*D)
        if seed_forms:
            f=seed_forms[0]
            mask=verify_form(prepared,f)
            rem,code=BinarySpan(prepared['basis']).reduce(mask^prepared['representative'])
            if rem:raise ValueError('warm count seed left its declared coset')
            tb=np.asarray([code >> i & 1 for i in range(k)],dtype=np.int64)
            b.Start=(A@np.asarray(f,dtype=np.int64))[p['minor_rows']]
            t.Start=tb
            w.Start=(np.asarray(f[1:])-prepared['rep']-prepared['bits']@tb)//2
            c.Start=f[0]//2
        model.setObjective(0)
        while len(result['forms']) < maximum:
            left = seconds-(time.monotonic()-started)
            if left < .05:
                break
            model.Params.TimeLimit=left;model.optimize()
            result['last_native_status'] = int(model.Status)
            if not model.SolCount:
                if model.Status == gp.GRB.INFEASIBLE:
                    result['remaining_masks_native_infeasible_NOT_independent_proof'] = True
                    if not result['forms']:
                        result['status'] = 'native_remaining_coset_masks_infeasible_NEEDS_independent_proof'
                break
            numerator = N@np.rint(b.X).astype(np.int64)
            if np.any(numerator%D):
                raise ValueError('joint coset MIP lost exact coefficient divisibility')
            form = list(map(int,numerator//D))
            mask = verify_form(prepared,form)
            code = sum(int(round(v)) << i for i,v in enumerate(t.X))
            replay = prepared['representative']
            for i,u in enumerate(prepared['basis']):
                if code >> i & 1:
                    replay ^= u
            if mask != replay or mask in result['parity_masks']:
                raise ValueError('coset MIP enumeration lost exact mask identity/distinctness')
            result['forms'].append(form);result['parity_masks'].append(mask)
            result['status'] = 'FULL_CARE_integer_counts_from_joint_parity_coset'
            model.addConstr(gp.quicksum(1-t[i] if code >> i & 1 else t[i] for i in range(k)) >= 1)
    result['seconds'] = time.monotonic()-started
    return result


def sparse_three_plus_even_helper(problem,representative):
    """All signed three-term parity representatives plus one even helper."""
    from itertools import product
    n = problem['A'].shape[1]-1
    axes = [i for i in range(n) if representative >> i & 1]
    if len(axes) != 3:
        return dict(forms=[],parity_mask=representative,patterns_checked=0)
    A = problem['A'];B=A[:,1:]
    forms = set();checked=0
    for signs in product((-1,1),repeat=3):
        constant=(1-sum(signs))//2
        base=constant+B[:,axes]@np.asarray(signs,dtype=np.int64)
        values=base[:,None]+2*B
        good=np.flatnonzero(np.all((values>=0)&(values<=3),axis=0))
        checked+=n
        for j in good:
            f=[constant]+[0]*n
            for i,s in zip(axes,signs):f[i+1]+=s
            f[int(j)+1]+=2
            if f[0]%2:f=[3-f[0],*[-v for v in f[1:]]]
            forms.add(tuple(f))
    return dict(forms=[list(f) for f in sorted(forms)],parity_mask=representative,patterns_checked=checked,
        scope='Allsigned3inputparityforms+onecoefficient2physicalhelper;notallcountforms.')
