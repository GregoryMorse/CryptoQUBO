"""Coefficient-free balanced dyadic recharting of an exact inverse leaf.

For M=2**r and D=M/C, shift X by -D*B and Y by +D*B,
where B is an integer affine function of existing bits. Every existing
zero remains an inverse iff B*(X-Y)-D*B**2=0 mod C there. The allowed
residues are computed exactly, not approximated by linear congruences.
The QUBO and its graph are unchanged. Completeness is independently checked.
This finite rechart is NOT a general linear modular-inverse compiler.
"""
from __future__ import annotations
import argparse
import math
from pathlib import Path
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, metrics, verify_shared_leaf


def balanced_decoder(source, beta, C):
    m = source['modulus']; n = source['variables']
    if m < 8 or m & (m-1) or C < 2 or C & (C-1) or C > min(256,m//4) or m % C:
        raise ValueError('bounded dyadic C, with retained digit at least four required')
    if len(beta) != n+1 or any(type(v) is not int or not 0 <= v < C for v in beta):
        raise ValueError('canonical bounded integer affine rechart required')
    D = m//C
    leaf = {k: source[k] for k in ('modulus', 'target', 'variables', 'coefficients')}
    for side, sign in (('left', -1), ('right', 1)):
        leaf[side+'_offset'] = (source[side+'_offset']+sign*D*beta[0]) % m
        leaf[side+'_weights'] = tuple((int(w)+sign*D*b) % m for w,b in zip(source[side+'_weights'], beta[1:]))
    leaf.update(auxiliary_bits=sum(not a and not b for a,b in zip(leaf['left_weights'], leaf['right_weights'])),
                interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
                construction='balanced_affine_dyadic_QUBO_preserving_rechart', rechart_base=C,
                rechart_digit=D, rechart_beta=beta, uniform_linear_recurrence_proved=False,
                global_minimality_proved=False, coefficients_and_interaction_graph_unchanged=True)
    return leaf


def balanced_allowed_residues(x,y,D,C):
    """Exact periodic zero-divisor roots, including D**2 not divisible by M."""
    x=np.asarray(x,dtype=np.int64);y=np.asarray(y,dtype=np.int64)
    if x.shape!=y.shape or x.ndim!=1 or not len(x) or C<2 or C&(C-1) or D<2 or D&(D-1):
        raise ValueError('aligned bounded dyadic root census required')
    if C>256 or np.any((x*y-1)%(D*C)):
        raise ValueError('exact inverse chart and root base at most256 required')
    t=np.arange(C,dtype=np.int64)
    allowed=(t[None,:]*(x-y)[:,None]-D*t[None,:]**2)%C==0
    period=1
    while period<C and not np.array_equal(allowed,np.tile(allowed[:,:period],(1,C//period))):
        period*=2
    return period,allowed[:,:period]


def affine_parity_kernel(words,width):
    """Exact GF2 nullspace for affine coefficients, including the constant.

    A chart word becomes the row (1,bits). No numerical rank or SAT
    certificate is used. This is a necessary restriction for this fixed
    zero chart, not an obstruction to other charts or other QUBOs.
    """
    if not 1<=width<=25 or any(type(w) is not int or not 0<=w<1<<(width-1) for w in words):
        raise ValueError('bounded integer Boolean chart words required')
    rows=[1+2*w for w in words];basis={}
    for row in rows:
        while row:
            pivot=(row & -row).bit_length()-1
            if pivot in basis:
                row^=basis[pivot]
            else:
                basis[pivot]=row
                break
    kernel=[]
    for column in range(width):
        if column in basis:
            continue
        vector=1<<column
        for pivot in sorted(basis,reverse=True):
            if (basis[pivot]&vector).bit_count()%2:
                vector^=1<<pivot
        if any((row&vector).bit_count()%2 for row in rows):
            raise AssertionError('exact affine parity null vector failed')
        kernel.append(vector)
    return len(basis),kernel


def rechart_domain(source, C):
    """Stream an independently verified chart; never build full-cube features.

    The sparse full-cube oracle supplies ALL zeros, not a selected section.
    The finite matching models still reject aliases rather than silently
    discarding them. Memory for the chart depends on its zeros, not 2**n.
    """
    balanced_decoder(source, (0,)*(source['variables']+1), C)
    audit = verify_shared_leaf(source)
    n = source['variables']; m = source['modulus']; D = m//C
    if n > 24 or len(audit['all_zero_words']) > 16384:
        raise ValueError('finite streamed chart limited to24 coordinates and16384 zeros')
    words = np.asarray(audit['all_zero_words'],dtype=np.uint64)
    bits = ((words[:,None] >> np.arange(n,dtype=np.uint64)) & 1).astype(np.int64)
    if sum(map(abs, source['coefficients'])) >= 2**48:
        raise ValueError('safe exact coefficient envelope required')
    chart = np.column_stack((np.ones(len(bits), dtype=np.int64), bits))
    x = (source['left_offset']+bits @ np.asarray(source['left_weights'], dtype=np.int64)) % m
    y = (source['right_offset']+bits @ np.asarray(source['right_weights'], dtype=np.int64)) % m
    expected = {v for v in range(m) if math.gcd(v,m) == 1}
    if len(words) != len(expected) or set(map(int,y)) != expected:
        raise ValueError('exactly one zero per unit is needed for the bijection model; do not discard aliases')
    groups = [np.flatnonzero(y % D == residue) for residue in sorted(set(map(int, y % D)))]
    if any(len(rows) != C for rows in groups):
        raise AssertionError('complete unit fibers must each contain C labels')
    period,allowed=balanced_allowed_residues(x,y,D,C)
    divisors = C // np.gcd((x-y) % C, C) if D*D % m == 0 else None
    permitted_odd=np.any(allowed[:,np.arange(period)%2==1],axis=1)
    rank,kernel=affine_parity_kernel([int(w) for w in words[~permitted_odd]],n+1)
    return dict(words=words, bits=bits, chart=chart, x=x, y=y, groups=groups,
                high=y//D, required_beta_divisors=divisors, C=C, D=D,
                allowed_beta_period=period,allowed_beta_residues=allowed,
                necessary_affine_parity_rank=rank,necessary_affine_parity_kernel=kernel,
                zero_chart_streamed_from_sparse_independent_audit=True,
                complete_quadratic_feature_matrix_allocated=False,
                source_complete_cube_assignments=audit['complete_cube_assignments'])


def search(source, C, output, *, seconds=25):
    import gurobipy as gp
    if not 1 <= seconds <= 60:
        raise ValueError('short bounded rechart probe required')
    started = time.monotonic(); domain = rechart_domain(source,C)
    n = source['variables']; m = source['modulus']; D = domain['D']
    baseline = metrics(source)['shared_decoder_ports']
    width = n+1
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0); env.setParam('ThreadLimit',1); env.start()
        with gp.Model('coefficient_free_balanced_decoder_ports',env=env) as model:
            model.Params.Threads=1; model.Params.SoftMemLimit=1
            model.Params.PreSOS1BigM=0; model.Params.MIPFocus=1
            model.Params.IntFeasTol=1e-9; model.Params.FeasibilityTol=1e-9
            beta = model.addMVar(width,vtype=gp.GRB.INTEGER,lb=0,ub=C-1)
            values = model.addMVar((width,C),vtype=gp.GRB.BINARY)
            model.addConstr(values.sum(axis=1)==1)
            model.addConstr(beta==values @ np.arange(C,dtype=float))
            # Root rows that forbid every odd residue force B(row)=0 mod2.
            # Expose the exact GF2 kernel directly instead of making the MILP
            # rediscover these dense modular implications by branching.
            kernel=domain['necessary_affine_parity_kernel']
            beta_parity=values[:,1::2].sum(axis=1)
            if not kernel:
                model.addConstr(beta_parity==0)
            else:
                free_parity=model.addMVar(len(kernel),vtype=gp.GRB.BINARY)
                incidence=np.asarray([[(v>>i)&1 for v in kernel] for i in range(width)],dtype=float)
                parity_carry=model.addMVar(width,vtype=gp.GRB.INTEGER,lb=0,ub=incidence.sum(axis=1)//2)
                model.addConstr(incidence @ free_parity==beta_parity+2*parity_carry)
                free_parity.Start=np.zeros(len(kernel));parity_carry.Start=np.zeros(width)
                free_parity.BranchPriority=20
            # Adding the exact common root period to the constant merely
            # translates high labels and preserves every allowed root.
            period=domain['allowed_beta_period']
            beta[0].UB = period-1
            sums = domain['chart'].astype(float) @ beta
            quotient = model.addMVar(len(domain['words']),vtype=gp.GRB.INTEGER,lb=0,
                ub=((C-1)*domain['chart'].sum(axis=1))//period)
            residue=model.addMVar(len(domain['words']),vtype=gp.GRB.INTEGER,lb=0,ub=period-1)
            roots=model.addMVar((len(domain['words']),period),vtype=gp.GRB.BINARY,
                ub=domain['allowed_beta_residues'].astype(int))
            model.addConstr(roots.sum(axis=1)==1)
            model.addConstr(residue==roots @ np.arange(period,dtype=float))
            model.addConstr(sums==residue+period*quotient)
            high = model.addMVar(len(domain['words']),vtype=gp.GRB.INTEGER,lb=0,ub=C-1)
            carry = model.addMVar(len(domain['words']),vtype=gp.GRB.INTEGER,lb=0,
                ub=(domain['high']+(C-1)*domain['chart'].sum(axis=1))//C)
            model.addConstr(domain['high']+sums==high+C*carry)
            highvars = high.tolist()
            orders = []
            for rows in domain['groups']:
                for k,at in enumerate(rows):
                    for bt in rows[k+1:]:
                        order = model.addVar(vtype=gp.GRB.BINARY)
                        model.addGenConstrIndicator(order,True,highvars[int(at)]-highvars[int(bt)],gp.GRB.LESS_EQUAL,-1)
                        model.addGenConstrIndicator(order,False,highvars[int(bt)]-highvars[int(at)],gp.GRB.LESS_EQUAL,-1)
                        order.Start = int(domain['high'][at] < domain['high'][bt])
                        orders.append(order)
            ports = []
            for i,(a,b) in enumerate(zip(source['left_weights'],source['right_weights'])):
                overlap = []; forbidden = []
                for v in range(C):
                    left = (int(a)-D*v) % m; right = (int(b)+D*v) % m
                    overlap.append(int(bool(left and right)))
                    forbidden.append(int(not left and not right))
                if any(forbidden):
                    model.addConstr(values[i+1] @ np.asarray(forbidden,dtype=float)==0)
                ports.append(values[i+1] @ np.asarray(overlap,dtype=float))
            model.setObjective(gp.quicksum(ports),gp.GRB.MINIMIZE)
            beta.Start=np.zeros(width); start=np.zeros((width,C));start[:,0]=1; values.Start=start
            quotient.Start=np.zeros(len(domain['words'])); residue.Start=np.zeros(len(domain['words']))
            root_start=np.zeros((len(domain['words']),period));root_start[:,0]=1;roots.Start=root_start
            high.Start=domain['high']; carry.Start=np.zeros(len(domain['words']))
            beta.BranchPriority=10
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started));model.optimize()
            best=None; candidate=None; failed=None
            if model.SolCount:
                numbers=np.asarray(beta.X); chosen=tuple(map(int,np.rint(numbers)))
                if np.max(np.abs(numbers-np.asarray(chosen))) < 1e-7:
                    candidate=balanced_decoder(source,chosen,C)
                    # No feasibility or optimality claim relies on floating MILP
                    # tolerances. Both semantics and completeness are re-audited.
                    try:
                        candidate['verification']=verify_shared_leaf(candidate)
                        candidate['metrics']=metrics(candidate)
                        if candidate['auxiliary_bits']:
                            raise ValueError('model produced a hidden auxiliary')
                        best=candidate
                    except ValueError as error:
                        failed=str(error)
            report=dict(format='cryptoqubo.balanced-dyadic-decoder-rechart.v1',modulus=m,
                physical_variables=n,rechart_base=C,rechart_digit=D,source_shared_ports=baseline,
                coefficient_solver_invoked=False,source_zero_count=len(domain['words']),
                exact_zero_divisor_root_period=period,nonlinear_arithmetic_roots_tabulated_exactly=True,
                exact_affine_parity_rank=domain['necessary_affine_parity_rank'],
                exact_affine_parity_kernel=kernel,necessary_parity_cuts_in_model=True,
                exact_one_zero_per_unit_checked=True,all_existing_zero_words_retained=True,
                native_search_binaries_not_physical_variables=True,hidden_auxiliaries_forbidden=True,
                numeric_status=int(model.Status),numeric_nodes=float(model.NodeCount),
                numeric_objective=float(model.ObjVal) if model.SolCount else None,
                numeric_bound=float(model.ObjBound),verified=best is not None,verification_failure=failed,
                improved_decoder_port_count=best is not None and best['metrics']['shared_decoder_ports']<baseline,
                public_catalog_mutated=False,uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started)
            if best:
                report['best_certificate']=best
                report['verified_shared_ports']=best['metrics']['shared_decoder_ports']
                report['exact_port_COPY_total_with_two_odd_offset_ports']=n+best['metrics']['shared_decoder_ports']+2
    atomic_json(output,report)
    print({k:report[k] for k in ('modulus','rechart_base','source_shared_ports','verified','improved_decoder_port_count','seconds')},flush=True)
    return report


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modulus',type=int,required=True)
    parser.add_argument('--base',type=int,required=True)
    parser.add_argument('--seconds',type=float,default=25)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    search(compile_shared_inverse_leaf(args.modulus),args.base,args.output,seconds=args.seconds)
