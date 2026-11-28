"""QUBO-preserving inverse rechart via exact equal-trace-fiber matching.

Any permutation of units within fibers y+inverse(y)=S modulo M preserves
product one and complete unit coverage. Given one source zero per unit,
bipartite matching is exactly the required permutation constraint, not an
over-strong Sidon or arbitrary all-different proxy. Only decoder labelability
and actual COPY cost are searched; the source QUBO and graph are unchanged.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import time
import numpy as np
from scipy.sparse import coo_matrix
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_balanced_shared_rechart import affine_parity_kernel,rechart_domain
from scripts.search_inversion_orbit_rechart import orbit_decoder
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,verify_shared_leaf


def matching_geometry(domain,modulus):
    """Sparse exact permutation blocks, with identity as a complete seed."""
    x,y=domain['x'],domain['y'];trace=(x+y)%modulus
    groups=[np.flatnonzero(trace==value) for value in sorted(set(map(int,trace)))]
    count=sum(len(rows)**2 for rows in groups)
    if len(y)>4096 or count>65536 or any(len(rows)>128 for rows in groups):
        raise ValueError('bounded equal-sum matching census required')
    row_indices=[];column_indices=[];target_values=[];start=np.zeros(count);at=0
    for rows in groups:
        if len(set(map(int,y[rows]%4)))!=1:
            raise ValueError('equal unit traces must fix the low two bits')
        for old in rows:
            for new in rows:
                value=int(y[new]);total=int(trace[old])
                if value*(total-value)%modulus!=1:
                    raise AssertionError('noninverse equal-sum label')
                row_indices.append(int(old));column_indices.append(int(new))
                target_values.append(int((y[new]-y[old])//4))
                start[at]=int(old==new);at+=1
    indices=np.arange(count);shape=(len(y),count)
    row_matrix=coo_matrix((np.ones(count),(row_indices,indices)),shape=shape).tocsr()
    column_matrix=coo_matrix((np.ones(count),(column_indices,indices)),shape=shape).tocsr()
    target_matrix=coo_matrix((np.asarray(target_values,dtype=float),(row_indices,indices)),shape=shape).tocsr()
    if not (np.all(row_matrix@start==1) and np.all(column_matrix@start==1) and np.all(target_matrix@start==0)):
        raise AssertionError('identity matching seed failed')
    return dict(groups=groups,count=count,row_matrix=row_matrix,column_matrix=column_matrix,
                target_matrix=target_matrix,start=start,row_indices=row_indices,column_indices=column_indices)


def search(source,output,*,seconds=45):
    import gurobipy as gp
    if not 1<=seconds<=90:
        raise ValueError('short bounded matching probe required')
    started=time.monotonic();domain=rechart_domain(source,8);geometry=matching_geometry(domain,source['modulus'])
    n=source['variables'];width=n+1;m=source['modulus'];D=4;C=m//D
    rank,_=affine_parity_kernel([int(w) for w in domain['words']],width)
    if rank!=width:
        raise ValueError('odd unit minor required for the exhaustive modulo4 affine phase grammar')
    original=(source['right_offset'],*source['right_weights']);baseline=metrics(source)['shared_decoder_ports']
    # Equal traces imply equal unit residues modulo4. A full-rank GF2 minor
    # is invertible modulo4, proving every affine decoder change is 4*phase.
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('equal_inverse_sum_matching_affine_labelability',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.MIPFocus=1
            model.Params.PreSOS1BigM=0;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            phase=model.addMVar(width,vtype=gp.GRB.INTEGER,lb=0,ub=C-1)
            assignment=model.addMVar(geometry['count'],vtype=gp.GRB.BINARY)
            quotient=model.addMVar(len(domain['words']),vtype=gp.GRB.INTEGER,lb=0,ub=width+1)
            model.addMConstr(geometry['row_matrix'],assignment,gp.GRB.EQUAL,np.ones(len(domain['words'])))
            model.addMConstr(geometry['column_matrix'],assignment,gp.GRB.EQUAL,np.ones(len(domain['words'])))
            model.addConstr(domain['chart'].astype(float) @ phase==geometry['target_matrix'] @ assignment+C*quotient)
            phasevars=phase.tolist();costs=[]
            for i,(a,b) in enumerate(zip(source['left_weights'],source['right_weights'])):
                total=(int(a)+int(b))%m
                if not total:
                    if a%D or b%D:
                        costs.append(1)
                    else:
                        forbidden=(-int(b)//D)%C;below=model.addVar(vtype=gp.GRB.BINARY)
                        model.addGenConstrIndicator(below,True,phasevars[i+1],gp.GRB.LESS_EQUAL,forbidden-1)
                        model.addGenConstrIndicator(below,False,phasevars[i+1],gp.GRB.GREATER_EQUAL,forbidden+1)
                        below.Start=int(0<forbidden);costs.append(1)
                    continue
                if a%D and b%D:
                    costs.append(1);continue
                cancel_right=model.addVar(vtype=gp.GRB.BINARY);cancel_left=model.addVar(vtype=gp.GRB.BINARY)
                model.addConstr(cancel_right+cancel_left<=1)
                if b%D:cancel_right.UB=0
                else:model.addGenConstrIndicator(cancel_right,True,phasevars[i+1],gp.GRB.EQUAL,(-int(b)//D)%C)
                if a%D:cancel_left.UB=0
                else:model.addGenConstrIndicator(cancel_left,True,phasevars[i+1],gp.GRB.EQUAL,(int(a)//D)%C)
                cancel_right.Start=int(b==0);cancel_left.Start=int(a==0);costs.append(1-cancel_right-cancel_left)
            model.setObjective(gp.quicksum(costs),gp.GRB.MINIMIZE)
            phase.Start=np.zeros(width);assignment.Start=geometry['start'];quotient.Start=np.zeros(len(domain['words']))
            phase.BranchPriority=10
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started));model.optimize()
            best=None;failure=None
            if model.SolCount:
                numbers=np.asarray(phase.X);phase_values=tuple(map(int,np.rint(numbers)))
                if np.max(np.abs(numbers-np.asarray(phase_values)))<1e-7:
                    decoder=tuple((int(v)+D*p)%m for v,p in zip(original,phase_values))
                    candidate=orbit_decoder(source,decoder)
                    candidate.update(construction='affine_decoder_labelability_under_equal_sum_fiber_permutations',
                        output_phase_digit=D,output_phase_coefficients=phase_values,
                        modulo4_phase_grammar_complete_for_fixed_source_chart=True)
                    try:
                        if candidate['auxiliary_bits']:raise ValueError('hidden auxiliary after rechart')
                        candidate['verification']=verify_shared_leaf(candidate,deadline=time.monotonic()+25)
                        candidate['metrics']=metrics(candidate);best=candidate
                    except (ValueError,TimeoutError) as error:failure=str(error)
            report=dict(format='cryptoqubo.equal-sum-fiber-affine-rechart.v1',modulus=m,physical_variables=n,
                source_zero_count=len(domain['words']),source_shared_ports=baseline,
                matching_fibers=len(geometry['groups']),maximum_fiber_size=max(map(len,geometry['groups'])),
                assignment_search_binaries=geometry['count'],verified=best is not None,verification_failure=failure,
                improved_decoder_port_count=best is not None and best['metrics']['shared_decoder_ports']<baseline,
                source_chart_streamed=True,complete_quadratic_feature_matrix_allocated=False,
                exact_full_chart_GF2_rank=rank,modulo4_phase_grammar_complete_for_fixed_source_chart=True,
                all_different_constraints_used=False,coefficient_solver_invoked=False,
                search_binaries_not_physical_variables=True,public_catalog_mutated=False,
                numeric_status=int(model.Status),numeric_nodes=float(model.NodeCount),
                numeric_objective=float(model.ObjVal) if model.SolCount else None,numeric_bound=float(model.ObjBound),
                uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started)
            if best:
                report['best_certificate']=best;report['verified_shared_ports']=best['metrics']['shared_decoder_ports']
                report['exact_port_COPY_total_with_two_odd_offset_ports']=n+best['metrics']['shared_decoder_ports']+2
    atomic_json(output,report)
    print({k:report[k] for k in ('modulus','source_shared_ports','verified','improved_decoder_port_count','seconds')},flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modulus',type=int,required=True);parser.add_argument('--seconds',type=float,default=45)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();search(compile_shared_inverse_leaf(args.modulus),args.output,seconds=args.seconds)
