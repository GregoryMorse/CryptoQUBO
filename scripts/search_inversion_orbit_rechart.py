"""Relabel an exact inverse QUBO by independently swapping inversion orbits.

Each unit y is either kept or replaced by y**(-1). Both members of an
inversion orbit make the same choice, so coverage is automatic. The model
searches only affine decoder labelability and COPY-port cost: no separator,
all-different constraints, coefficient polishing, or new physical bits.
This is a finite QUBO-preserving rechart, not a uniform inverse compiler.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_balanced_shared_rechart import affine_parity_kernel,rechart_domain
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,verify_shared_leaf


def inversion_orbits(x,y):
    x=tuple(map(int,x));y=tuple(map(int,y))
    if len(x)!=len(y) or len(set(y))!=len(y) or set(x)!=set(y):
        raise ValueError('complete distinct inverse labels required')
    lookup={value:i for i,value in enumerate(y)};rows=[];index=np.full(len(y),-1,dtype=np.int64);fixed=[]
    for i,(a,b) in enumerate(zip(x,y)):
        partner=lookup[a]
        if x[partner]!=b:
            raise ValueError('label pairs are not an involution')
        if partner==i:
            fixed.append(i)
        elif i<partner:
            index[[i,partner]]=len(rows);rows.append((i,partner))
    if np.any((index<0)&(np.asarray(x)!=np.asarray(y))):
        raise AssertionError('missing nonfixed inversion orbit')
    return rows,index,fixed


def orbit_decoder(source,right_coefficients):
    m=source['modulus'];n=source['variables']
    if len(right_coefficients)!=n+1 or any(type(v) is not int or not 0<=v<m for v in right_coefficients):
        raise ValueError('canonical aligned affine decoder coefficients required')
    old_left=(source['left_offset'],*source['left_weights'])
    old_right=(source['right_offset'],*source['right_weights'])
    left=tuple((int(a)+int(b)-v)%m for a,b,v in zip(old_left,old_right,right_coefficients))
    leaf={k:source[k] for k in ('modulus','target','variables','coefficients')}
    leaf.update(left_offset=left[0],left_weights=left[1:],right_offset=right_coefficients[0],right_weights=right_coefficients[1:],
        auxiliary_bits=sum(not a and not b for a,b in zip(left[1:],right_coefficients[1:])),
        construction='affine_decoder_labelability_under_inversion_orbit_swaps',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        coefficients_and_interaction_graph_unchanged=True,uniform_linear_recurrence_proved=False,global_minimality_proved=False)
    return leaf


def search(source,output,*,seconds=45):
    import gurobipy as gp
    if not 1<=seconds<=60:
        raise ValueError('short bounded orbit-labelability probe required')
    started=time.monotonic();domain=rechart_domain(source,8)
    orbits,indices,fixed=inversion_orbits(domain['x'],domain['y'])
    n=source['variables'];width=n+1;m=source['modulus'];baseline=metrics(source)['shared_decoder_ports']
    rank,_=affine_parity_kernel([int(w) for w in domain['words']],width)
    if rank!=width or np.any((domain['x']-domain['y'])%8):
        raise ValueError('full GF2 column rank and self-inverse units modulo8 required')
    # All candidate orbit-swapped decoders equal the original Y modulo8 on
    # this chart. An odd full-rank minor is invertible modulo8, so EVERY
    # affine coefficient difference is divisible by8. This phase grammar
    # is exhaustive for this fixed chart, not a heuristic restriction.
    D=8;C=m//D
    original=(source['right_offset'],*source['right_weights'])
    # This matrix only duplicates an orbit decision on its two unit rows.
    incidence=np.zeros((len(domain['words']),len(orbits)),dtype=float)
    for i,j in orbits:incidence[[i,j],indices[i]]=1
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('inversion_orbit_affine_decoder_labelability',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.MIPFocus=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.PreSOS1BigM=0
            phase=model.addMVar(width,vtype=gp.GRB.INTEGER,lb=0,ub=C-1)
            swaps=model.addMVar(len(orbits),vtype=gp.GRB.BINARY)
            quotient=model.addMVar(len(domain['words']),vtype=gp.GRB.INTEGER,lb=0,ub=width+1)
            target=((domain['x']-domain['y'])//D)*(incidence @ swaps)
            model.addConstr(domain['chart'].astype(float) @ phase==target+C*quotient)
            phasevars=phase.tolist()
            costs=[];choices=[]
            for i,(a,b) in enumerate(zip(source['left_weights'],source['right_weights'])):
                total=(int(a)+int(b))%m
                if not total:
                    if a%D or b%D:
                        costs.append(1)
                    else:
                        forbidden=(-int(b)//D)%C
                        below=model.addVar(vtype=gp.GRB.BINARY)
                        model.addGenConstrIndicator(below,True,phasevars[i+1],gp.GRB.LESS_EQUAL,forbidden-1)
                        model.addGenConstrIndicator(below,False,phasevars[i+1],gp.GRB.GREATER_EQUAL,forbidden+1)
                        below.Start=int(0<forbidden);costs.append(1)
                    continue
                if a%D and b%D:
                    costs.append(1)
                    continue
                cancel_right=model.addVar(vtype=gp.GRB.BINARY)
                cancel_left=model.addVar(vtype=gp.GRB.BINARY)
                model.addConstr(cancel_right+cancel_left<=1)
                if b%D:
                    cancel_right.UB=0
                else:
                    model.addGenConstrIndicator(cancel_right,True,phasevars[i+1],gp.GRB.EQUAL,(-int(b)//D)%C)
                if a%D:
                    cancel_left.UB=0
                else:
                    model.addGenConstrIndicator(cancel_left,True,phasevars[i+1],gp.GRB.EQUAL,(int(a)//D)%C)
                cancel_right.Start=int(b==0);cancel_left.Start=int(a==0)
                choices.extend((cancel_right,cancel_left));costs.append(1-cancel_right-cancel_left)
            model.setObjective(gp.quicksum(costs),gp.GRB.MINIMIZE)
            phase.Start=np.zeros(width);swaps.Start=np.zeros(len(orbits));quotient.Start=np.zeros(len(domain['words']))
            swaps.BranchPriority=10;phase.BranchPriority=5
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started));model.optimize()
            best=None;failure=None
            if model.SolCount:
                numbers=np.asarray(phase.X);phase_values=tuple(map(int,np.rint(numbers)))
                values=tuple((int(a)+D*v)%m for a,v in zip(original,phase_values))
                if np.max(np.abs(numbers-np.asarray(phase_values)))<1e-7:
                    candidate=orbit_decoder(source,values)
                    candidate['output_phase_digit']=D;candidate['output_phase_coefficients']=phase_values
                    try:
                        if candidate['auxiliary_bits']:raise ValueError('hidden auxiliary after rechart')
                        candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
                        best=candidate
                    except ValueError as error:failure=str(error)
            report=dict(format='cryptoqubo.inversion-orbit-affine-rechart.v1',modulus=m,physical_variables=n,
                source_zero_count=len(domain['words']),inversion_orbits=len(orbits),fixed_units=len(fixed),
                source_shared_ports=baseline,verified=best is not None,verification_failure=failure,
                improved_decoder_port_count=best is not None and best['metrics']['shared_decoder_ports']<baseline,
                exact_full_chart_GF2_rank=rank,odd_offset_even_weights_enforced=rank==width,
                modulo8_phase_grammar_complete_for_fixed_source_chart=True,phase_digit=D,phase_base=C,
                coefficient_solver_invoked=False,all_different_constraints_used=False,
                native_search_binaries_not_physical_variables=True,public_catalog_mutated=False,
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
