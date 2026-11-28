#!/usr/bin/env python3
"""Exact64-transversal test of XOR3 with two equal nonzero half-weight outputs.

The true target is ANY valid parity code, not ALL valid codes. Complementing
both outputs then swapping them makes choices at input0/input1 canonical;
64 representatives cover every possible QUBO up to these exact symmetries.
Every UNSAT chart requires an integer-verified Farkas identity for UNBOUNDED
real coefficients. A negative applies to the retained-parent dyadic cut,
not arbitrary radices, released parents or different output weights.
"""
from __future__ import annotations
import argparse
from fractions import Fraction
import itertools
import math
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_functional_two_state_parity import geometry,selected_rows,normalize_fixed_chart,finite_case
from scripts.polish_streaming_fixed_leaf import atomic_json


def scalar_feature(bits):
    return (*bits,*(bits[i]*bits[j] for i in range(len(bits)) for j in range(i+1,len(bits))),1)


def primitive_case():
    raw=np.asarray([[(word>>i)&1 for i in range(3)] for word in range(8)])
    return geometry(raw,np.sum(raw,axis=1)%2)


def canonical_choices():
    for word in range(64):yield (0,0,*((word>>i)&1 for i in range(6)))


def verify_farkas(selection,certificate):
    """Independent scalar coefficient identity, no floating matrix oracle."""
    if len(selection)!=8 or any(bit not in (0,1) for bit in selection):return False
    inequality=[];threshold=[];equalities=[]
    for code in range(4):
        for word in range(8):
            bits=tuple((word>>i)&1 for i in range(3))+((code&1),(code>>1)&1)
            inequality.append(scalar_feature(bits));threshold.append(int((code.bit_count()%2)!=(word.bit_count()%2)))
    for word,alternative in enumerate(selection):
        first,second=((0,3) if word.bit_count()%2==0 else (1,2))
        code=(first,second)[alternative]
        equalities.append(scalar_feature(tuple((word>>i)&1 for i in range(3))+((code&1),(code>>1)&1)))
    y=certificate['inequality_weights'];z=certificate['zero_weights']
    if len(y)!=32 or len(z)!=8 or any(type(v) is not int for v in (*y,*z)) or min(y)<0:return False
    rhs=sum(v*t for v,t in zip(y,threshold))
    return rhs>0 and all(sum(v*row[i] for v,row in zip(y,inequality))+
        sum(v*row[i] for v,row in zip(z,equalities))==0 for i in range(16))


def farkas(case,selection,env):
    import gurobipy as gp
    zeros,_=selected_rows(case,selection)
    matrix=np.column_stack((case['matrix'].T,zeros.T,-zeros.T)).astype(np.int64)
    matrix=np.vstack((matrix,np.concatenate((case['threshold'],np.zeros(16,dtype=np.int64)))))
    rhs=np.zeros(17);rhs[-1]=1
    with gp.Model('small_exact_farkas_support',env=env) as model:
        model.Params.Threads=1;model.Params.Method=1;model.Params.FeasibilityTol=1e-9
        model.Params.SoftMemLimit=1;model.Params.TimeLimit=2
        weights=model.addMVar(48,lb=0)
        model.addMConstr(matrix.astype(float),weights,gp.GRB.EQUAL,rhs);model.setObjective(0);model.optimize()
        if not model.SolCount:return None
        values=weights.X
    rational=[Fraction(float(v)).limit_denominator(4096) for v in values]
    if any(sum(Fraction(int(v))*w for v,w in zip(row,rational))!=int(target) for row,target in zip(matrix,rhs)):
        import sympy as sp
        support=np.flatnonzero(values>1e-9)
        exact=sp.Matrix(matrix[:,support].tolist())
        try:solution,parameters=exact.gauss_jordan_solve(sp.Matrix(list(map(int,rhs))))
        except ValueError:return None
        if parameters.rows:solution=solution.subs({symbol:0 for symbol in solution.free_symbols})
        rational=[Fraction(0)]*48
        for i,value in zip(support,solution):rational[int(i)]=Fraction(int(value.p),int(value.q))
    if any(v<0 for v in rational):return None
    scale=math.lcm(*(v.denominator for v in rational))
    integers=[int(v*scale) for v in rational]
    divisor=math.gcd(*integers)
    if divisor:integers=[v//divisor for v in integers]
    proof=dict(inequality_weights=integers[:32],zero_weights=[integers[32+i]-integers[40+i] for i in range(8)])
    return proof if verify_farkas(selection,proof) else None


def xor_slice():
    """The actual retained-parent cut has an affine XOR3 coordinate slice."""
    case=finite_case();words=[]
    for free in range(8):
        raw=(0,1,1,1,0,(free>>0)&1,(free>>1)&1,(free>>2)&1)
        words.append(sum(bit<<i for i,bit in enumerate(raw)))
    parents=case['parents'][words];labels=case['labels'][words]
    basis=[np.zeros(8,dtype=np.int64),np.ones(8,dtype=np.int64)]
    basis.extend(np.asarray([(word>>i)&1 for word in range(8)]) for i in range(3))
    aliases=[]
    for column in parents.T:
        matches=[i for i,values in enumerate(basis) if np.array_equal(column,values)]
        if not matches:raise AssertionError('slice parent is not a constant or copy')
        i=matches[0];aliases.append((None,i,0) if i<2 else (i-2,0,1))
    if labels.tolist()!=[word.bit_count()%2 for word in range(8)]:raise AssertionError('slice is not XOR3')
    return dict(raw_free_coordinates=(5,6,7),raw_fixed_coordinates={0:0,1:1,2:1,3:1,4:0},
        parent_aliases=aliases,output_aliases=((3,0,1),(4,0,1)),labels=labels.tolist(),
        scope='fixed retained-majority-parent architecture only, not all radix encodings')


def certify(output):
    import gurobipy as gp
    begin=time.monotonic();case=primitive_case();charts=[]
    report=dict(format='cryptoqubo.xor3-two-half-state-exact-test.v1',status='running',charts=charts,
        slice=xor_slice(),continuous_coefficients_unbounded=True,any_valid_code_sufficient=True,
        canonical_transversals=64,all_transversals_before_symmetry=256,public_catalog_mutated=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for selection in canonical_choices():
            zeros,_=selected_rows(case,selection)
            with gp.Model('small_xor3_half_code',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.DualReductions=0
                model.Params.TimeLimit=2;model.Params.SoftMemLimit=1;model.Params.FeasibilityTol=1e-9
                q=model.addMVar(16,lb=-gp.GRB.INFINITY)
                model.addMConstr(case['matrix'].astype(float),q,gp.GRB.GREATER_EQUAL,case['threshold'].astype(float))
                model.addMConstr(zeros.astype(float),q,gp.GRB.EQUAL,np.zeros(8));model.setObjective(0);model.optimize()
                entry=dict(selection=selection,numeric_status=int(model.Status),status='unknown')
                if model.SolCount:
                    recovered=normalize_fixed_chart(case,selection,env,q.X)
                    if recovered['status']=='integer_functional_sat':entry.update(status='sat',certificate=recovered)
                elif model.Status==gp.GRB.INFEASIBLE:
                    proof=farkas(case,selection,env)
                    if proof is not None:entry.update(status='exact_unsat',farkas=proof)
            charts.append(entry);atomic_json(output,report)
            if entry['status']=='sat':break
    if any(entry['status']=='sat' for entry in charts):report['status']='verified_sat'
    elif len(charts)==64 and all(entry['status']=='exact_unsat' for entry in charts):
        report['status']='exact_unsat'
        report['architectural_consequence']='Two equal half-weight replacements cannot encode the recorded retained-parent4096 cut, regardless of coefficients or ANY representatives. Release more parents or change decoder coordinates instead.'
    else:report['status']='unknown'
    report['seconds']=time.monotonic()-begin;atomic_json(output,report)
    print({'status':report['status'],'charts':len(charts),'seconds':report['seconds']},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();certify(a.output)
