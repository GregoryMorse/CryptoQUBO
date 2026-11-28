"""Domain-aware technology mapping of the two-MAJ5 inverse81 circuit.

Keep the promised-input trit domain explicit. Enumerate compatible published
six-port facet cells for each MAJ5 gate, symmetrize them to zero Ising fields,
and optimize their positive composition. The resulting integer QUBO is always
independently checked on the full cube; weights alone are not a certificate.
"""
from pathlib import Path
from fractions import Fraction
from math import gcd
from functools import reduce
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from sat_qubo.ternary_unit_chart import midpoint_unit81_leaf,canonical_unit27_parent_leaf,canonical_unit81_state_bits,UNIT81_MIDPOINT_PROGRAM
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,inverse_leaf_fingerprint,restrict_coefficients
from scripts.probe_popcount_cell_decomposition import cell_coefficients
from scripts.repair_midpoint_ghosts_with_any_cell import embed
from scripts.polish_streaming_fixed_leaf import features,atomic_json


def run(output,seconds=20):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh promised-input circuit mapping required')
    began=time.monotonic();source=midpoint_unit81_leaf();domain=canonical_unit27_parent_leaf();n=9
    _,F=features(range(512),n);F=F.astype(np.int64);columns=[];descriptions=[];warm=[];ids={}
    zeros=np.asarray(source['verification']['all_zero_words']);Q0=np.asarray(source['coefficients'])
    def add(q,description,weight=0):
        q=np.asarray(q,dtype=np.int64);key=tuple(map(int,q))
        if key not in ids:
            if np.any(F@q<0)or np.any((F@q)[zeros]):raise ValueError('candidate cell violates its full-cube source promise')
            ids[key]=len(columns);columns.append(q);descriptions.append(description);warm.append(0)
        warm[ids[key]]+=weight
    for ports,negations,weight in UNIT81_MIDPOINT_PROGRAM:
        add(cell_coefficients(n,ports,negations),dict(kind='midpoint',ports=ports,negations=negations),weight)
    add(cell_coefficients(n,(0,1,2),(0,0,0)),dict(kind='input_NAE',ports=(0,1,2)),0)
    add(cell_coefficients(n,(0,3,4),(0,1,0)),dict(kind='input_NAE',ports=(0,3,4)),0)
    hz=iz=0
    for raw in domain['verification']['all_zero_words']:
        bits=[raw>>j&1 for j in range(5)];h,i=canonical_unit81_state_bits(bits)
        hz|=1<<(raw+(h<<5))
        other=sum(bits[j]<<k for k,j in enumerate((1,2,3,4)))+(h<<4)
        iz|=1<<(other+(i<<5))
    catalog=FiniteRelationCellCatalog();Q,Z=catalog.cells(6);counts=[]
    for gate,ports,mask in(('h',(0,1,2,3,4,7),hz),('i',(1,2,3,4,7,8),iz)):
        indices=np.flatnonzero((Z&np.uint64(mask))==np.uint64(mask));counts.append(dict(gate=gate,compatible_facets=len(indices)))
        for index in indices:
            q=embed(Q[int(index)],ports,n)
            sym=q+np.asarray(restrict_coefficients(q.tolist(),[(i,1,-1)for i in range(n)],n),dtype=np.int64)
            divisor=reduce(gcd,map(abs,map(int,sym)),0)
            if not divisor:continue
            sym//=divisor
            add(sym,dict(kind='symmetrized_promised_MAJ5_facet',gate=gate,ports=ports,
                facet_index=int(index),positive_symmetrization_divisor=divisor))
    C=np.column_stack(columns);warm=np.asarray(warm)
    if not np.array_equal(C@warm,Q0):raise ValueError('constructive warm composition differs from source')
    bits,_=features(range(512),9)
    X=(source['left_offset']+bits.astype(np.int64)@np.asarray(source['left_weights']))%81
    Y=(source['right_offset']+bits.astype(np.int64)@np.asarray(source['right_weights']))%81
    bad=X*Y%81!=1;best=source;weights=warm.astype(float)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        with gp.Model('promised_MAJ5_cell_mapper',env=env)as m:
            m.Params.Threads=1;m.Params.SoftMemLimit=1;m.Params.FeasibilityTol=1e-9;m.Params.IntFeasTol=1e-9
            w=m.addMVar(len(columns),lb=0,ub=138);q=m.addMVar(46,lb=-3,ub=3,vtype=gp.GRB.INTEGER)
            T=m.addVar(lb=0,ub=3,vtype=gp.GRB.INTEGER);used=m.addMVar(46,vtype=gp.GRB.BINARY)
            absolute=m.addMVar(46,lb=0,ub=3)
            m.addConstr(q==C.astype(float)@w);m.addConstr(q<=T);m.addConstr(q>=-T)
            m.addConstr(q<=3*used);m.addConstr(q>=-3*used);m.addConstr(q<=absolute);m.addConstr(q>=-absolute)
            m.addMConstr(F[bad].astype(float),q,'>',np.ones(int(bad.sum())))
            q.Start=Q0;w.Start=warm;T.Start=3;used.Start=(Q0!=0).astype(int);absolute.Start=np.abs(Q0)
            m.setObjectiveN(T,0,priority=3);m.setObjectiveN(used.sum(),1,priority=2);m.setObjectiveN(absolute.sum(),2,priority=1)
            m.Params.TimeLimit=max(.1,seconds-(time.monotonic()-began));m.optimize()
            status=int(m.Status);solutions=int(m.SolCount)
            if m.SolCount and np.max(np.abs(q.X-np.rint(q.X)))<1e-6:
                candidate=dict(source,coefficients=list(map(int,np.rint(q.X))))
                candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
                if not set(source['verification']['all_zero_words']).issubset(candidate['verification']['all_zero_words']):
                    raise ValueError('integer point lost the promised circuit zero states')
                if tuple(metrics(candidate)[k]for k in('maxQ','nnz','L1'))<tuple(metrics(best)[k]for k in('maxQ','nnz','L1')):
                    candidate['source_midpoint_cells']=candidate.pop('midpoint_cells')
                    candidate['source_promised_input_majority_circuit']=candidate.pop('promised_input_majority_circuit')
                    candidate.update(construction_type='positive_promised_MAJ5_relation_cell_mapping',
                        source_polynomial_restriction_claimed=False,
                        canonical_circuit_zero_set_is_a_subset=True,
                        canonical_circuit_zero_set_is_exact=(set(candidate['verification']['all_zero_words'])==set(source['verification']['all_zero_words'])))
                    best=candidate;weights=w.X.copy()
    rational=None
    for limit in(100,10000,1000000):
        ws=[Fraction(float(v)).limit_denominator(limit)for v in weights]
        if all(v>=0 for v in ws)and all(sum(v*int(c)for v,c in zip(ws,C[i]))==a for i,a in enumerate(best['coefficients'])):
            rational=[dict(cell=i,numerator=v.numerator,denominator=v.denominator)for i,v in enumerate(ws)if v];break
    result=dict(format='cryptoqubo.promised-MAJ5-inverse81-technology-mapping.v1',
        status='finite_positive_cell_mapping_verified',source_fingerprint=inverse_leaf_fingerprint(source),
        source_metrics=metrics(source),best_metrics=metrics(best),best_certificate=best,
        numeric_status=status,solutions=solutions,domain_promise_is_essential=True,
        compatible_gate_facets=counts,cell_columns=[list(map(int,q))for q in columns],descriptions=descriptions,
        exact_rational_positive_weights=rational,global_optimality_NOT_claimed=True,
        uniform_compiler_proved=False,production_catalog_mutated=False,seconds=time.monotonic()-began)
    atomic_json(output,result);print(counts,len(columns),metrics(best),result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=20);a=p.parse_args();run(a.output,a.seconds)
