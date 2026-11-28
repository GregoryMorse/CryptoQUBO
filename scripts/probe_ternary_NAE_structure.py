"""Exact positive NAE3/COPY decomposition of verified ternary energies.

This is a restricted technology-library experiment, not a circuit-extraction
claim. A positive result is checked as a rational WHOLE-polynomial identity;
failure excludes only this nonnegative sum of signed NAE3 and COPY cells.
"""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf,inverse_leaf_fingerprint
from sat_qubo.modular_cache import _zero_auxiliary_vector
from scripts.polish_streaming_fixed_leaf import atomic_json


def cells(leaf):
    n=leaf['variables'];zeros=leaf['verification']['all_zero_words'];answer=[]
    for ports in combinations(range(n),3):
        for phase in range(4):
            signs=(1,-1 if phase&1 else 1,-1 if phase&2 else 1)
            # NAE3 penalizes only the two all-equal complemented words.
            if any(len({((w>>i)&1)^(s<0)for i,s in zip(ports,signs)})==1 for w in zeros):continue
            linear=[0]*n;pairs={};constant=1
            bases=[int(s<0)for s in signs]
            for i,b,s in zip(ports,bases,signs):constant-=b;linear[i]-=s
            for a,b in combinations(range(3),2):
                i,j=ports[a],ports[b];constant+=bases[a]*bases[b]
                linear[i]+=signs[a]*bases[b];linear[j]+=signs[b]*bases[a]
                pairs[i,j]=signs[a]*signs[b]
            answer.append(dict(kind='NAE3',ports=ports,phase=phase,
                coefficients=list(_zero_auxiliary_vector(constant,linear,pairs))))
    for i,j in combinations(range(n),2):
        for phase in(0,1):
            if any(((w>>i^w>>j)&1)!=phase for w in zeros):continue
            linear=[0]*n;linear[i]=linear[j]=1 if not phase else -1
            answer.append(dict(kind='COPY'if not phase else'complement_COPY',ports=(i,j),phase=phase,
                coefficients=list(_zero_auxiliary_vector(phase,linear,{(i,j):-2 if not phase else 2}))))
    return answer


def run(output):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh structure receipt required')
    began=time.monotonic();records=[]
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for p in(9,27,81,243):
            leaf=compile_shared_inverse_leaf(p);leaf['verification']=verify_shared_leaf(leaf)
            library=cells(leaf);target=leaf['coefficients']
            record=dict(modulus=p,variables=leaf['variables'],source_fingerprint=inverse_leaf_fingerprint(leaf),
                cells_vanishing_on_all_source_zeros=len(library),scope='positive signed NAE3 and COPY sums only')
            records.append(record)
            if not any(target):record.update(status='zero_energy_empty_decomposition',cells=[]);continue
            if not library:record['status']='no_nonzero_cell_in_this_library_vanishes_on_all_source_zeros';continue
            with gp.Model('positive_NAE_energy_identity',env=env)as model:
                model.Params.Threads=1;model.Params.TimeLimit=5;model.Params.SoftMemLimit=1
                model.Params.FeasibilityTol=1e-9
                matrix=np.asarray([c['coefficients']for c in library],dtype=float).T
                weights=model.addMVar(len(library),lb=0)
                model.addMConstr(matrix,weights,'=',np.asarray(target,dtype=float))
                model.setObjective(weights.sum());model.optimize();record['numeric_status']=int(model.Status)
                if not model.SolCount:record['status']='restricted_library_no_verified_decomposition';continue
                rational=[Fraction(float(w)).limit_denominator(100000)for w in weights.X]
                if any(w<0 for w in rational)or any(sum(w*c['coefficients'][i]for w,c in zip(rational,library))!=v for i,v in enumerate(target)):
                    record['status']='numeric_decomposition_not_exactly_reconstructed';continue
                record.update(status='exact_positive_local_cell_polynomial_identity',
                    cells=[dict(c,numerator=w.numerator,denominator=w.denominator)for w,c in zip(rational,library)if w],
                    exact_rational_identity=True,cell_nonnegativity='NAE truth table or squared literal difference')
    atomic_json(output,dict(status='finite_ternary_local_structure_probe_complete',records=records,
        uniform_compiler_proved=False,circuit_DAG_extracted=False,seconds=time.monotonic()-began))
    print([(r['modulus'],r['status'],len(r.get('cells',[])),r['cells_vanishing_on_all_source_zeros'])for r in records],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
