"""Synthesize verified leaf energies from positive odd-midpoint relation cells.

Keep ALL audited source zeros, require positive energy on arithmetic-invalid
words, and allow other arithmetic-valid aliases. Enumerating compatible cells
is finite and coefficient-free. Only the much smaller positive cell weights
are optimized. The source's coefficient vector need NOT be reconstructed.
"""
from pathlib import Path
from collections import Counter
from fractions import Fraction
import argparse
import hashlib
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_popcount_cell_decomposition import enumerate_cells,greedy_relation_cover
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf,metrics,inverse_leaf_fingerprint


def run(modulus,sizes,output,seconds=25):
    import gurobipy as gp
    if output.exists()or not 1<=seconds<=90:raise ValueError('fresh bounded cell-composition probe required')
    began=time.monotonic();leaf=compile_shared_inverse_leaf(modulus)
    n=leaf['variables']
    if n>14:raise ValueError('this complete-cube experiment is limited to14 native coordinates')
    bits,F=features(range(1<<n),n);F=F.astype(np.int64)
    x=(leaf['left_offset']+bits.astype(np.int64)@np.asarray(leaf['left_weights']))%modulus
    y=(leaf['right_offset']+bits.astype(np.int64)@np.asarray(leaf['right_weights']))%modulus
    invalid=x*y%modulus!=1;zero_words=np.asarray(leaf['verification']['all_zero_words'])
    library=enumerate_cells(bits,zero_words,sizes=sizes)
    C=np.asarray([c['coefficients']for c in library],dtype=np.int64).T
    common=np.ones(len(F),bool);histories=[]
    for size in sizes:
        for cell in library:
            if len(cell['indices'])!=size:continue
            common&=F@np.asarray(cell['coefficients'],dtype=np.int64)==0
        ghosts=np.flatnonzero(common&invalid)
        histories.append(dict(maximum_added_arity=size,common_zero_count=int(common.sum()),
            arithmetic_false_zeros=len(ghosts),false_product_histogram=dict(Counter(map(int,(x[ghosts]*y[ghosts])%modulus))),
            false_words=list(map(int,ghosts[:128]))))
    report=dict(format='cryptoqubo.shared-midpoint-cell-composition.v1',modulus=modulus,variables=n,
        source=leaf,source_fingerprint=inverse_leaf_fingerprint(leaf),sizes=sizes,
        cell_counts={str(size):sum(len(c['indices'])==size for c in library)for size in sizes},
        closure_history=histories,cells=library,production_catalog_mutated=False,
        exact_source_polynomial_identity_NOT_required=True,uniform_compiler_proved=False,
        scope='positive signed midpoint-popcount cells, fixed decoder and source-zero face')
    if np.any(common&invalid):
        report.update(status='restricted_cell_alphabet_cannot_exclude_all_arithmetic_ghosts',seconds=time.monotonic()-began)
        atomic_json(output,report);print(modulus,report['cell_counts'],histories,flush=True);return
    seed=greedy_relation_cover(F,library,F@np.asarray(leaf['coefficients'],dtype=np.int64))
    if seed is None:
        # Exact source-zero closure is unnecessary. Nonnegative cell sum is
        # already sound and contains every old semantic witness.
        warm=np.ones(len(library));initial=C@warm
    else:
        signatures={(tuple(c['indices']),tuple(c['negations'])):i for i,c in enumerate(library)}
        warm=np.zeros(len(library))
        for term in seed['terms']:warm[signatures[tuple(term['indices']),tuple(term['negations'])]]=1
        initial=np.asarray(seed['coefficients'],dtype=np.int64)
    cap=int(max(map(abs,initial)));best=None
    def consider(q,weights,stage):
        nonlocal best
        candidate=dict(leaf,coefficients=list(map(int,q)))
        if 'aliases'in candidate:candidate['decoder_source_aliases']=candidate.pop('aliases')
        try:verification=verify_shared_leaf(candidate)
        except ValueError:return
        candidate.update(verification=verification,metrics=metrics(candidate),
            source_polynomial_restriction_claimed=False,
            construction_type='positive_odd_midpoint_cell_composition',
            coefficient_source_fingerprint=inverse_leaf_fingerprint(leaf))
        if best is None or tuple(metrics(candidate)[k]for k in('maxQ','nnz','L1'))<tuple(metrics(best)[k]for k in('maxQ','nnz','L1')):
            best=candidate
            report['best_weights_float']=list(map(float,weights));report['best_stage']=stage
            report['best_exact_positive_cell_identity']=False
            report.pop('best_rational_cell_weights',None)
            for limit in(100,10000,1000000):
                rational=[Fraction(float(w)).limit_denominator(limit)for w in weights]
                if any(w<0 for w in rational):continue
                if all(sum(w*int(c)for w,c in zip(rational,C[i]))==int(value)for i,value in enumerate(q)):
                    report['best_exact_positive_cell_identity']=True
                    report['best_rational_cell_weights']=[dict(cell_index=i,numerator=w.numerator,denominator=w.denominator)
                        for i,w in enumerate(rational)if w]
                    break
    consider(initial,warm,'verified_greedy_or_all_cells_seed')
    report['seed_metrics']=metrics(best)if best else None
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        with gp.Model('positive_midpoint_composition',env=env)as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=2
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            w=model.addMVar(len(library),lb=0,ub=cap*C.shape[0]);q=model.addMVar(C.shape[0],lb=-cap,ub=cap,vtype=gp.GRB.INTEGER)
            T=model.addVar(lb=0,ub=cap,vtype=gp.GRB.INTEGER)
            used=model.addMVar(C.shape[0],vtype=gp.GRB.BINARY);absolute=model.addMVar(C.shape[0],lb=0,ub=cap)
            model.addConstr(q==C.astype(float)@w)
            model.addConstr(q<=T);model.addConstr(q>=-T)
            model.addConstr(q<=cap*used);model.addConstr(q>=-cap*used)
            model.addConstr(q<=absolute);model.addConstr(q>=-absolute)
            # Full wrong-state truth table, not equality to the old energy.
            model.addMConstr(F[invalid].astype(float),q,'>',np.ones(int(invalid.sum())))
            q.Start=initial;T.Start=cap;w.Start=warm;used.Start=(initial!=0).astype(int);absolute.Start=np.abs(initial)
            model.setObjectiveN(T,0,priority=3);model.setObjectiveN(used.sum(),1,priority=2)
            model.setObjectiveN(absolute.sum(),2,priority=1);model.setObjectiveN(w.sum(),3,priority=0)
            remaining=seconds-(time.monotonic()-began)
            if remaining>.1:
                model.Params.TimeLimit=remaining;model.optimize()
                report['numeric_status']=int(model.Status);report['solutions']=int(model.SolCount)
                if model.SolCount and np.max(np.abs(q.X-np.rint(q.X)))<1e-6:
                    consider(np.rint(q.X).astype(np.int64),w.X,'lexicographic_cell_weight_search')
    report.update(status='finite_cell_composition_independently_verified',best_certificate=best,
        source_metrics=metrics(leaf),best_metrics=metrics(best)if best else None,
        coefficient_optimality_NOT_claimed=True,seconds=time.monotonic()-began)
    atomic_json(output,report)
    print(modulus,report['cell_counts'],histories,report['best_metrics'],report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--sizes',type=int,nargs='+',default=[2,3,5]);p.add_argument('--seconds',type=float,default=25)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.modulus,tuple(a.sizes),a.output,a.seconds)
