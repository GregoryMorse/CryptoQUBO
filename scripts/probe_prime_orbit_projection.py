"""Project prime inverse charts after exact affine relabelings of their orbits."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse,json,sys,time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.prime_orbit_readout import fit
from compiler.quotient_witness_separator import search
from compiler.xor_fiber_energy import project_words
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output,moduli,seconds,per_case,operations):
    if output.exists() or not 1<=seconds<=90 or not .1<=per_case<=5:raise ValueError('bounded fresh orbit probe required')
    validate_current_catalog();deadline=time.monotonic()+seconds;seen=set()
    report=dict(status='running',source_catalog_sha256=EXPECTED,records=[],verified_candidates=[],operations=operations)
    for m in moduli:
        if time.monotonic()>=deadline:break
        leaf=compile_shared_inverse_leaf(m);n=leaf['variables'];Z=leaf['verification']['all_zero_words']
        B=(np.asarray(Z,dtype=np.int64)[:,None]>>np.arange(n))&1
        T=(B@np.asarray([leaf['left_weights'],leaf['right_weights']],dtype=np.int64).T
           +[leaf['left_offset'],leaf['right_offset']])%m
        stats=Counter();r=dict(modulus=m,parent_variables=n,counts=stats,separators=[],complete=False)
        report['records'].append(r);complete=True
        for axes in (u for k in (2,3) for u in combinations(range(n),k)):
            if time.monotonic()>=deadline:complete=False;break
            d=sum(1<<i for i in axes)
            for pivot in axes:
                seed=project_words(Z,d,n,pivot=pivot)
                A=np.column_stack((np.ones(len(seed),dtype=np.int64),(seed[:,None]>>np.arange(n-1))&1))
                for operation in operations:
                    data=fit(A,T,m,operation);stats[data['status']]+=1
                    for solution in data['solutions']:
                        C=np.asarray(solution['coefficients'],dtype=np.int64)
                        if np.any(np.all(C[1:]==0,axis=1)):stats['auxiliary_solution_skipped']+=1;continue
                        key=(m,tuple(C.ravel()))
                        if key in seen:stats['duplicate_decoder']+=1;continue
                        seen.add(key)
                        child=dict(modulus=m,target=1,variables=n-1,auxiliary_bits=0,left_offset=int(C[0,0]),
                                    right_offset=int(C[0,1]),left_weights=C[1:,0].tolist(),right_weights=C[1:,1].tolist(),
                                    source_parent_fingerprint=inverse_leaf_fingerprint(leaf),
                                    orbit_projection=dict(operation=operation,axes=list(axes),pivot=pivot,switched=solution['switched']),
                                    construction_type='prime_orbit_projection_with_movable_zero_witnesses')
                        result=search(child,seed,seconds=min(per_case,max(.05,deadline-time.monotonic())),max_charts=80,
                                      seed_limit=2048)
                        r['separators'].append(dict(child,solve=result));stats[result['status']]+=1
                        if result['status']!='integer_verified_separator':continue
                        child['coefficients']=list(result['coefficients']);child['verification'],child['independent_scalar_audit']=audit(child)
                        if shared_leaf_rank(child)>=shared_leaf_rank(leaf):raise ValueError('non-improving variable count')
                        path=output.parent/f'prime_orbit_m{m}_{operation}_{d}_{pivot}.json';atomic_json(path,child)
                        report['verified_candidates'].append(dict(path=path.name,modulus=m,variables=n-1,metrics=metrics(child)))
                        print('PRIME_ORBIT_GAIN',m,n-1,metrics(child),flush=True)
            if report['verified_candidates'] and report['verified_candidates'][-1]['modulus']==m:complete=False;break
        r['complete']=complete;atomic_json(output,report);print('PRIME_ORBIT',m,dict(stats),flush=True)
    validate_current_catalog();report.update(status='completed_bounded_run',seconds=seconds-(deadline-time.monotonic()));atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',default=[23,29,31,17,19,11,13,37,43,47]);p.add_argument('--seconds',type=float,default=55)
    p.add_argument('--operations',nargs='+',choices=('negation','inversion','klein'),default=('negation','inversion'))
    p.add_argument('--per-case',type=float,default=2);a=p.parse_args();run(a.output.resolve(),a.moduli,a.seconds,a.per_case,a.operations)
