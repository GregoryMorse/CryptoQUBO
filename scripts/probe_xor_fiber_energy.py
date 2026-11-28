"""Look for a new exact shared-decoder quotient, not a fixed literal projection."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse,json,sys,time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.dyadic_affine_cell_fit import prepare
from compiler.xor_fiber_energy import (conditional_separator,free_high_phase_directions,minimum,
    order_two_directions,project_words)
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,compile_shared_inverse_leaf,
    inverse_leaf_fingerprint,metrics,shared_leaf_rank,verify_shared_leaf)
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json


def project_readout(parent,direction,proof,*,whole_cube):
    n=parent['variables'];m=parent['modulus'];keep=proof['retained_axes'];pivot=proof['pivot']
    if whole_cube:
        C=np.asarray([[parent[s+'_offset'],*(parent[s+'_weights'][i] for i in keep)]
                      for s in ('left','right')],dtype=np.int64).T
    else:
        zeros=np.asarray(parent['verification']['all_zero_words'],dtype=np.int64)
        words=project_words(zeros,direction,n,pivot=pivot)
        B=(zeros[:,None]>>np.arange(n))&1
        W=np.asarray([parent[s+'_weights'] for s in ('left','right')],dtype=np.int64).T
        T=(B@W+[parent['left_offset'],parent['right_offset']])%m
        A=np.column_stack((np.ones(len(words),dtype=np.int64),(words[:,None]>>np.arange(n-1))&1))
        if m&(m-1):
            from sat_qubo.modular_qubo import _is_prime,solve_prime_modular_linear_system,solve_composite_modular_linear_system
            solve=solve_prime_modular_linear_system if _is_prime(m) else solve_composite_modular_linear_system
            fits=[solve(A.tolist(),T[:,i].tolist(),m) for i in range(2)]
            if any(fit is None for fit in fits):return None
            C=np.asarray([fit.particular for fit in fits],dtype=np.int64).T
        else:
            try:
                p=prepare(A,T,m);C=p['inverse']@T[p['pivots']]%m
            except ValueError:
                from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system as solve
                fits=[solve(A.tolist(),T[:,i].tolist(),m) for i in range(2)]
                if any(fit is None for fit in fits):return None
                C=np.asarray([fit.particular for fit in fits],dtype=np.int64).T
        if np.any((A@C-T)%m):return None
    q=proof['coefficients'];import math
    gcd=(math.gcd(*q) or 1) if q is not None else 1
    return dict(modulus=m,target=1,variables=n-1,left_offset=int(C[0,0]),right_offset=int(C[0,1]),
                left_weights=C[1:,0].tolist(),right_weights=C[1:,1].tolist(),coefficients=None if q is None else [v//gcd for v in q],
                auxiliary_bits=int(np.count_nonzero(np.all(C[1:]==0,axis=1))),
                interface='two_overlapping_linear_residue_decoders',
                construction_type='exact_xor_fiber_quadratic_minimum',
                preserves_decoders_on_entire_cube=whole_cube,source_parent_fingerprint=inverse_leaf_fingerprint(parent),
                xor_fiber={k:v for k,v in proof.items() if k!='coefficients'},uniform_linear_recurrence_proved=False)


def run(output,moduli,seconds,refit,allow_conditional=False,orbit_phase=False):
    start=time.monotonic();validate_current_catalog()
    if output.exists() or not 1<=seconds<=120:raise ValueError('fresh bounded quotient run required')
    catalog=json.loads(SHARED_CATALOG.read_bytes())
    report=dict(status='running',source_catalog_sha256=EXPECTED,records=[],verified_candidates=[],modular_catalog_mutated=False,
                allow_conditional=allow_conditional,orbit_phase=orbit_phase)
    deadline=start+seconds
    for modulus in moduli:
        if time.monotonic()>=deadline:break
        parent=(compile_shared_inverse_leaf(modulus) if modulus<=4096 else
                next(x for x in catalog['entries'] if x['modulus']==modulus))
        n=parent['variables'];order=set(order_two_directions(parent['left_weights'],parent['right_weights'],modulus,support=6))
        phase={}
        if orbit_phase:
            for d,j,f,l in free_high_phase_directions(parent,support=6):phase.setdefault(d,(j,f,l))
        dirs=order|({sum(1<<i for i in axes) for k in (2,3) for axes in combinations(range(n),k)}
                    if refit and modulus<=4096 else set())|phase.keys()
        stats=Counter();record=dict(modulus=modulus,parent_variables=n,proposed_directions=len(dirs),
                                    whole_cube_directions=len(order),high_orbit_phase_directions=len(phase),counts=stats,
                                    separator_certificates=[],improvements=[])
        report['records'].append(record)
        for direction in sorted(dirs,key=lambda d:(d not in (order|phase.keys()),d.bit_count(),d)):
            if time.monotonic()>=deadline:break
            for pivot in (i for i in range(n) if direction>>i&1):
                proof=minimum(parent['coefficients'],n,direction,max_boundary=13,pivot=pivot)
                stats[proof['status']]+=1
                if not proof['coefficients'] and (not allow_conditional or n>19
                                                   or proof['status']!='exact_minimum_nonquadratic'):continue
                shifted=phase.get(direction);whole=direction in order or shifted is not None
                child=project_readout(shifted[2] if shifted else parent,direction,proof,whole_cube=whole)
                if child is None:stats['affine_refit_infeasible']+=1;continue
                if shifted:
                    child.update(source_parent_fingerprint=inverse_leaf_fingerprint(parent),
                                 high_orbit_phase=dict(phase_axis=shifted[0],energy_free_axis=shifted[1]))
                if child['coefficients'] is None:
                    repair=conditional_separator(parent['coefficients'],n,proof,parent['verification']['all_zero_words'])
                    stats[repair['status']]+=1
                    if 'dual' in repair:
                        record['separator_certificates'].append(dict(direction=direction,pivot=pivot,boundary=proof['boundary'],**repair))
                    if not repair['coefficients']:continue
                    child.update(coefficients=repair['coefficients'],construction_type='same_zero_set_xor_fiber_conditional_separator',
                                 xor_fiber={k:v for k,v in repair.items() if k!='coefficients'})
                if child['variables']>24:stats['exact_energy_and_decoder_identity_needs_typed_proof']+=1;continue
                if child['auxiliary_bits']:stats['unpriced_auxiliary_port']+=1;continue
                if shared_leaf_rank(child)>=shared_leaf_rank(parent):continue
                child['verification']=(audit(child)[0] if child['variables']<=20 else verify_shared_leaf(child))
                stats['verified_improvement']+=1
                name=f'xor_m{modulus}_{direction}_{pivot}.json';atomic_json(output.parent/name,child)
                row=dict(path=name,modulus=modulus,direction=direction,pivot=pivot,
                         variables=child['variables'],metrics=metrics(child),whole_cube_decoder_identity=whole)
                record['improvements'].append(row);report['verified_candidates'].append(row)
        atomic_json(output,report);print('XOR_FIBER',modulus,dict(stats),flush=True)
        if report['verified_candidates']:break
    validate_current_catalog();report.update(status='complete' if time.monotonic()<deadline else 'deadline',seconds=time.monotonic()-start)
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',default=[512,1024,2048,4096,8192,16384,32768]);p.add_argument('--seconds',type=float,default=30)
    p.add_argument('--refit',action='store_true');p.add_argument('--conditional',action='store_true')
    p.add_argument('--orbit-phase',action='store_true')
    a=p.parse_args();run(a.output.resolve(),a.moduli,a.seconds,a.refit,a.conditional,a.orbit_phase)
