"""Test whether the quadratic refinement has new zero-fiber parity masks.

For an integer-affine S,choose(S,2) has quadratic part clique(a),where a is
its odd input-coefficient mask. A count cell with output coefficient4 and
S in{0,1,4,5} NECESSARILY has clique(a) affine on the actual parent care.
Every known real-affine Boolean root has such a zero mask. Search for any
additional mask,not another Boolean root enumeration. Exact UNSAT requires
an independently replayed RUP proof,not a timeout.
"""
from itertools import combinations
from pathlib import Path
from threading import Timer
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_quaternary_affine_carry_cell import geometry_master
from scripts.certify_affine_root_enumeration import replay_rup,explicit_empty_step
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,problem,roots,output,*,seconds=45,minimum_support=0):
    from pysat.solvers import Solver
    started=time.monotonic()
    if not 5<=seconds<=90 or not 0<=minimum_support<=33:raise ValueError('bounded exact zero-fiber test required')
    data=json.loads(source.read_text());pool=json.loads(roots.read_text());g=promoted_geometry(data['parent_base']);n=data['inputs']
    if pool['source_problem_sha256']!=hashlib.sha256(problem.read_bytes()).hexdigest():raise ValueError('bound complete root-pool problem required')
    with np.load(problem,allow_pickle=False)as f:A=f['A'];inverse=f['inverse'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
    if meta['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or tuple(g['words'])!=tuple(data['input_words']):raise ValueError('actual source care mismatch')
    if not np.array_equal(inverse@A[minor],np.eye(n+1,dtype=np.int64)):raise ValueError('unimodular inverse failed replay')
    quad=[g['span'].reduce(g['columns'][i]&g['columns'][j])[0]for i,j in combinations(range(n),2)];space=BinarySpan(quad);pivots=sorted(space.basis)
    def compact(v):return sum((v>>p&1)<<i for i,p in enumerate(pivots))
    if len(BinarySpan(compact(v[0])for v in space.basis.values()).basis)!=len(pivots):raise ValueError('care projection not injective')
    clauses,variables=geometry_master([compact(v)for v in quad],[0],n,outputs=1,fix_all=True);known=set()
    for coeff in pool['root_coefficients']:
        if len(coeff)!=n+1 or any(type(v)is not int for v in coeff):raise ValueError('aligned literal integer root required')
        truth=A@np.asarray(coeff,dtype=np.int64)
        if np.any((truth!=0)&(truth!=1)):raise ValueError('invalid root in parity exclusions')
        mask=sum((v&1)<<i for i,v in enumerate(coeff[1:]));value=0
        for (i,j),column in zip(combinations(range(n),2),quad):
            if mask>>i&1 and mask>>j&1:value^=column
        if value:raise ValueError('known Boolean root has nonzero refinement coset')
        known.add(mask)
    if len(known)!=len(pool['root_coefficients']):raise ValueError('distinct normalized real roots unexpectedly share an input parity mask')
    clauses.extend([-(i+1)if mask>>i&1 else i+1 for i in range(n)]for mask in sorted(known))
    if minimum_support:
        from pysat.card import CardEnc,EncType
        cardinality=CardEnc.atleast(list(range(1,n+1)),bound=minimum_support,top_id=variables,encoding=EncType.seqcounter)
        clauses.extend(cardinality.clauses);variables=cardinality.nv
    result=dict(format='cryptoqubo.quadratic-refinement-zero-fiber.v1',status='zero_fiber_unresolved_NOT_infeasibility',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),root_pool_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),
        known_zero_masks=len(known),inputs=n,care_rows=len(A),CNF_variables=variables,CNF_clauses=len(clauses),minimum_support=minimum_support,
        scope='Quadratic refinement masks on THIS fixed care only;not arbitrary nonlinear coordinates or general QUBOs.',
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result)
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True)as solver:
        timer=Timer(max(.01,seconds-(time.monotonic()-started)),solver.interrupt);timer.start()
        try:answer=solver.solve_limited(expect_interrupt=True)
        finally:timer.cancel()
        if answer is False:
            proof=explicit_empty_step(solver.get_proof());path=output.with_suffix('.drup');path.write_text('\n'.join(proof)+'\n')
            checked=replay_rup(clauses,proof,variables);result.update(status='exact_zero_fiber_equals_known_real_affine_root_masks',independent_RUP_replay=checked,
                proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        elif answer:
            model={abs(v):int(v>0)for v in solver.get_model()};mask=sum(model[i+1]<<i for i in range(n));value=0;truth=np.zeros(len(A),dtype=np.int64)
            for i in range(n):
                if mask>>i&1:truth^=A[:,i+1]
            for (i,j),column in zip(combinations(range(n),2),quad):
                if mask>>i&1 and mask>>j&1:value^=column
            fit=inverse@truth[minor]
            if value or mask in known or np.array_equal(A@fit,truth):raise ValueError('claimed new zero-fiber mask failed exact checks')
            result.update(status='new_exact_zero_refinement_mask_NOT_real_affine_Boolean_root',input_parity_mask=mask,
                failed_real_affine_fit_rows=int(np.count_nonzero(A@fit!=truth)),exact_full_care_zero_refinement_replayed=True)
    result['seconds']=time.monotonic()-started;atomic_json(output,result);print({k:result.get(k)for k in('status','input_parity_mask','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','roots','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=45);p.add_argument('--minimum-support',type=int,default=0)
    a=p.parse_args();run(a.source,a.problem,a.roots,a.output,seconds=a.seconds,minimum_support=a.minimum_support)
