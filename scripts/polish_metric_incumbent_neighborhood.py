"""Minimize physical coefficients around an already globally valid metric seed.

The full kernel is checked, but the radius-two neighborhood is deliberately
finite. Zero displacement is a verified feasible MIP start. Every returned
point is saved before its integer audit. No global optimality claim follows.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json,features,side_residues,separate,score,physical_score
from scripts.recover_dyadic_zero_lattice import full_smooth_kernel,verify_cached_basis
from scripts.probe_streaming_lattice_recovery import integer_lattice_repair


def choose_incumbent(data,source_sha256,incumbent):
    if incumbent is None:return tuple(data['coefficients'])
    if(incumbent.get('status')!='integer_prime_metric_HIT_REQUIRES_independent_replay'
       or incumbent.get('metric_source_sha256')!=source_sha256
       or any(incumbent.get(k)!=data.get(k)for k in
              ('catalog_sha256','modulus','left_basis','right_basis','variables','auxiliary_bits'))):
        raise ValueError('incumbent must be bound to this exact metric recovery')
    return tuple(incumbent['coefficients'])


def run(source,relaxation,catalog,output,seconds=40,incumbent=None):
    if output.exists()or not 10<=seconds<=80:raise ValueError('fresh finite incumbent polish required')
    start=time.monotonic();raw=source.read_bytes();d=json.loads(raw);prior=json.loads(relaxation.read_text())
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    if(d['status']!='integer_prime_metric_HIT_REQUIRES_independent_replay'
       or d['catalog_sha256']!=sha(catalog)or d['LP_sha256']!=sha(relaxation)):
        raise ValueError('source-bound globally checked metric seed required')
    seed=json.loads(incumbent.read_bytes())if incumbent is not None else None
    p=d['modulus'];L=d['left_basis'];R=d['right_basis'];n=len(L)+len(R)
    q=choose_incumbent(d,hashlib.sha256(raw).hexdigest(),seed)
    e=load_modular_cache(catalog)[p,1,False]
    if list(e[2])!=L or list(e[3])!=R or n>20:raise ValueError('decoder mismatch')
    _,Z=features(prior['selected_words'],n);Z=Z.astype(np.int64);_,proof=full_smooth_kernel(Z)
    B,index=verify_cached_basis(d['native_basis'],Z,proof['native_free_columns'],proof['congruence']['triangular_lattice_index'])
    if np.any(Z@np.asarray(q)):raise ValueError('new integer seed is off the new chart')
    left=side_residues(L,p);right=side_residues(R,p)
    bad,audit=separate(q,left,right,p,1,exact=True)
    if bad or audit['status']!='verified':raise ValueError('feasible start failed complete audit')
    known=set(d['known_constraint_words'])|set(prior['known_constraint_words'])|set(prior['selected_words'])
    report=dict(format='cryptoqubo.inequality-metric-prime-recovery.v1',status='polishing_verified_metric_incumbent',
        candidate_origin='verified-feasible-start-bounded-lattice-maxQ-minimization',modulus=p,left_basis=L,right_basis=R,
        left_offset=0,right_offset=0,variables=n,auxiliary_bits=0,catalog_sha256=sha(catalog),
        metric_source_sha256=hashlib.sha256(raw).hexdigest(),LP_sha256=sha(relaxation),
        incumbent_source_sha256=sha(incumbent)if incumbent is not None else None,
        baseline_score=score(e[6]),native_basis=d['native_basis'],
        metric_incumbent_score=score(q),full_integer_kernel_proof=proof,cached_basis_exact_index=index,
        radius=2,verified_zero_displacement_start=True,global_optimality_NOT_claimed=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-start;atomic_json(output,report)
    def checkpoint(v,check=None):
        report['raw_returned_integer_point']=list(v)
        if check is not None:report['returned_point_audit']=check
        save()
    save()
    result,status=integer_lattice_repair(dict(modulus=p,left_basis=L,right_basis=R,mode='product',target=1),
        left,right,B,q,known,cap=max(map(abs,q)),radius=2,timeout=max(2,seconds-(time.monotonic()-start)-3),
        threads=1,checkpoint=checkpoint,minimize_maximum=True)
    if result is not None:
        bad,check=separate(result,left,right,p,1,exact=True)
        if not bad and check['status']=='verified'and physical_score(result)<physical_score(q):q=result;audit=check
    report.update(status='integer_prime_metric_HIT_REQUIRES_independent_replay',coefficients=q,
        known_constraint_words=sorted(known),
        actual_score=score(q),physical_actual_score=physical_score(q),integer_audit=audit,neighborhood_solver_status=status,
        constant_also_bounded_in_this_finite_neighborhood=True,
        improved_from_metric_seed=score(q)<tuple(report['metric_incumbent_score']))
    save();print(p,report['metric_incumbent_score'],report['actual_score'],report['improved_from_metric_seed'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','relaxation','catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--incumbent',type=Path)
    p.add_argument('--seconds',type=float,default=40);a=p.parse_args();run(a.source,a.relaxation,a.catalog,a.output,a.seconds,a.incumbent)
