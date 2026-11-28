"""Recover saved LP-feasible prime charts using inequality-aware LLL geometry.

No radix enumeration and no Q2 search. The native full integer zero lattice
is independently reconstructed/compared with the saved basis. Rounding uses
a new metric on tight cube energies, then exact native cube verification.
Finite lattice-coordinate repair is optional; no catalog is mutated here.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.inequality_lattice_metric import reduce_metric,embedded_target,nearest_coordinates
from scripts.recover_dyadic_zero_lattice import full_smooth_kernel,verify_cached_basis
from scripts.polish_streaming_fixed_leaf import features,side_residues,thresholds,separate,score,atomic_json
from scripts.probe_streaming_lattice_recovery import integer_lattice_repair
from sat_qubo.modular_cache import load_modular_cache


def recovery_blends(reference_only):
    """An off-chart integer benchmark must never enter a rounding target."""
    return (0.,) if reference_only else (0.,.125,.25,.5,.75)


def run(profile_path,relaxation,recovery,catalog,output,weight=4,metric_rows=128,seconds=110,repair_seconds=20,seed=0,continue_after_hit=False,reference_only=False):
    if output.exists()or not 10<=seconds<=150 or not 0<=repair_seconds<=40:raise ValueError('fresh finite recovery required')
    start=time.monotonic();deadline=start+seconds
    profile=json.loads(profile_path.read_text());prior=json.loads(relaxation.read_text());saved=json.loads(recovery.read_text())
    p=profile['modulus'];L=profile['left_basis'];R=profile['right_basis'];n=len(L)+len(R)
    cache=load_modular_cache(catalog);entry=cache[p,1,False];old=tuple(entry[6]);cap=max(map(abs,old))-1
    if n>20 or entry[4]or entry[7]or list(entry[2])!=L or list(entry[3])!=R:raise ValueError('unchanged finite disjoint prime ports required')
    if prior['modulus']!=p or prior['selected_words']!=profile['selected_words']:raise ValueError('LP source chart differs')
    point=np.asarray(next(a['continuous_coefficients']for a in prior['attempts']if a.get('status')=='lp_feasible'),dtype=float)
    selected=profile['selected_words'];_,Z=features(selected,n);Z=Z.astype(np.int64)
    left=side_residues(L,p);right=side_residues(R,p)
    if set(map(int,left))!=set(range(p))or set(map(int,right))!=set(range(p)):
        raise ValueError('both radix interfaces must cover the full residue field')
    source=dict(modulus=p,left_basis=L,right_basis=R,mode='product',target=1,coefficients=old)
    bad,old_audit=separate(old,left,right,p,1,exact=True,deadline=deadline)
    if bad is None or bad or old_audit['status']!='verified':raise ValueError('current integer source failed fresh cube audit')
    source_on_chart=not np.any(Z@np.asarray(old))
    if not source_on_chart and not reference_only:raise ValueError('current source is off this chart: no blends allowed')
    bad,lp_audit=separate(point,left,right,p,1,deadline=deadline)
    if bad is None or bad or np.max(np.abs(Z@point))>1e-6:raise ValueError('retained numeric LP center failed fresh cube audit')
    _,proof=full_smooth_kernel(Z)
    B,volume=verify_cached_basis(saved['full_reduced_integer_basis'],Z,proof['native_free_columns'],proof['congruence']['triangular_lattice_index'])
    known=set(saved.get('known_constraint_words',()))|set(prior.get('known_constraint_words',()))|set(selected)
    known.update(map(int,np.linspace(0,(1<<n)-1,2048)))
    if len(known)>60000:raise ValueError('bounded saved-cut pool exceeded')
    words=sorted(known);_,F=features(words,n);F=F.astype(np.int64);h=thresholds(words,left,right,len(L),p,1).astype(np.int64)
    report=dict(format='cryptoqubo.inequality-metric-prime-recovery.v1',status='selecting_energy_metric',modulus=p,
        left_basis=L,right_basis=R,left_offset=0,right_offset=0,variables=n,auxiliary_bits=0,
        profile_sha256=hashlib.sha256(profile_path.read_bytes()).hexdigest(),LP_sha256=hashlib.sha256(relaxation.read_bytes()).hexdigest(),
        recovery_sha256=hashlib.sha256(recovery.read_bytes()).hexdigest(),catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        baseline_score=score(old),cap=cap,numeric_LP_radius=float(np.max(np.abs(point))),
        full_integer_kernel_proof=proof,cached_basis_exact_index=volume,source_integer_audit=old_audit,
        metric_weight=weight,requested_metric_rows=metric_rows,records=[],continue_after_hit=continue_after_hit,
        source_integer_is_reference_only=reference_only,source_integer_on_required_chart=bool(source_on_chart),
        trial_blends=recovery_blends(reference_only),rng_seed=seed,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-start;atomic_json(output,report)
    save()
    # Exact-selected-zero rows vanish on B and carry no rounding information.
    # Select low-slack, nonzero, distinct energy functionals on this lattice.
    order=np.argsort(F@point-h,kind='stable');chosen=[];signatures=set()
    for i in order:
        image=F[int(i)]@B.T
        if not np.any(image):continue
        key=tuple(map(int,image))
        if key in signatures:continue
        signatures.add(key);chosen.append(int(i))
        if len(chosen)>=metric_rows:break
    A=F[chosen]
    report.update(phase='inequality_metric_LLL',metric_words=[words[i]for i in chosen]);save()
    native,metric,reduction=reduce_metric(B,A,weight)
    if np.any(Z@native.T):raise ValueError('new metric basis left exact semantic kernel')
    Q,Rqr=np.linalg.qr(metric.T.astype(float),mode='reduced')
    report.update(status='metric_basis_prepared',reduction=reduction,native_basis=native.tolist(),
                  metric_basis=metric.tolist(),phase='nearest_plane_trials');save()
    rng=np.random.default_rng(seed);seen=set();best=None;best_quality=None;winner=None;attempted=0
    def retain(candidate,audit):
        report.update(status='integer_prime_metric_HIT_REQUIRES_independent_replay',coefficients=candidate,
                      integer_audit=audit,actual_score=score(candidate));save()
    cheap_order=np.argsort(F@point-h,kind='stable')[:2048];G=F[cheap_order];g=h[cheap_order]
    maxscale=min(1.5,(cap-1)/np.max(np.abs(point)))
    for blend in recovery_blends(reference_only):
        center=(1-blend)*point+blend*np.asarray(old,dtype=float)
        for scale in np.linspace(1,max(1,min(maxscale,(cap-1)/np.max(np.abs(center)))),9):
            target=embedded_target(scale*center,A,weight)
            for sample in range(8):
                if time.monotonic()>deadline-repair_seconds-4:break
                attempted+=1
                coordinates=nearest_coordinates(metric,target,(Q,Rqr),None if sample==0 else rng)
                candidate=tuple(map(int,coordinates@native))
                if candidate in seen:continue
                seen.add(candidate)
                maximum=max(map(abs,candidate));E=G@np.asarray(candidate,dtype=np.int64)
                violations=int(np.count_nonzero(E<g));quality=(max(0,maximum-cap),violations,int(np.maximum(g-E,0).sum()),maximum)
                if best_quality is None or quality<best_quality:best_quality=quality;best=candidate
                row=dict(blend=blend,scale=float(scale),sample=sample,maxQ=maximum,sampled_violations=violations)
                report['records'].append(row)
                if maximum>cap or violations:continue
                bad,audit=separate(candidate,left,right,p,1,exact=True,deadline=deadline)
                row.update(exact_audit=audit)
                if bad is None:break
                if bad:known.update(bad);continue
                if audit['status']!='verified'or audit['covered_semantics']!=p-1:raise ValueError('incomplete positive arithmetic coverage')
                winner=(candidate,audit);retain(candidate,audit)
                if not continue_after_hit:break
                cap=max(map(abs,candidate))-1;best=None;best_quality=None
            if(winner and not continue_after_hit)or time.monotonic()>deadline-repair_seconds-4:break
        if(winner and not continue_after_hit)or time.monotonic()>deadline-repair_seconds-4:break
    report.update(unique_candidates=len(seen),attempted_trials=attempted,best_sampled_quality=best_quality,best_sampled_candidate=best);save()
    if(winner is None or continue_after_hit)and best is not None and repair_seconds and time.monotonic()<deadline-5:
        report.update(phase='new_metric_lattice_coordinate_repair');save()
        def checkpoint(candidate,audit=None):
            report['pending_repair_candidate']=list(candidate)
            if audit is not None:report['pending_repair_audit']=audit
            save()
        repaired,status=integer_lattice_repair(source,left,right,native,best,known,cap=cap,radius=2,
            timeout=min(repair_seconds,deadline-time.monotonic()-2),threads=1,checkpoint=checkpoint)
        report['coordinate_repair_status']=status
        if repaired is not None:
            bad,audit=separate(repaired,left,right,p,1,exact=True,deadline=deadline)
            if bad is not None and not bad and audit['status']=='verified':winner=(repaired,audit)
    if winner:
        candidate,audit=winner
        if np.any(Z@np.asarray(candidate))or max(map(abs,candidate))>report['cap']or audit['covered_semantics']!=p-1:raise ValueError('positive final guard failed')
        retain(candidate,audit)
    else:report['status']='bounded_metric_rounding_no_verified_point_NOT_infeasibility'
    report.update(phase='finished',known_constraint_words=sorted(known));save()
    print(p,weight,report['status'],report.get('actual_score'),len(seen),report['seconds'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in('profile','relaxation','recovery','catalog','output'):parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--weight',type=int,default=4);parser.add_argument('--metric-rows',type=int,default=128)
    parser.add_argument('--seconds',type=float,default=110);parser.add_argument('--repair-seconds',type=float,default=20)
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--continue-after-hit',action='store_true')
    parser.add_argument('--reference-only',action='store_true',help='old integer point is only a globally checked benchmark; all targets have zero incumbent blend')
    a=parser.parse_args()
    run(a.profile,a.relaxation,a.recovery,a.catalog,a.output,a.weight,a.metric_rows,a.seconds,a.repair_seconds,a.seed,a.continue_after_hit,a.reference_only)
