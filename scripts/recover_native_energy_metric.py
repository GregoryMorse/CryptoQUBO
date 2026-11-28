"""Inequality-aware rounding of a saved smaller native dyadic zero graph.

All inherited invalid words are replayed. The original stored basis spans
the full rational zero space but is unsaturated;an independently certified
full integer replacement may be supplied. Radius2/3 success is NOT global
nonnegativity. Every candidate and exact counterexample is checkpointed.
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
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.synthesize_native_zero_basis import nearby_words,near_energies,hamming_counterexample
from scripts.profile_conditional_parent_ratio import evaluate


def run(kernel,checkpoint,output,weight=4,metric_rows=64,seconds=140,cap=128,seed=0,saturation=None,saturation_audit=None,resume_invalid=None):
    started=time.monotonic();deadline=started+seconds
    if output.exists()or not 20<=seconds<=180 or not 1<=cap<=256:raise ValueError('fresh finite native-metric attempt required')
    raw=kernel.read_bytes();k=json.loads(raw);prior=json.loads(checkpoint.read_text())
    if prior['kernel_sha256']!=hashlib.sha256(raw).hexdigest()or not k['basis_proof']['full_rational_quadratic_zero_space_proved']:
        raise ValueError('source-bound complete rational zero space required')
    for name in('source_problem_sha256','carry_sha256','source_query','core_variables','complete_good_zero_words','complete_conditional_wrong_words'):
        if prior[name]!=k[name]:raise ValueError('saved semantic chart changed')
    n=k['core_variables'];B=np.asarray(k['basis'],dtype=np.int64);zeros=k['complete_good_zero_words'];wrong=k['complete_conditional_wrong_words'];complete_integer=False
    if bool(saturation)!=bool(saturation_audit):raise ValueError('both full-basis producer and independent audit required')
    if saturation:
        sat=json.loads(saturation.read_text());audit=json.loads(saturation_audit.read_text())
        if(sat['kernel_sha256']!=hashlib.sha256(raw).hexdigest()
           or audit['source_saturation_sha256']!=hashlib.sha256(saturation.read_bytes()).hexdigest()
           or audit['status']!='native_full_integer_lattice_saturation_independently_proved'):
            raise ValueError('full integer basis is not bound to an independent saturation proof')
        B=np.asarray(sat['full_integer_basis'],dtype=np.int64);complete_integer=True
    if(n!=40 or B.shape!=(475,821)or len(zeros)!=2048 or len(wrong)!=2048):raise ValueError('explicit reviewed native475/821 frontier only')
    known=set(prior['invalid_words']);zero_set=set(zeros)
    if resume_invalid:
        extra=json.loads(resume_invalid.read_text())
        if(extra['kernel_sha256']!=hashlib.sha256(raw).hexdigest()or extra['source_query']!=k['source_query']
           or not known<=set(extra['invalid_words'])):raise ValueError('new counterexample checkpoint changed the graph or lost old words')
        known.update(extra['invalid_words'])
    if not set(k['initial_invalid_words'])<=known or not set(wrong)<=known or known&zero_set:raise ValueError('lost or malformed inherited witnesses')
    if any(type(w)is not int or not 0<=w<1<<n for w in known):raise ValueError('invalid native word in retained checkpoint')
    _,Z=features(zeros,n)
    if np.any(Z.astype(np.int64)@B.T):raise ValueError('basis changes a required zero')
    point=np.asarray(prior['last_numeric_coefficients'],dtype=float)
    if point.shape!=(821,)or np.max(np.abs(Z@point))>1e-6:raise ValueError('saved LP point lost required zeros')
    words=sorted(known);_,F=features(words,n);F=F.astype(np.int64);values=F@point
    if np.min(values)<1-1e-7 and not resume_invalid:raise ValueError('saved numeric point is not feasible on all retained constraints')
    report=dict(format='cryptoqubo.native-inequality-metric-rounding.v1',status='preparing_native_energy_metric',
        kernel_sha256=hashlib.sha256(raw).hexdigest(),checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
        source_problem_sha256=k['source_problem_sha256'],carry_sha256=k['carry_sha256'],source_query=k['source_query'],
        core_variables=n,complete_good_zero_words=zeros,complete_conditional_wrong_words=wrong,
        inherited_invalid_words=words,invalid_words=words,cap=cap,metric_weight=weight,requested_metric_rows=metric_rows,
        saved_numeric_norm=float(np.max(np.abs(point))),saved_numeric_minimum_cut_energy=float(np.min(values)),
        basis_integer_saturation_NOT_claimed=not complete_integer,search_only_stored_integral_sublattice=not complete_integer,
        full_integer_basis_independently_certified=complete_integer,
        full_global_positivity_NOT_proved=True,records=[],public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;report['invalid_words']=sorted(known);atomic_json(output,report)
    if saturation:report.update(saturation_sha256=hashlib.sha256(saturation.read_bytes()).hexdigest(),saturation_audit_sha256=hashlib.sha256(saturation_audit.read_bytes()).hexdigest())
    if resume_invalid:report['counterexample_resume_sha256']=hashlib.sha256(resume_invalid.read_bytes()).hexdigest()
    save()
    if np.min(values)<1-1e-7:
        import gurobipy as gp
        report.update(status='refreshing_real_point_on_all_new_counterexamples');save()
        with gp.Env(empty=True)as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('native_full_integer_basis_real_cut_refresh',env=env)as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1.4
                model.Params.Method=1;model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=min(35,max(.1,deadline-time.monotonic()-10))
                z=model.addMVar(len(B),lb=-gp.GRB.INFINITY);t=model.addVar(lb=0)
                native_q=B.T.astype(float)@z;model.addConstr(native_q<=t);model.addConstr(native_q>=-t)
                model.addMConstr((F@B.T).astype(float),z,gp.GRB.GREATER_EQUAL,np.ones(len(F)));model.setObjective(t)
                model.optimize();report['refreshed_LP_status']=int(model.Status)
                if not model.SolCount:
                    report.update(status='native_refreshed_LP_unresolved_NOT_infeasibility');save();return
                point=np.asarray(z.X,dtype=float)@B;values=F@point
                if np.min(values)<1-1e-6 or np.max(np.abs(Z@point))>1e-6:raise ValueError('refreshed numeric native point failed explicit finite audit')
                report.update(refreshed_numeric_coefficients=point.tolist(),refreshed_numeric_radius=float(np.max(np.abs(point))),
                              refreshed_numeric_minimum_cut_energy=float(np.min(values)))
                save()
    order=np.argsort(values,kind='stable');chosen=[];seen_rows=set()
    for index in order:
        row=F[index]@B.T;key=tuple(map(int,row))
        if not any(key)or key in seen_rows:continue
        seen_rows.add(key);chosen.append(int(index))
        if len(chosen)>=metric_rows:break
    A=F[chosen];report.update(phase='native_metric_LLL',metric_words=[words[i]for i in chosen]);save()
    native,metric,proof=reduce_metric(B,A,weight)
    if np.any(Z.astype(np.int64)@native.T):raise ValueError('metric transform left native zero graph')
    decomposition=np.linalg.qr(metric.T.astype(float),mode='reduced')
    report.update(status='native_metric_prepared',native_basis=native.tolist(),metric_basis=metric.tolist(),
                  basis_metric_replay=proof,phase='rounding');save()
    W,invalid=nearby_words(zeros,n);rng=np.random.default_rng(seed);seen=set();best_quality=None;best=None
    cheap_order=np.argsort(values,kind='stable')[:2048];G=F[cheap_order];global_candidates=[]
    for scale in(1,1.1,1.25,1.5,2,3,4,6,8):
        if scale*np.max(np.abs(point))>cap:continue
        target=embedded_target(scale*point,A,weight)
        for sample in range(24):
            if time.monotonic()>deadline-4:break
            z=nearest_coordinates(metric,target,decomposition,None if sample==0 else rng)
            candidate=tuple(map(int,z@native))
            if candidate in seen:continue
            seen.add(candidate);maximum=max(map(abs,candidate));energies=G@np.asarray(candidate,dtype=np.int64)
            violations=int(np.count_nonzero(energies<1));quality=(max(0,maximum-cap),violations,int(np.maximum(1-energies,0).sum()),maximum)
            if best_quality is None or quality<best_quality:best_quality=quality;best=candidate
            row=dict(scale=scale,sample=sample,maxQ=maximum,cheap_violations=violations);report['records'].append(row)
            if maximum>cap or violations:continue
            E=F@np.asarray(candidate,dtype=np.int64)
            if np.any(E<1):row['retained_cut_violations']=int(np.count_nonzero(E<1));continue
            fresh_words=sorted(known-set(words))
            if fresh_words:
                _,fresh_features=features(fresh_words,n)
                extra=fresh_features.astype(np.int64)@np.asarray(candidate,dtype=np.int64)
                if np.any(extra<1):row['newly_retained_cut_violations']=int(np.count_nonzero(extra<1));continue
            report['pending_integer_candidate']=dict(coefficients=candidate,basis_coordinates=z.tolist(),maxQ=maximum,
                status='all_retained_cuts_passed_REQUIRES_neighborhood_and_global_audit');save()
            near=near_energies(candidate,n,zeros);bad=np.flatnonzero(invalid&(near<1))
            row['radius_two_violations']=len(bad)
            if len(bad):
                for index in bad[:64]:
                    word=int(W.flat[int(index)]);energy=int(near.flat[int(index)])
                    if word in zero_set or evaluate(candidate,word,n)!=energy or energy>0:raise ValueError('new radius2 cut failed scalar replay')
                    known.add(word)
                row['first_radius_two_counterexample']=dict(word=int(W.flat[int(bad[0])]),energy=int(near.flat[int(bad[0])]))
                save();continue
            word,complete,checks=hamming_counterexample(candidate,n,zeros,radius=3,seconds=min(5,max(.01,deadline-time.monotonic()-1)))
            row.update(radius_three_complete=complete,radius_three_assignments=checks)
            if word is not None:
                energy=evaluate(candidate,word,n);known.add(word)
                row['radius_three_counterexample']=dict(word=word,energy=energy,candidate_coefficients=candidate)
                save();continue
            global_candidates.append(dict(coefficients=candidate,basis_coordinates=z.tolist(),maxQ=maximum,
                radius_three_complete=complete,still_REQUIRES_global_positivity_proof=True))
            report.update(status='integer_native_metric_point_REQUIRES_global_gap_proof',global_proof_candidates=global_candidates)
            save()
            # Preserve the first clean small integer point for the exact
            # global checker rather than spending this run's proof reserve.
            break
        if global_candidates or time.monotonic()>deadline-4:break
    report.update(unique_candidates=len(seen),best_sampled_quality=best_quality,best_sampled_candidate=best,phase='finished')
    if not global_candidates:report['status']='bounded_native_metric_rounding_no_certified_leaf_NOT_infeasibility'
    save();print(weight,metric_rows,report['status'],best_quality,len(seen),report['seconds'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in('kernel','checkpoint','output'):parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--weight',type=int,default=4);parser.add_argument('--metric-rows',type=int,default=64)
    parser.add_argument('--seconds',type=float,default=140);parser.add_argument('--cap',type=int,default=128)
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--saturation',type=Path);parser.add_argument('--saturation-audit',type=Path)
    parser.add_argument('--resume-invalid',type=Path);a=parser.parse_args()
    run(a.kernel,a.checkpoint,a.output,a.weight,a.metric_rows,a.seconds,a.cap,a.seed,a.saturation,a.saturation_audit,a.resume_invalid)
