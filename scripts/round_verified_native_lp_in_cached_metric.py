"""Recover native integers from the new exact LP using an existing full metric.

The old reduced basis is verified to differ unimodularly from the certified
full integer kernel. No LLL or license-dependent solver is run here. Points
and all rejecting witnesses are saved;none is a global certificate.
"""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.inequality_lattice_metric import embed,embedded_target,nearest_coordinates
from scripts.recover_dyadic_zero_lattice import exact_determinant
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.synthesize_native_zero_basis import nearby_words,near_energies,hamming_counterexample
from scripts.profile_conditional_parent_ratio import evaluate


def replay_cached_metric(full, inverse_numerator, denominator, free, native, metric, A, weight):
    B,U,C,M=(np.asarray(x,dtype=np.int64)for x in(full,inverse_numerator,native,metric))
    if B.ndim!=2 or C.shape!=B.shape or len(B)>512 or B.shape[1]>1024 or U.shape!=(len(B),len(B)) or denominator<1:
        raise ValueError('bounded full-basis inverse certificate required')
    if any(np.max(np.abs(x),initial=0)>10**7 for x in(B,U,C)):
        raise ValueError('integer replay height guard exceeded')
    if any(int(np.max(np.abs(x),initial=0))*int(np.max(np.abs(y),initial=0))*len(B)>1<<62 for x,y in((C[:,free],U),(B,U))):
        raise ValueError('exact matrix product envelope exceeded')
    coordinates=C[:,free]@U
    if np.any(coordinates%denominator):
        raise ValueError('cached native rows are not in the certified full lattice')
    coordinates//=denominator
    if np.max(np.abs(coordinates),initial=0)>10**7 or not np.array_equal(coordinates@B,C):
        raise ValueError('cached native basis transformation failed')
    determinant=exact_determinant(coordinates.tolist())
    if abs(determinant)!=1 or not np.array_equal(embed(C,np.asarray(A,dtype=np.int64),weight),M):
        raise ValueError('cached metric restricts the integer lattice or changed its geometry')
    return dict(exact_cached_basis_full_lattice_replay=True,coordinate_transformation_determinant=determinant,
                cached_metric_embedding_exact=True,LLL_repeated=False)


def run(kernel,saturation,saturation_audit,cached,witness,witness_audit,output,cap=64,seconds=120,seed=0,samples=64):
    began=time.monotonic();deadline=began+seconds
    if output.exists() or cap not in(64,128) or not 20<=seconds<=180 or not 1<=samples<=128:
        raise ValueError('fresh finite bounded cached-metric attempt required')
    paths=dict(kernel=kernel,saturation=saturation,saturation_audit=saturation_audit,cached=cached,witness=witness,witness_audit=witness_audit)
    hashes={key:hashlib.sha256(path.read_bytes()).hexdigest()for key,path in paths.items()}
    k,s,a,c,w,wa=(json.loads(paths[key].read_text())for key in paths)
    if (s['kernel_sha256']!=hashes['kernel'] or a['source_saturation_sha256']!=hashes['saturation']
            or a['status']!='native_full_integer_lattice_saturation_independently_proved'
            or c['kernel_sha256']!=hashes['kernel'] or c['saturation_sha256']!=hashes['saturation']
            or w['kernel_sha256']!=hashes['kernel'] or wa['source_sha256']!=hashes['witness']
            or wa['status']!='rational_native_neighborhood_independently_verified_by_literal_monomials'):
        raise ValueError('full-lattice or new rational-witness source binding changed')
    n=40;zeros=k['complete_good_zero_words'];known=set(w['retained_invalid_words']);zero_set=set(zeros)
    if k['core_variables']!=n or w['complete_good_zero_words']!=zeros or not set(c['invalid_words'])<=known:
        raise ValueError('cached metric and new point do not share the retained graph')
    C=np.asarray(c['native_basis'],dtype=np.int64);M=np.asarray(c['metric_basis'],dtype=np.int64)
    if C.shape!=(475,821) or len(zeros)!=2048 or len(c['metric_words'])!=128:
        raise ValueError('reviewed native475 cached metric required')
    _,Z=features(zeros,n);Z=Z.astype(np.int64)
    _,A=features(c['metric_words'],n);A=A.astype(np.int64)
    if np.any(Z@C.T):
        raise ValueError('cached basis changes required zeros')
    free=[j for j in range(821)if j not in s['pivot_columns']]
    proof=replay_cached_metric(s['full_integer_basis'],a['integer_generator_containment_coordinates'],s['RREF_denominator'],free,C,M,A,c['metric_weight'])
    numerator=np.asarray(w['numerator_coefficients'],dtype=np.int64);denominator=w['denominator']
    if np.any(Z@numerator):
        raise ValueError('exact target changed zeros')
    point=numerator/denominator
    words=sorted(known);_,F=features(words,n);F=F.astype(np.int64)
    if np.any(F@numerator<denominator):
        raise ValueError('exact target lost retained inequalities')
    W,invalid=nearby_words(zeros,n)
    if np.any(near_energies(numerator,n,zeros)[invalid]<denominator):
        raise ValueError('exact target lost the complete radius-two neighborhood')
    result=dict(format='cryptoqubo.cached-full-metric-new-LP-rounding.v1',status='cached_metric_rounding_running',
                source_sha256=hashes,source_query=k['source_query'],core_variables=n,cap=cap,
                complete_good_zero_words=zeros,inherited_invalid_words=words,invalid_words=words,
                full_integer_basis_reuse_proof=proof,records=[],best_quality=None,best_candidate=None,
                full_global_positivity_NOT_proved=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():
        result.update(seconds=time.monotonic()-began,invalid_words=sorted(known));atomic_json(output,result)
    save()
    decomposition=np.linalg.qr(M.T.astype(float),mode='reduced')
    cheap=np.argsort(F@point,kind='stable')[:512];G=F[cheap]
    rng=np.random.default_rng(seed);seen=set()
    scales=(3,3.5,4,2,2.5,1.5,1,5,6,7,8,9)
    if cap==128:
        scales=(6,7,8,5,4,3,3.5,2,1.5,1,9)
    for scale in scales:
        if scale*np.max(np.abs(point))>cap:
            continue
        target=embedded_target(scale*point,A,c['metric_weight'])
        for sample in range(samples):
            if time.monotonic()>deadline-4:
                break
            coordinates=nearest_coordinates(M,target,decomposition,None if sample==0 else rng)
            q=coordinates@C;candidate=tuple(map(int,q))
            if candidate in seen:
                continue
            seen.add(candidate)
            norm=max(map(abs,candidate));E=G@q
            quality=(max(0,norm-cap),int(np.count_nonzero(E<1)),int(np.maximum(1-E,0).sum()),norm)
            row=dict(scale=scale,sample=sample,maxQ=norm,cheap_violations=quality[1])
            result['records'].append(row)
            if result['best_quality'] is None or quality<tuple(result['best_quality']):
                result.update(best_quality=list(quality),best_candidate=dict(coefficients=list(candidate),basis_coordinates=coordinates.tolist(),maxQ=norm,NOT_a_leaf=True))
                save()
            if norm>cap or quality[1]:
                continue
            retained=F@q
            if np.any(retained<1):
                bad=np.flatnonzero(retained<1)[:8]
                row.update(coefficients=list(candidate),retained_witnesses=[dict(word=words[i],energy=int(retained[i]))for i in bad])
                save();continue
            fresh=sorted(known-set(words))
            if fresh:
                _,extra=features(fresh,n);energies=extra.astype(np.int64)@q
                if np.any(energies<1):
                    bad=np.flatnonzero(energies<1)[:8]
                    row.update(coefficients=list(candidate),newly_retained_witnesses=[dict(word=fresh[i],energy=int(energies[i]))for i in bad])
                    save();continue
            if np.any(Z@q):
                raise ValueError('integer point left original zero equations')
            near=near_energies(candidate,n,zeros);bad=np.flatnonzero(invalid&(near<1))
            row.update(coefficients=list(candidate),basis_coordinates=coordinates.tolist(),radius_two_violations=len(bad))
            if len(bad):
                row['radius_two_witnesses']=[dict(word=int(W.flat[int(i)]),energy=int(near.flat[int(i)]))for i in bad[:32]]
                known.update(v['word']for v in row['radius_two_witnesses']);save();continue
            word,complete,checks=hamming_counterexample(candidate,n,zeros,3,min(3,max(.01,deadline-time.monotonic()-1)))
            row.update(radius_three_complete=complete,radius_three_checks=checks)
            if word is not None:
                row['radius_three_witness']=dict(word=word,energy=evaluate(candidate,word,n));known.add(word);save();continue
            result.update(status='integer_cached_metric_point_REQUIRES_exact_global_proof',coefficients=list(candidate),maxQ=norm)
            save();print(result['status'],norm,len(seen),result['seconds'],flush=True);return
        if time.monotonic()>deadline-4:
            break
    result.update(status='cached_metric_new_LP_rounding_unresolved_NOT_infeasibility',unique_candidates=len(seen))
    save();print(result['status'],result['best_quality'],len(seen),result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('kernel','saturation','saturation-audit','cached','witness','witness-audit','output'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--cap',type=int,default=64);p.add_argument('--seconds',type=float,default=120)
    p.add_argument('--seed',type=int,default=0);p.add_argument('--samples',type=int,default=64)
    v=p.parse_args();run(v.kernel,v.saturation,v.saturation_audit,v.cached,v.witness,v.witness_audit,v.output,v.cap,v.seconds,v.seed,v.samples)
