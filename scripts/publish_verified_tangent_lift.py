"""Independently admit a strict typed dyadic tangent-lift catalog gain."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_port_lift_certificate import verify
from compiler.two_bit_tangent_lift import BLOCK_BITS
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,binary_unit_decoder_ports,
    compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank)
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.promote_round244_1024 import shared_summary


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def controllers(point):
    found=[]
    for side in ('left','right'):
        try:binary_unit_decoder_ports(point,side)
        except ValueError:continue
        found.append(side)
    return tuple(found)


def independent_zeros(point, words):
    n,m=point['variables'],point['modulus']
    B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    c,l,p=_zero_auxiliary_terms(point['coefficients'],n)
    energy=c+B@np.asarray(l,dtype=np.int64)
    for (i,j),q in p.items():
        if q:energy+=q*B[:,i]*B[:,j]
    x,y=[(point[f'{side}_offset']+B@np.asarray(point[f'{side}_weights'],dtype=np.int64))%m
         for side in ('left','right')]
    actual=set(zip(map(int,x),map(int,y)))
    want={(a,pow(a,-1,m)) for a in range(1,m,2)}
    if np.any(energy) or actual!=want or len(words)!=len(want):
        raise ValueError('independent direct integer replay of every unit pair failed')


def run(source,receipt,*,publish=False):
    if receipt.exists():raise ValueError('publication receipt already exists')
    report=json.loads(source.read_bytes())
    if report['status']!='bounded_tangent_probe_complete' or report['best'] is None:
        raise ValueError('terminal positive tangent report required')
    point=report['best']['certificate'];m=point['modulus']
    cat=SHARED_CATALOG
    catalog_paths=(cat,cat.with_suffix('.txt'))
    before={p.suffix:sha(p) for p in catalog_paths}
    data=json.loads(cat.read_bytes())
    factor=1<<BLOCK_BITS.get(point['affine_port_lift']['format'],1)
    parents=[x for x in [*data['entries'],*data.get('coefficient_frontier_variants',[])]
             if x['modulus']==m//factor]
    anchor=point['affine_port_lift']['parent']
    if (inverse_leaf_fingerprint(anchor)!=report['parent_fingerprint']
            or not any(inverse_leaf_fingerprint(e)==report['parent_fingerprint'] for e in parents)):
        raise ValueError('live parent coefficient/radix/offset fingerprint changed')
    proof=verify(point)
    independent_zeros(point,proof['all_zero_words'])
    existing=[e for e in data['entries'] if e['modulus']==m]
    if len(existing)>1:raise ValueError('duplicate catalog modulus')
    baseline=existing[0] if existing else None
    if ((baseline and shared_leaf_rank(point)>=shared_leaf_rank(baseline))
            or point['auxiliary_bits'] or point['variables']>3*(m.bit_length()-1)
            or metrics(point)['maxQ']>64):
        raise ValueError('result does not pass strict practical catalog improvement')
    if baseline is not None and set(controllers(baseline))-set(controllers(point)):
        bv=data.setdefault('binary_controller_variants',[])
        if all(inverse_leaf_fingerprint(p)!=inverse_leaf_fingerprint(baseline) for p in bv):bv.append(baseline)
    preserve_coefficient = baseline is not None and metrics(baseline)['maxQ']<metrics(point)['maxQ']
    if preserve_coefficient:
        variants=data.setdefault('coefficient_frontier_variants',[])
        if all(inverse_leaf_fingerprint(p)!=inverse_leaf_fingerprint(baseline) for p in variants):
            variants.append(baseline)
    point.update(metrics=metrics(point),source_variables=point['variables'],
        source_campaign=source.as_posix(), source_campaign_sha256=sha(source),
        verification={k:v for k,v in proof.items() if k!='all_zero_words'})
    data['entries']=[e for e in data['entries'] if e['modulus']!=m]+[point]
    data['entries'].sort(key=lambda e:e['modulus'])
    protected={p.name:sha(p) for p in cat.parent.glob('qubo_mod*')
               if p.suffix in ('.json','.txt') and p not in catalog_paths}
    staged=receipt.parent/'staged_tangent_catalog.json'
    atomic_json(staged,data)
    atomic_text(staged.with_suffix('.txt'),shared_summary(data))
    loaded=compile_shared_inverse_leaf(m,path=staged)
    if inverse_leaf_fingerprint(loaded)!=inverse_leaf_fingerprint(point):
        raise ValueError('catalog API failed to replay the candidate proof')
    if preserve_coefficient:
        bound=metrics(baseline)['maxQ']
        option=compile_shared_inverse_leaf(m,path=staged,coefficient_cap=bound)
        if shared_leaf_rank(option)>shared_leaf_rank(baseline):
            raise ValueError('prior low-cap point is no longer available')
    if publish:
        backup=receipt.parent/'catalog_before_tangent_gain'
        backup.mkdir(exist_ok=False)
        for p in catalog_paths:
            if sha(p)!=before[p.suffix]:raise ValueError('catalog changed during verification')
            shutil.copyfile(p,backup/p.name)
        for p in catalog_paths:
            tmp=p.with_suffix(p.suffix+'.verified-tangent.tmp')
            shutil.copyfile(staged.with_suffix(p.suffix),tmp)
            tmp.replace(p)
        if protected!={name:sha(cat.with_name(name)) for name in protected}:
            raise ValueError('unrelated catalog changed')
    result=dict(status='verified_tangent_gain_published' if publish else 'verified_tangent_gain_staged',
        modulus=m,new_fingerprint=inverse_leaf_fingerprint(point),old_rank=shared_leaf_rank(baseline) if baseline else None,
        old_metrics=metrics(baseline) if baseline else None,new_rank=shared_leaf_rank(point),new_metrics=metrics(point),
        typed_basis_points=proof['independent_basis_points'],verified_inverse_pairs=proof['unit_pairs'],
        old_catalog_hashes=before,catalog_hashes={p.suffix:sha(p) for p in catalog_paths},
        preserved_prior_lower_coefficient_variant=preserve_coefficient,
        protected_catalog_hashes=protected,source_report_sha256=sha(source))
    atomic_json(receipt,result)
    print('TANGENT_CATALOG',result['status'],m,result['old_rank'],result['new_rank'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--receipt',type=Path,required=True)
    p.add_argument('--publish',action='store_true')
    a=p.parse_args()
    run(a.source,a.receipt,publish=a.publish)
