"""Independent integer-order replay and guarded publication of a pivot gain."""
from copy import deepcopy
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import math
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.promote_streaming_leaf import verified_streaming_entry
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache
from sat_qubo.shared_inverse_leaf import metrics


def reverse_integer_audit(record):
    """Direct integer monomials/decoders, reversed word order, no features()."""
    L=tuple(record['left_basis']);R=tuple(record['right_basis']);n=len(L)+len(R);q=tuple(record['coefficients'])
    m=record['modulus'];target=record['target']
    if (n>20 or len(q)!=n*(n+1)//2+1 or any(type(v) is not int for v in q)
            or sum(map(abs,q))>=2**50 or record.get('auxiliary_bits',0)
            or record.get('left_offset',0) or record.get('right_offset',0)):
        raise ValueError('safe exact disjoint zero-offset polynomial required')
    linear=tuple(enumerate(q[:n]));pairs=tuple((i,j,v) for (i,j),v in zip(combinations(range(n),2),q[n:-1]) if v)
    zeros=[];covered=set();emin=None;invalid_min=None
    for start in range(0,1<<n,8192):
        words=np.arange(start,min(start+8192,1<<n),dtype=np.int64)
        bits=tuple((words>>(n-1-i))&1 for i in range(n))
        energy=np.full(len(words),q[-1],dtype=np.int64)
        for i,v in reversed(linear):
            if v:energy+=v*bits[i]
        for i,j,v in reversed(pairs):energy+=v*(bits[i]&bits[j])
        a=sum(v*bits[i] for i,v in enumerate(L))%m
        b=sum(v*bits[len(L)+i] for i,v in enumerate(R))%m
        valid=(a*b)%m==target
        if np.any(energy<0) or np.any(energy[~valid]<1):raise ValueError('independent reverse-order energy/gap audit failed')
        emin=int(energy.min()) if emin is None else min(emin,int(energy.min()))
        if np.any(~valid):invalid_min=int(energy[~valid].min()) if invalid_min is None else min(invalid_min,int(energy[~valid].min()))
        for j in np.flatnonzero(energy==0):
            original=sum(int(bits[i][j])<<i for i in range(n));zeros.append(original);covered.add((int(a[j]),int(b[j])))
    expected={(a,b) for a in range(m) for b in range(m) if a*b%m==target}
    if covered!=expected:raise ValueError('independent reverse-order audit misses semantic pairs')
    return dict(status='verified',assignments=1<<n,integer_arithmetic=True,independent_decoder_and_monomial_order=True,
        minimum_energy=emin,minimum_invalid_energy=invalid_min,covered_semantics=len(covered),all_zero_words=sorted(zeros))


def replay(source,cache):
    data=json.loads(source.read_text())
    if data['format'] in ('cryptoqubo.transversal-expanded-integer-box.v1','cryptoqubo.modular-transversal-pivots.v1') and data['status']=='verified_improvement':
        certificate=data
    elif data['format']=='cryptoqubo.chart-exchange-probe.v1' and data['status']=='sat':
        certificates=data.get('certificates',())
        if len(certificates)!=1 or certificates[0].get('status')!='sat':raise ValueError('one explicit integer lattice certificate required')
        certificate=certificates[0]
    else:raise ValueError('explicit verified transversal integer-recovery result required')
    record={k:certificate[k] for k in ('modulus','target','left_basis','right_basis','coefficients','auxiliary_bits')}
    if certificate.get('mode',data.get('mode','product'))!='product':raise ValueError('this independent audit supports fixed products only')
    for name in ('left_offset','right_offset'):
        if name in certificate and name in data and certificate[name]!=data[name]:raise ValueError('conflicting affine offsets in recovery envelope')
        record[name]=certificate.get(name,data.get(name,0))
    record.update(status='sat',mode='product')
    n=len(record['left_basis'])+len(record['right_basis'])
    if certificate.get('variables',data.get('variables',n))!=n:raise ValueError('reported variable count differs from actual ports')
    key,entry,audit=verified_streaming_entry(record)
    other=reverse_integer_audit(record)
    if sorted(audit['all_zero_words'])!=other['all_zero_words']:raise ValueError('independent zero sets disagree')
    entries=load_modular_cache(cache);before=cache_entry_score(entries[key]);after=cache_entry_score(entry)
    if not after<before:raise ValueError('candidate is not a strict catalog quality gain')
    mm=metrics(dict(variables=n,coefficients=tuple(record['coefficients']),
        left_weights=(*record['left_basis'],*([0]*len(record['right_basis']))),
        right_weights=(*([0]*len(record['left_basis'])),*record['right_basis'])))
    return dict(format='cryptoqubo.transversal-gain-independent-proof.v1',source=source.as_posix(),
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),original_cache_sha256=hashlib.sha256(cache.read_bytes()).hexdigest(),
        key=key,legacy_entry=entry,before_score=before,after_score=after,metrics=mm,
        standard_integer_audit=audit,reversed_integer_audit=other,public_catalog_mutated=False,
        uniform_compiler_or_global_optimality_NOT_claimed=True)


def publish(source,proof_path,output,archive):
    native=json.loads(proof_path.read_text());proof=replay(source,DEFAULT_MODULAR_CACHE)
    if json.loads(json.dumps(proof))!=native:raise ValueError('fresh local and native independent proofs differ')
    original=load_modular_cache();entries=deepcopy(original);key=tuple(proof['key']);entries[key]=tuple(proof['legacy_entry'])
    reject_inefficient_entries(entries)
    if any(entries[k]!=v for k,v in original.items() if k!=key):raise ValueError('unrelated catalog entry changed')
    immutable={name:hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest() for name in
        ('qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')}
    archive.mkdir(parents=True,exist_ok=True)
    for path in (DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt')):
        target=archive/path.name
        if target.exists() and target.read_bytes()!=path.read_bytes():raise ValueError('archive would overwrite a different catalog snapshot')
        target.write_bytes(path.read_bytes())
    save_modular_cache(DEFAULT_MODULAR_CACHE,entries)
    from scripts.stage_strict_catalog_repair import refresh_strict_inventory
    refresh_strict_inventory()
    fresh=load_modular_cache()
    if fresh!=entries or len(fresh)!=len(original):raise ValueError('catalog serialization changed the candidate or another entry')
    if any(hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest()!=digest for name,digest in immutable.items()):
        raise ValueError('strict or shared runtime catalog mutated unexpectedly')
    summary=DEFAULT_MODULAR_CACHE.with_suffix('.txt').read_text()
    line=next((line for line in summary.splitlines() if line.startswith(f'n={key[0]} k={key[1]} ')),None)
    if line is None or f"max|Q|={proof['metrics']['maxQ']}" not in line:raise ValueError('derived TXT not refreshed')
    result=dict(format='cryptoqubo.transversal-gain-promotion.v1',key=key,before_score=proof['before_score'],after_score=proof['after_score'],
        before_sha256=proof['original_cache_sha256'],after_sha256=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest(),
        proof=proof_path.as_posix(),source=source.as_posix(),public_catalog_mutated=True,all_unrelated_entries_preserved=True,
        strict_maxQ2_and_shared_runtime_unchanged=True,derived_TXT_regenerated=True,metrics=proof['metrics'])
    result['strict_inventory_TXT_refreshed_without_changing_strict_formulas']=True
    atomic_json(output,result);print(dict(before=proof['before_score'],after=proof['after_score'],promoted=True),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--cache',type=Path,default=DEFAULT_MODULAR_CACHE)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--publish-proof',type=Path);p.add_argument('--archive',type=Path)
    a=p.parse_args()
    if a.publish_proof:
        if not a.archive:p.error('publication requires an explicit archive directory')
        publish(a.source,a.publish_proof,a.output,a.archive)
    else:
        result=replay(a.source,a.cache);atomic_json(a.output,result);print(dict(key=result['key'],score=result['after_score'],metrics=result['metrics']),flush=True)
