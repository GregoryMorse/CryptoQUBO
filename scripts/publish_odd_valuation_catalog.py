"""Stage and independently replay compact odd prime-power route recipes."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from sat_qubo.dyadic_routed_valuation import (compile_routed_valuation_leaf, high_digit_weights,
                                             prime_power_width, valuation_route)
from sat_qubo.dyadic_valuation_leaf import metrics, verify_all_valuation_witnesses, verify_valuation_components, witness
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE
from sat_qubo.prime_power_valuation_catalog import (FORMAT, ODD_PRIMES, ODD_VALUATION_CATALOG,
                                                    compile_catalog_odd_valuation_leaf)
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint
from scripts.generate_dyadic_valuation_catalog import full_cube_audit
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json

MAX_MODULUS=4096


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def epochs():return dict(shared_parent_catalog_sha256=sha(SHARED_CATALOG),legacy_catalog_sha256=sha(DEFAULT_MODULAR_CACHE))


def rank(stats):
    return (stats['variables'],stats['maxQ'],-stats['shared_ports'],stats['quadratic_terms'],stats['coefficient_L1'])


def profiled(leaf):
    return dict(metrics(leaf), shared_ports=sum(a!=0 and b!=0 for a,b in zip(leaf['left_weights'],leaf['right_weights'])),
                coefficient_L1=sum(map(abs,leaf['linear']))+sum(abs(v) for _,_,v in leaf['quadratic']))


def legacy_baselines():
    source=json.loads(DEFAULT_MODULAR_CACHE.read_bytes())['entries'];old={}
    for r in source:
        if r['relation']!='fixed_product' or not r['target']:continue
        n=r['left_bits']+r['right_bits']+len(r['auxiliary_one_sets']);q=r['coefficients'][:-1]
        old[r['modulus'],r['target']]=dict(kind='legacy_fixed_modular',variables=n,maxQ=max(map(abs,q),default=0),
            shared_ports=0,quadratic_terms=sum(v!=0 for v in q[n:]),coefficient_L1=sum(map(abs,q)))
    return old


def baseline(m,k,prime,exponent,t,old):
    available=[] if (m,k) not in old else [old[m,k]]
    if t==exponent-1:
        # Established dense top-class constructor, including UNCACHED widths.
        # It uses two one-hot banks of p-1 nonzero symbols at each place.
        w=prime-1;r=exponent
        penalized=r*w*(w-1)+w*w*r*(r-1)//2; compatible=r*w
        available.append(dict(kind='direct_dense_top_valuation',variables=2*w*r,maxQ=2,shared_ports=0,
            quadratic_terms=penalized+compatible,coefficient_L1=2*penalized+compatible))
    return min(available,key=rank) if available else None


def summary(data):
    lines=['# Verified overlapping-port recipes for odd prime-power nonunit products.',
           '# Unit multiples retarget the right decoder. No expanded QUBOs are cached.',
           '# maxQ excludes constant; 4maxh/4maxJ use exact quarter-units. No unit compiler claim.']
    for r in data['entries']:
        s=r['metrics']
        lines.append(f"n={r['modulus']} k={r['target']} p={r['prime']} shared_vars={s['variables']} aux=0 "
                     f"maxQ={s['maxQ']} edges={s['quadratic_terms']} degree={s['max_degree']} "
                     f"4maxh={s['max_abs_h_times4']} 4maxJ={s['max_abs_J_times4']} "
                     f"parent={r['prime']}^{r['residual_width']} pairs={r['semantic_pairs']} "
                     f"proof=components+{'full_cube' if 'cube_audit' in r else 'all_witnesses'}")
    return '\n'.join(lines)+'\n'


def candidate(parent,prime,q,t,m,k,route,cap,*,bounded=False):
    try:
        return compile_routed_valuation_leaf(parent,t,prime=prime,route=route,
                          preserve_maxq2=cap,bounded_fanout=bounded),cap
    except ValueError as error:
        if not cap or 'invisible coordinate' not in str(error):raise
        # A phase may erase an affine port; never promote it as aux-free.
        return compile_routed_valuation_leaf(parent,t,prime=prime,route=route,bounded_fanout=bounded),False


def stage(staged):
    if staged.exists() or staged.with_suffix('.txt').exists():raise ValueError('fresh odd staging files required')
    binding=epochs();old=legacy_baselines();shared=json.loads(SHARED_CATALOG.read_bytes());profiles={}
    for parent in (*shared['entries'],*shared.get('coefficient_frontier_variants',())):
        if parent['modulus']%2==0:continue
        prime=next((p for p in ODD_PRIMES if parent['modulus']%p==0),None)
        try:q=prime_power_width(parent['modulus'],prime)
        except ValueError:continue
        for t in range(1,16):
            k=prime**t;m=parent['modulus']*k
            if m>MAX_MODULUS:break
            old_choice=baseline(m,k,prime,q+t,t,old)
            n=parent['variables'];route,changes=valuation_route(parent,t,prime=prime)
            width=n+(1+2*len(high_digit_weights(prime)))*t+changes
            if 2*width>7*(m-1).bit_length() or (old_choice and width>old_choice['variables']):continue
            parent_cap=max(map(abs,parent['coefficients'][:-1]),default=0)
            if parent_cap>64:continue
            cap=parent_cap<=2 and (t==1 or max(map(abs,parent['coefficients'][:n]),default=0)<=1)
            leaf,used_cap=candidate(parent,prime,q,t,m,k,route,cap)
            a=profiled(leaf)
            if old_choice and rank(a)>=rank(old_choice):continue
            if (m,k) in profiles and rank(a)>=rank(profiles[m,k][0]['metrics']):continue
            recipe=dict(modulus=m,target=k,prime=prime,residual_width=q,valuation=t,
                        affine_branch_route=[list(p) for p in route],preserve_maxq2=used_cap,
                        parent_leaf_sha256=inverse_leaf_fingerprint(parent),comparison=old_choice,metrics=a)
            profiles[m,k]=(recipe,parent,leaf,changes)
    entries=[]
    for (m,k),(r,parent,leaf,changes) in sorted(profiles.items()):
        t=r['valuation'];proof=verify_valuation_components(leaf)
        pairs=verify_all_valuation_witnesses(leaf)
        if (pairs,changes)!=(proof['valid_semantic_pairs'],proof['local_product_cells']):
            raise ValueError('routing count or semantic completeness mismatch')
        r.update(component_proof=proof,semantic_pairs=pairs)
        if leaf['variables']<=15:r['cube_audit']=full_cube_audit(leaf)
        bounded,cap=candidate(parent,r['prime'],r['residual_width'],t,m,k,r['affine_branch_route'],r['preserve_maxq2'],bounded=True)
        r.update(bounded_fanout_preserves_maxq2=cap,bounded_fanout_metrics=profiled(bounded),
                 bounded_fanout_proof=verify_valuation_components(bounded))
        entries.append(r)
        print('ODD_VALUATION_STAGE',m,k,r['metrics']['variables'],r['metrics']['maxQ'],pairs,flush=True)
    if not entries or binding!=epochs():raise ValueError('missing recipes or changed source epoch')
    payload=dict(format=FORMAT,entries=entries,interface='two_overlapping_linear_residue_decoders',
                 uniform_linear_unit_inverse_compiler_proved=False,maximum_modulus=MAX_MODULUS,
                 rank_order=['variables','maxQ','negative_shared_ports','quadratic_terms','coefficient_L1'],
                 max_width_relative_to_two_binary_words='7/4',source_hashes=binding)
    atomic_json(staged,payload);atomic_text(staged.with_suffix('.txt'),summary(payload))


def candidate_epoch(staged):
    payload=json.loads(staged.read_bytes())
    if (payload['format']!=FORMAT or payload['source_hashes']!=epochs()
            or staged.with_suffix('.txt').read_text(encoding='utf-8')!=summary(payload)):
        raise ValueError('unverified odd recipe epoch or summary')
    return payload


def verify(staged,receipt):
    if receipt.exists():raise ValueError('fresh receipt required')
    payload=candidate_epoch(staged); checked=[]
    for r in payload['entries']:
        m,k,p,t=r['modulus'],r['target'],r['prime'],r['valuation']; residual=m//k
        raw=compile_catalog_odd_valuation_leaf(m,k,path=staged)
        if profiled(raw)!=r['metrics'] or raw['verification']!=r['component_proof']:
            raise ValueError('canonical replay differs')
        # 2 is a unit at every odd prime. Independent pair enumeration via
        # the valuation split, rather than the stage's linear-gcd scanner.
        leaf=compile_catalog_odd_valuation_leaf(m,2*k,path=staged,bounded_fanout=True)
        if profiled(leaf)!=r['bounded_fanout_metrics'] or leaf['verification']!=r['bounded_fanout_proof']:
            raise ValueError('retargeted bounded-fanout replay differs')
        table={(a,b):w for a,b,w in leaf['parent_verification']['witnesses']};count=0
        for i in range(t+1):
            a_scale,b_scale=p**i,p**(t-i)
            for a in range(1,m//a_scale):
                if a%p==0:continue
                b0=2*pow(a,-1,residual)%residual
                for h in range(a_scale):
                    witness(leaf,a*a_scale,(b0+h*residual)*b_scale,parent_index=table);count+=1
        if count!=r['semantic_pairs']:raise ValueError('odd valuation replay coverage differs')
        checked.append(dict(modulus=m,target=k,retarget=2*k,pairs=count,metrics=r['metrics']))
        print('ODD_VALUATION_REPLAY',m,k,count,flush=True)
    atomic_json(receipt,dict(status='odd_valuation_independently_verified',records=checked,source_hashes=epochs(),
                   staged_sha256=sha(staged),staged_txt_sha256=sha(staged.with_suffix('.txt'))))


def publish(staged,receipt,publication):
    if any(path.exists() for path in (publication,ODD_VALUATION_CATALOG,ODD_VALUATION_CATALOG.with_suffix('.txt'))):
        raise ValueError('first publication must not overwrite an existing odd catalog')
    payload=candidate_epoch(staged);proof=json.loads(receipt.read_bytes());fields=('modulus','target','metrics')
    if (proof['status']!='odd_valuation_independently_verified' or proof['source_hashes']!=epochs()
            or proof['staged_sha256']!=sha(staged) or proof['staged_txt_sha256']!=sha(staged.with_suffix('.txt'))
            or [[r[k] for k in fields] for r in proof['records']]!=[[r[k] for k in fields] for r in payload['entries']]):
        raise ValueError('publish needs the exact independent replay receipt')
    atomic_json(ODD_VALUATION_CATALOG,payload);atomic_text(ODD_VALUATION_CATALOG.with_suffix('.txt'),summary(payload))
    atomic_json(publication,dict(proof,status='odd_nonunit_catalog_published',receipt_sha256=sha(receipt),
                                 published_sha256=sha(ODD_VALUATION_CATALOG),
                                 published_txt_sha256=sha(ODD_VALUATION_CATALOG.with_suffix('.txt'))))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=('stage','verify','publish'))
    p.add_argument('--staged',type=Path,required=True);p.add_argument('--receipt',type=Path);p.add_argument('--publication',type=Path)
    a=p.parse_args()
    if a.action=='stage':stage(a.staged)
    elif a.action=='verify':verify(a.staged,a.receipt)
    else:publish(a.staged,a.receipt,a.publication)
