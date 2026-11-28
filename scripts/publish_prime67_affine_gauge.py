"""Exact finite coefficient-gauge census and optional shared-catalog admission."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import shutil
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, complement_shared_leaf, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank,
)
from scripts.admit_real_coordinate_gains import audit
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.polish_upper_prime_zerofield import legacy_seed
from scripts.promote_round244_1024 import shared_summary
from scripts.publish_signed_trit_circuit_gain import sha


def exhaustive_gauges(source):
    """Search all gauges exactly, preferring equal affine radix multisets."""
    n, p = source['variables'], source['modulus']
    if n % 2 or not 2 <= n <= 20:
        raise ValueError('finite census up to 20 bits required')
    h = n//2
    L, R = (source['left_weights'][:h], source['right_weights'][h:])
    if any(source['left_weights'][h:]) or any(source['right_weights'][:h]):
        raise ValueError('disjoint physical input required')
    q = np.asarray(source['coefficients'], dtype=np.int64)
    if sum(abs(int(v)) for v in q) >= 2**59:
        raise ValueError('coefficient sum too large for exact census')
    J = np.zeros((n,n), dtype=np.int64)
    for (i,j), value in zip(combinations(range(n),2), q[n:-1]):
        J[i,j] = J[j,i] = value
    peak = max(np.abs(q[n:-1]), default=0)
    masks = np.arange(1 << h, dtype=np.uint64)
    signs = 1-2*((masks[:,None] >> np.arange(h,dtype=np.uint64))&1).astype(np.int64)
    keys = {}
    sides = []
    for weights, offset in ((L,source['left_offset']),(R,source['right_offset'])):
        a = np.asarray(weights, dtype=np.int64)
        w = signs*a % p
        offsets = (offset+(1-signs)//2@a) % p
        codes = []
        for o, row in zip(offsets, w):
            key = (int(o), *sorted(map(int,row)))
            codes.append(keys.setdefault(key,len(keys)))
        sides.append(np.asarray(codes))
    best = None
    for begin in range(0,1 << n,8192):
        words = np.arange(begin,min(begin+8192,1 << n),dtype=np.uint64)
        b = ((words[:,None] >> np.arange(n,dtype=np.uint64)) & 1).astype(np.int64)
        z = b@J
        linear = (1-2*b)*(q[:n]+z)
        const = q[-1]+b@q[:n]+np.sum(b*z,axis=1)//2
        abs_linear = np.abs(linear)
        maximum = np.maximum(np.maximum(abs_linear.max(axis=1),np.abs(const)),peak)
        unequal = sides[0][words&((1 << h)-1)] != sides[1][words>>h]
        count = np.count_nonzero(linear,axis=1)+(const!=0)
        l1 = abs_linear.sum(axis=1)+np.abs(const)
        i = int(np.lexsort((words,l1,count,unequal,maximum))[0])
        rank = tuple(map(int,(maximum[i],unequal[i],count[i],l1[i],words[i])))
        if best is None or rank < best: best = rank
    child = complement_shared_leaf(source,best[-1])
    expected = shared_leaf_rank(child)
    if expected[2:4] != best[:2]:
        raise ValueError('mathematical gauge score mismatch')
    return child, best


def run(output,publish=False):
    if output.exists():
        raise ValueError('fresh publication receipt required')
    data_dir = SHARED_CATALOG.parent
    protected = {p.name:sha(p) for p in data_dir.glob('qubo_mod_n_eq_k*')
                 if p.suffix in ('.txt','.json') and p != SHARED_CATALOG
                 and p != SHARED_CATALOG.with_suffix('.txt')}
    before = {p.suffix:sha(p) for p in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt'))}
    parent = legacy_seed(67,load_modular_cache()[67,1,False])
    # Verify the parent as well as the produced coordinate system.
    audit(parent)
    child, rank = exhaustive_gauges(parent)
    child['verification'], child['independent_scalar_audit'] = audit(child)
    child.update(source_variables=parent['variables'],source_fingerprint=inverse_leaf_fingerprint(parent),
                 construction_type='exact_complement_gauge_of_legacy_inverse_leaf',
                 uniform_linear_recurrence_proved=False,global_minimality_proved=False,
                 metrics=metrics(child))
    if child['auxiliary_bits'] or shared_leaf_rank(child)>=shared_leaf_rank(parent):
        raise ValueError('not an improving verified profile')
    payload = json.loads(SHARED_CATALOG.read_bytes())
    if any(e['modulus']==67 for key in ('entries','binary_controller_variants','coefficient_frontier_variants')
           for e in payload.get(key,())):
        raise ValueError('a newer p67 profile already exists; review its score')
    for path in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):
        if sha(path)!=before[path.suffix]:
            raise ValueError('catalog changed during census')
    receipt = dict(status='verified_affine_gauge_staged',unit_pairs=66,
        gauged_words=1<<parent['variables'],gauge_rank=rank,legacy=metrics(parent),
        affine=metrics(child),old_catalog_hashes=before,legacy_unchanged_sha256=sha(DEFAULT_MODULAR_CACHE),
        source='legacy disjoint width-18 k=1 unit inverse; new interface retains both offsets',
        affine_fingerprint=inverse_leaf_fingerprint(child),certificate=child,
        unchanged_other_catalog_hashes=protected)
    if publish:
        payload['entries'].append(child)
        payload['entries'].sort(key=lambda t:(t['modulus'],t['target']))
        prefix = output.parent/'shared_catalog_before_affine67'
        for path in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):
            backup = prefix.with_suffix(path.suffix)
            with backup.open('xb') as stream:stream.write(path.read_bytes())
        staged = output.parent/'shared_catalog_staged_affine67.json'
        atomic_json(staged,payload)
        atomic_text(staged.with_suffix('.txt'),shared_summary(payload))
        loaded = compile_shared_inverse_leaf(67,path=staged)
        if inverse_leaf_fingerprint(loaded)!=receipt['affine_fingerprint']:
            raise ValueError('catalog API does not select the staged certificate')
        for path in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):
            if sha(path)!=before[path.suffix]:
                raise ValueError('catalog changed before publication')
            temporary=path.with_suffix(path.suffix+'.affine67.tmp')
            shutil.copyfile(staged.with_suffix(path.suffix),temporary)
            temporary.replace(path)
        if protected!={name:sha(data_dir/name) for name in protected}:
            raise ValueError('an unrelated catalog changed')
        receipt.update(status='verified_affine_gauge_published',published_hashes={
            p.suffix:sha(p) for p in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt'))})
    atomic_json(output,receipt)
    print('AFFINE_GAUGE_67',receipt['status'],rank,child['metrics'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--publish',action='store_true')
    a=p.parse_args();run(a.output,a.publish)
