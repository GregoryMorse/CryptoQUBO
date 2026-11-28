"""Bounded exact follow-up on projected parity collisions on a frozen tower."""

import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.probe_frozen_joint_count import (
    BinarySpan, Mod128Basis, Mod32Basis, SHARED_CATALOG, ZERO32,
    certified_chart, inverse_leaf_fingerprint, lower_module, module_geometry,
    neg32, pack, phase_section, planes32, small_translation_columns,
)
from scripts.polish_streaming_fixed_leaf import atomic_json


def pairs_geometry(cols, all_rows):
    affine = BinarySpan((all_rows,*cols))
    n = len(cols)
    words = [[0]*n for _ in cols]
    projected = [[0]*n for _ in cols]
    hashes = np.zeros((n,n),dtype='uint64')
    # A linear sketch groups exact matches without an enormous map of
    # 2,048-bit signatures. Every candidate is rechecked exactly.
    rng = np.random.default_rng(0x2717)
    keys = rng.bit_generator.random_raw(all_rows.bit_length())
    for i,j in combinations(range(n),2):
        w = cols[i]&cols[j]
        a = affine.reduce(w)[0]
        words[i][j] = words[j][i] = w
        projected[i][j] = projected[j][i] = a
        h = np.uint64(0)
        while a:
            lo = a&-a
            h ^= keys[lo.bit_length()-1]
            a ^= lo
        hashes[i,j] = hashes[j,i] = h
    return words,projected,hashes


def fingerprints(hashes,arities):
    """Join sorted prefixes and triples, at fixed <131 MiB record storage."""
    n = len(hashes)
    if n>44 or not set(arities)<={5,6}:
        raise ValueError('bounded five/six-port signature scan required')
    triple = np.array(tuple(combinations(range(n),3)),dtype=np.intp)
    shifts = np.left_shift(np.uint64(1),np.arange(n,dtype='uint64'))
    tail_masks = np.bitwise_or.reduce(shifts[triple],axis=1)
    a,b,c = triple.T
    tail = hashes[a,b]^hashes[a,c]^hashes[b,c]
    cross = hashes[:,a]^hashes[:,b]^hashes[:,c]
    starts = np.searchsorted(a,np.arange(n)+1)
    rows = np.empty(sum(comb(n,k) for k in arities),dtype=[('h','<u8'),('m','<u8')])
    off = 0
    for k in arities:
        for head in combinations(range(n-3),k-3):
            lo = starts[head[-1]]
            size = len(tail)-lo
            h = np.uint64(0)
            for i,j in combinations(head,2):
                h ^= hashes[i,j]
            mask = np.uint64(0)
            vals = tail[lo:]^h
            for i in head:
                vals ^= cross[i,lo:]
                mask |= shifts[i]
            rows['h'][off:off+size] = vals
            rows['m'][off:off+size] = mask|tail_masks[lo:]
            off += size
    if off!=len(rows):
        raise AssertionError('did not cover the binomial support space')
    rows.sort(order='h')
    return rows


def axes_of(mask):
    out = []
    while mask:
        lo = mask&-mask
        out.append(lo.bit_length()-1)
        mask ^= lo
    return tuple(out)


def xor_words(words):
    x = 0
    for w in words:
        x ^= w
    return x


def shared_polarities(a,b,cols,products,full):
    """All phase pairs with equal lower count bit, up to complementation."""
    parities = [xor_words(cols[j] for j in k) for k in (a,b)]
    q = xor_words(products[i][j] for k in (a,b) for i,j in combinations(k,2))
    effects = (full,*(cols[j]^p for group,p in zip((a,b),parities) for j in group))
    span = BinarySpan(())
    dependencies = []
    for i,w in enumerate(effects):
        rem,pre = span.reduce(w)
        code = pre^(1<<i)
        if rem:
            span._insert(rem,code)
        else:
            dependencies.append(code)
    rem,coeff = span.reduce(q)
    if rem:
        return
    choices = [coeff]
    for dep in dependencies:
        choices += [c^dep for c in choices]
    for c in choices:
        u,v = (c>>1)&((1<<len(a))-1),c>>(len(a)+1)
        # The affine solve includes a free constant, but the true count
        # also gains the constant e2(signs) for each of the two sums.
        yield u,v,bool((c^(u.bit_count()>>1)^(v.bit_count()>>1))&1)


def count_hi_lo(axes,signs,cols,full):
    """Bit-sliced addition, exact even for overlapping care supports."""
    p0=p1=p2=0
    for i,j in enumerate(axes):
        w = cols[j]^(full if signs>>i&1 else 0)
        c = p0&w
        p0 ^= w
        p2 ^= p1&c
        p1 ^= c
    return p1,p2


def wide_counter_quadratic(signs):
    """Eight signed unit ports exposing bits 1, 2 and 3 (binary maxQ <= 36)."""
    if not 0<=signs<256:
        raise ValueError('expected an eight-literal polarity word')
    c = signs.bit_count()
    weights = tuple(1-2*(signs>>i&1) for i in range(8))+(-2,-4,-8)
    offset = c*(c-1)//2
    linear = tuple(w*(w-1)//2+c*w for w in weights)
    quadratic = tuple((i,j,weights[i]*weights[j]) for i,j in combinations(range(11),2))
    return offset,linear,quadratic


def restrict(word,idx):
    return pack([(word>>int(i))&1 for i in idx])


def projection_tables(basis,n):
    width = len(basis.rows)
    if any(set(d)!=set(basis.rows[0]) for d in basis.rows):
        raise ValueError('a free quotient is required for the linear lookup')
    free = tuple(j for j in range(n) if j not in basis.rows[0])
    # Each byte table is reduced modulo the ring size. No carry can
    # cross a lane when summing all (at most 32) byte contributions.
    count = (n+7)//8
    step = max(8,(count*((1<<width)-1)).bit_length())
    bits = sum(((1<<width)-1)<<(step*k) for k in range(len(free)))
    f = basis.quotient()
    cols = []
    for j in range(n):
        w = f((1<<j,*(0,)*(width-1)))
        cols.append(sum((int(bool(v&(1<<i))))<<(step*k+d)
                        for k,i in enumerate(free) for d,v in enumerate(w)))
    cols += [0]*(count*8-n)
    tables = []
    for j in range(count):
        t = [0]
        for w in cols[j*8:(j+1)*8]:
            t += [(a+w)&bits for a in t]
        tables.append(t)
    return tables,free,step,bits


def packed_linear_projection(basis,n,*,compact=False):
    """Project a Boolean word using fixed lanes and per-byte linear tables."""
    width = len(basis.rows)
    tables,free,step,bits = projection_tables(basis,n)

    def project(word):
        acc = 0
        for t in tables:
            acc += t[word&255]
            word >>= 8
        if word:
            raise ValueError('word exceeds the care table')
        return acc&bits

    def planes(code):
        return tuple(sum((1<<i) for k,i in enumerate(free) if (code>>(step*k+d))&1)
                     for d in range(width))

    if not compact:
        return project,planes
    unity = sum(1<<(step*k+width) for k in range(len(free)))
    return project,lambda w:(unity-w)&bits


def local_test(bits,x,y,idx):
    b,x,y = bits[idx],x[idx],y[idx]
    base,target,cols,monomials,_ = lower_module(b,x,y)
    a,inv,_,_ = module_geometry(b,x,y)
    for col in small_translation_columns(64,a,x,y,inv,base):
        base.insert(col)
    if any(set(d)!=set(base.rows[0]) for d in base.rows):
        raise ValueError('expected a free quotient modulo 32')
    poly = Mod128Basis()
    for degree in monomials:
        for w in degree:
            poly.insert((w,0,0,0,0,0,0))
    if any(set(d)!=set(poly.rows[0]) for d in poly.rows):
        raise ValueError('expected a saturated quartic span modulo 128')
    encode,decode = packed_linear_projection(poly,len(b))
    raw32 = base.quotient()
    need = raw32(target)

    common_pivots = set(poly.rows[0])==set(base.rows[0])

    def parity(axes):
        w = xor_words(cols[i] for i in axes)
        z = decode(encode(w))
        if z[0] or z[1]:
            raise AssertionError('parity did not divide by four')
        return z[2:] if common_pivots else raw32(z[2:])

    def fit(full_words):
        trial = Mod32Basis()
        for w in full_words:
            trial.insert(raw32((restrict(w,idx),0,0,0,0)))
        return trial.solve(need)[1] is not None

    return parity,fit


def search(source,phase,seconds,arities,pair_limit):
    bits,x,y,_,_,ad = phase_section(certified_chart(source),source,phase)
    n = len(bits)
    full = (1<<n)-1
    cols = tuple(map(pack,bits.T))
    products,q,raw = pairs_geometry(cols,full)
    start = time.monotonic()
    rows = fingerprints(raw,arities)
    keys = rows['h']
    breaks = np.r_[0,np.flatnonzero(keys[1:]!=keys[:-1])+1,len(keys)]
    collision = np.flatnonzero(np.diff(breaks)>1)
    print('INDEX',len(rows),len(collision),time.monotonic()-start,flush=True)
    locals_ = [local_test(bits,x,y,np.flatnonzero(ad==a)) for a in (3,1,0,2,4,5,6,7)]
    parity = locals_[0][0]
    stop = time.monotonic()+seconds
    tally = Counter()
    seeds = []
    complete = True
    for b in collision:
        if time.monotonic()>=stop or tally['exact_pairs']>=pair_limit or len(seeds)>=64:
            complete = False
            break
        tally['collision_buckets_visited'] += 1
        # The common lower bit is always allowed as a new coordinate,
        # even for the zero class of the Boolean quadratic signature.
        group = {}
        for m in rows['m'][breaks[b]:breaks[b+1]]:
            axes = axes_of(int(m))
            k = xor_words(q[i][j] for i,j in combinations(axes,2))
            group.setdefault(k,[]).append(axes)
        for li in group.values():
            if len(li)<2:
                continue
            # A single six-input block is inadequate at address 3.
            # If the two parities are equal modulo the quotient up to
            # sign, the other high digit is already in that same span.
            by = {}
            for support in li:
                s = parity(support)
                by.setdefault(min(s,neg32(s)),[]).append(support)
            tally['same_effect_pairs'] += sum(comb(len(g),2) for g in by.values())
            for aa,bb in combinations(by.values(),2):
                for a in aa:
                    for b2 in bb:
                        if time.monotonic()>=stop or tally['exact_pairs']>=pair_limit or len(seeds)>=64:
                            complete = False
                            break
                        tally['exact_pairs'] += 1
                        if max(len(a),len(b2))<6:
                            continue  # previously ruled out at these addresses
                        for u,v,c in shared_polarities(a,b2,cols,products,full):
                            U,A = count_hi_lo(a,u,cols,full)
                            V,B = count_hi_lo(b2,v,cols,full)
                            if U != (V^(full if c else 0)):
                                raise AssertionError('shared digit failed direct truth replay')
                            tally['signed_shared_cases'] += 1
                            for address,(_,fit) in enumerate(locals_):
                                if not fit((U,A,B)):
                                    tally[f'projection_reject_{address}'] += 1
                                    break
                            else:
                                seeds.append(dict(supports=[a,b2],signs=[u,v],complement_lower=c))
                    if not complete:
                        break
                if not complete:
                    break
            if not complete:
                break
        if not complete:
            break
    return dict(phase=phase,source_fingerprint=inverse_leaf_fingerprint(source),arities=list(arities),
                total_supports=len(rows),sketch_collision_buckets=len(collision),complete=complete,
                tallies=dict(tally),arithmetic_seeds=seeds,address_order=[3,1,0,2,4,5,6,7],
                scope='Direct signed ordinary five/six-input count pairs on distinct supports. Separate local quartic/translation and coefficient relaxation; a surviving seed is not yet a full inverse chart. Same-support pairs have identical parity up to sign and cannot help at address 3.')


def binary_sums(words):
    out = np.zeros(1<<len(words),dtype='uint64')
    for j,w in enumerate(words):
        size = 1<<j
        out[size:2*size] = out[:size]^w
    return out


def all_mask_fingerprints(h,keys_out):
    """All quadratic fingerprints by balanced subset products."""
    n = len(h)
    if n>22 or len(keys_out)!=(1<<n):
        raise ValueError('guarded local quotient storage permits at most 22 classes')
    r = n//2
    size = 1<<r

    def pure(q):
        out = np.zeros(1<<len(q),dtype='uint64')
        for i,row in enumerate(q):
            l = 1<<i
            out[l:2*l] = out[:l]^binary_sums(row[:i])
        return out

    right = pure(h[:r,:r])
    left = pure(h[r:,r:])
    cross = np.array([binary_sums(row[:r]) for row in h[r:]])
    for i,key in enumerate(left):
        v = right^key
        for j in axes_of(i):
            v ^= cross[j]
        keys_out[i*size:(i+1)*size] = v


def projected_mask_keys(cols,poly,n,masks):
    """Vector lookup of [parity] mod 128, canonicalized under sign."""
    tables,free,step,_ = projection_tables(poly,n)
    w = len(poly.rows)
    split = max(1,63//step)
    span = split*step
    if len(free)>2*split or n%8 or w>=step:
        raise ValueError('expected at most two independent unsigned lanes')
    u64 = (1<<span)-1
    taps = np.array([[(v&u64,v>>span) for v in row] for row in tables],dtype='uint64')
    p = sum(((1<<w)-1)<<(step*j) for j in range(len(free)))
    u = sum(1<<(step*j+w) for j in range(len(free)))
    rings = np.array((p&u64,p>>span),dtype='uint64')
    units = np.array((u&u64,u>>span),dtype='uint64')

    def sums(ls):
        out = np.zeros((1<<len(ls),len(tables)),dtype='uint8')
        for j,v in enumerate(ls):
            word = np.frombuffer(v.to_bytes(len(tables),'little'),dtype='uint8')
            out[1<<j:2<<j] = out[:1<<j]^word
        return out

    r = len(cols)//2
    a,b = sums(cols[:r]),sums(cols[r:])
    out = np.empty((len(masks),2),dtype='uint64')
    for i in range(0,len(masks),32768):
        m = masks[i:i+32768]
        truth = a[m&((1<<r)-1)]^b[m>>r]
        acc = np.zeros((len(m),2),dtype='uint64')
        for j,lut in enumerate(taps):
            acc += lut[truth[:,j]]
        acc &= rings
        neg = (units-acc)&rings
        alt = (neg[:,1]<acc[:,1])|((neg[:,1]==acc[:,1])&(neg[:,0]<acc[:,0]))
        out[i:i+len(m)] = np.where(alt[:,None],neg,acc)
    return out


def local_weighted_collision(source,phase,address,seconds):
    """Test whether local quadratic equality itself forces high dependence."""
    bits,x,y,_,_,ad = phase_section(certified_chart(source),source,phase)
    idx = np.flatnonzero(ad==address)
    full = (1<<len(idx))-1
    cols = tuple(sorted({min(w,w^full) for w in map(pack,bits[idx].T)}-{0}))
    if len(cols)>22:
        raise ValueError('local 22-class all-support budget exceeded')
    _,q,h = pairs_geometry(cols,full)
    base,target,_,monomials,_ = lower_module(bits[idx],x[idx],y[idx])
    poly = Mod128Basis()
    for degree in monomials:
        for w in degree:
            poly.insert((w,0,0,0,0,0,0))
    data = np.empty(1<<len(cols),dtype=[('h','<u8'),('m','<u4')])
    all_mask_fingerprints(h,data['h'])
    data['m'] = np.arange(len(data),dtype='uint32')
    data.sort(order='h')
    keys = data['h']
    breaks = np.r_[0,np.flatnonzero(keys[1:]!=keys[:-1])+1,len(data)]
    coll = int(np.count_nonzero(np.diff(breaks)>1))
    # A hash bucket is a superset of each true class; visibly uniform
    # buckets are complete exact negatives without unpacking any signature.
    parity = projected_mask_keys(cols,poly,len(idx),data['m'])
    wrong = np.flatnonzero((keys[1:]==keys[:-1]) &
                           ((parity[1:,0]!=parity[:-1,0])|(parity[1:,1]!=parity[:-1,1])))
    mixed = np.unique(np.searchsorted(breaks,wrong,side='right')-1)
    stop = time.monotonic()+seconds
    complete = True
    examples = []
    checked = coll-len(mixed)
    for b in mixed:
        if time.monotonic()>=stop or len(examples)>=16:
            complete = False
            break
        by = {}
        for at in range(breaks[b],breaks[b+1]):
            m = data['m'][at]
            axes = axes_of(int(m))
            k = xor_words(q[i][j] for i,j in combinations(axes,2))
            k2 = tuple(map(int,parity[at]))
            prev = by.setdefault(k,(axes,k2))
            if k2!=prev[1] and len(examples)<16:
                examples.append(dict(first=prev[0],second=axes,relative_signature_nonzero=True,
                                     affine_signature_zero=k==0))
        checked += 1
    return dict(phase=phase,address=address,local_classes=len(cols),subsets=len(data),
                collision_buckets=coll,mixed_sketch_buckets=len(mixed),collision_buckets_checked=checked,
                complete=complete,nontrivial_examples=examples,
                old_quartic_and_translation_closes=base.solve(target)[1] is not None,
                source_fingerprint=inverse_leaf_fingerprint(source),
                scope='Any subset of local literal classes with equal projected quadratic bit. Signs and repeated/even-weight inputs do not change that signature; a counterexample to local invariance need not lift globally.')


def local_chart_transfer(source,address,weighted_receipt):
    data = json.loads(weighted_receipt.read_bytes())
    if (not data['complete'] or data['nontrivial_examples'] or data['address']!=address
            or data['source_fingerprint']!=inverse_leaf_fingerprint(source)):
        raise ValueError('need a complete invariant proof on the selected certified chart')
    chart = certified_chart(source)

    def rows(phase):
        bits,x,y,_,_,ad = phase_section(chart,source,phase)
        use = np.flatnonzero(ad==address)
        idx = use[np.argsort(x[use]%4096)]
        b,x,y = bits[idx],x[idx],y[idx]
        full = (1<<len(idx))-1
        cols = tuple(sorted({min(w,w^full) for w in map(pack,b.T)}-{0}))
        return b,x,y,cols

    ref = rows(data['phase'])[3]
    out = []
    for phase in range(16):
        b,x,y,cols = rows(phase)
        g,target,_,_,_ = lower_module(b,x,y)
        a,inv,_,_ = module_geometry(b,x,y)
        for col in small_translation_columns(64,a,x,y,inv,g):
            g.insert(col)
        out.append(dict(phase=phase,exact_chart_equivalence=cols==ref,local_classes=len(cols),
                        translated_quartic_member=g.solve(target)[1] is not None))
    return dict(address=address,source_fingerprint=inverse_leaf_fingerprint(source),
                weighted_receipt=weighted_receipt.as_posix(),phase_comparisons=out,
                scope='All phases compared by column truth words after canonical residue order, and signed column deduplication. Exact equality transfers the local dependence property, not separator feasibility.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--phase',type=int,choices=(0,11),default=0)
    p.add_argument('--seconds',type=int,choices=range(1,46),default=30)
    p.add_argument('--pair-limit',type=int,default=12000)
    p.add_argument('--any-local-support',type=int,choices=range(8))
    p.add_argument('--transfer-invariant',type=Path)
    args = p.parse_args()
    if args.output.exists() or not 1<=args.pair_limit<=200000:
        p.error('fresh receipt and bounded pair check required')
    leaf = next(r for r in json.loads(SHARED_CATALOG.read_bytes())['entries'] if r['modulus']==65536)
    if args.any_local_support is not None:
        result = (local_chart_transfer(leaf,args.any_local_support,args.transfer_invariant)
                  if args.transfer_invariant else local_weighted_collision(leaf,args.phase,args.any_local_support,args.seconds))
        atomic_json(args.output,result)
        print(result,flush=True)
        return
    result = search(leaf,args.phase,args.seconds,(5,6),args.pair_limit)
    atomic_json(args.output,result)
    print(result['complete'],result['tallies'],len(result['arithmetic_seeds']),flush=True)


if __name__=='__main__':
    main()
