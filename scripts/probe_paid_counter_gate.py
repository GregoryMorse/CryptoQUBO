"""Exact one-paid-product sieve for address-coupled inverse readouts."""

import argparse
from collections import Counter
from copy import copy
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.probe_frozen_joint_count import (
    Mod32Basis, SHARED_CATALOG, certified_chart, full_module, inverse_leaf_fingerprint,
    lower_module, module_geometry, pack, planes32, replay, small_translation_columns,
)
from scripts.probe_shared_lower_counter import packed_linear_projection
from compiler.five_bit_tangent_module import ZERO32,add32,neg32
from scripts.probe_wide_counter_lift import ADDRESS_ORDER,alias_context
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_dyadic_frozen_orbit_sections import retained_axes


def fork(q):
    out = copy(q)
    out.rows = tuple(row.copy() for row in q.rows)
    return out


def common_fit(bits,x,y,candidates):
    """Actual common finite-decoder fit, with no free local quartics."""
    if not candidates:
        return []
    base,a,slope,target,labels,kernels = full_module(bits,x,y)
    hits = []
    for label,readouts in candidates:
        g = fork(base)
        names = list(labels)
        for i,v in enumerate(readouts.T,a.shape[1]):
            g.insert(planes32(v)); names.append(('phase',i))
            g.insert(planes32(slope*v)); names.append(('shear',i))
        coeff = g.solve(target)[1]
        if coeff is None:
            continue
        left,right = x.copy(),y.copy()
        old = np.column_stack((a,readouts))
        recipe = []
        for j,key in enumerate(names):
            w = sum((r>>j&1)<<k for k,r in enumerate(coeff))
            if not w:
                continue
            if key[0]=='shift':
                d,k = key[1:]
                h,z = np.split(kernels[d][:,k],2)
                left -= d*w*(a@h)
                right -= d*w*(a@z)
            else:
                v = 4096*w*old[:,key[1]]
                if key[0]=='phase':
                    right += v
                else:
                    left += v
                    right -= v
            recipe.append((key,w))
        left,right = left%131072,right%131072
        if np.any(left*right%131072!=1):
            raise AssertionError('full readout coefficient witness did not replay')
        orbit = replay(4096,left,right,bits)
        if orbit['status']!='verified':
            raise AssertionError('matching decoders lost complete orbit coverage')
        hits.append(dict(window=label,recipe=recipe,orbit=orbit,
                         variables=bits.shape[1]+readouts.shape[1]+orbit['orbit_coordinates'],
                         materialized_qubo=False))
    return hits


def block_geometry(bits,x,y,ad):
    """Independent per-address quotient; return exact combined projector."""
    blocks = []
    need = [0]*5
    offset = 0
    for slot,address in enumerate(ADDRESS_ORDER):
        at = np.flatnonzero(ad==address)
        b,f,g = bits[at],x[at],y[at]
        ring,target,_,_,_ = lower_module(b,f,g)
        a,inv,slope,_ = module_geometry(b,f,g)
        if np.any(slope!=slope[0]):
            raise ValueError('address slope must be constant')
        for col in small_translation_columns(64,a,f,g,inv,ring):
            ring.insert(col)
        project,decode = packed_linear_projection(ring,len(at))
        for k,v in enumerate(ring.quotient()(target)):
            need[k] |= v<<offset
        blocks.append((at,int(slope[0]),offset,project,decode))
        offset += len(at)

    @lru_cache(maxsize=32768)
    def projected(slot,word):
        _,slope,off,project,decode = blocks[slot]
        z = decode(project(word))
        # On a single address the shear multiplier is 0, 8, 16 or 24.
        a,b,c,d,e = z
        m = slope>>3
        if not 0<=m<4 or slope%8:
            raise AssertionError('reviewed phase shear multiplier required')
        shear = (0,0,0,a if m&1 else 0, (b if m&1 else 0)^(a if m&2 else 0))
        return tuple(v<<off for v in z),tuple(v<<off for v in shear)

    def chunks(word):
        return tuple(projected(i,pack(word[block[0]])) for i,block in enumerate(blocks))

    return chunks,tuple(need)


def combine(chunks,address_mask=255):
    """Join independent row words, retaining only named addresses."""
    a,b = [0]*5,[0]*5
    for j,(v,w) in enumerate(chunks):
        if address_mask>>ADDRESS_ORDER[j]&1:
            for i in range(5):
                a[i] |= v[i]
                b[i] |= w[i]
    return tuple(a),tuple(b)


def gate_fit(base,cols,target):
    g = fork(base)
    for c in cols:
        g.insert(c)
    return g.solve(target)[1] is not None


def majority_word(d,a,b):
    return (a&b)|(d&(a^b))


def priority_ports(b,ad,source,rule):
    refs = set()
    for j in range(3):
        w = (ad>>j)&1
        for i,v in enumerate(b.T):
            if np.array_equal(v,w) or np.array_equal(v,1-w):
                refs.add(i)
                break
        else:
            raise ValueError('missing physical address literal')
    frozen,_ = retained_axes(source,4096)
    kept = [i for i in range(source['variables']) if i not in frozen]
    for i,_ in rule['aliases']:
        refs.add(kept.index(i))
    return refs


def run_majority(source,receipt,seconds):
    """One new MAJ3 bit; cover mixed old/count inputs and all polarities."""
    stamp = inverse_leaf_fingerprint(source)
    if receipt['source_fingerprint']!=stamp or receipt.get('alias_rule') is None:
        raise ValueError('an exact all-address seed receipt is required')
    b,x,y,ad = alias_context(certified_chart(source),source,receipt['alias_rule'])
    rule = receipt['alias_rule']
    chunks,target = block_geometry(b,x,y,ad)
    refs = priority_ports(b,ad,source,rule)
    n = b.shape[1]
    seeds = receipt['arithmetic_seeds']
    if len(seeds)>128:
        raise ValueError('bounded 128-window menu')
    stop = time.monotonic()+seconds
    cnt = Counter()
    hits = []
    all_seeds = {}
    for axes,signs in seeds:
        S = (b[:,axes]^[(signs>>i)&1 for i in range(len(axes))]).sum(axis=1)
        digits = np.column_stack([S>>k&1 for k in (1,2,3)])
        # Merge identical simultaneous truth maps, not only their
        # relaxation, retaining the union of their named input ports.
        key = tuple(map(pack,digits.T))
        if key not in all_seeds:
            all_seeds[key] = (axes,signs,digits,set(axes)|refs)
        else:
            all_seeds[key][3].update(axes)
    print('MAJ MENU',len(seeds),len(all_seeds),sorted(refs),flush=True)
    for axes,signs,digits,ports in all_seeds.values():
        if time.monotonic()>=stop or len(hits)>=128:
            break
        cnt['distinct_windows_visited'] += 1
        base = Mod32Basis()
        for v in digits.T:
            for c in combine(chunks(v)):
                base.insert(c)
        columns = lambda i: (b if i<n else digits)[:,(i if i<n else i-n)]
        full = (1<<len(b))-1
        seen = {min(w,w^full) for w in map(pack,(*b.T,*digits.T))}
        complete = True
        for j in range(3):
            if not complete:
                break
            for i,k in combinations([*sorted(ports),*range(n+j+1,n+3)],2):
                if time.monotonic()>=stop or len(hits)>=128:
                    complete = False
                    break
                va,vb = columns(i),columns(k)
                for pa,pb in product((0,1),repeat=2):
                    # Flipping all three inputs complements MAJ3, so
                    # the distinguished count digit can be left unsigned.
                    cnt['signed_maj3_checked'] += 1
                    v = majority_word(digits[:,j],va^pa,vb^pb)
                    w = pack(v)
                    vkey = min(w,w^full)
                    if vkey in seen:
                        continue
                    seen.add(vkey)
                    cnt['new_majority_truth_words'] += 1
                    if gate_fit(base,combine(chunks(v)),target):
                        cnt['coupled_majority_passes'] += 1
                        info = dict(axes=axes,signs=signs,gate_inputs=[n+j,i,k],gate_complements=[0,pa,pb])
                        hits.append((info,np.column_stack((digits,v))))
        if complete:
            cnt['distinct_windows_completed'] += 1
    print('MAJ SCREEN',dict(cnt),flush=True)
    actual = common_fit(b,x,y,hits[:128])
    return dict(source_fingerprint=stamp,alias_rule=rule,distinct_window_menu=len(all_seeds),tally=dict(cnt),
                complete=cnt['distinct_windows_completed']==len(all_seeds),
                local_majority_passes=[h[0] for h in hits],full_common_witnesses=actual,
                complete_full_followup=len(hits)<=128,
                scope='One signed MAJ3 with at least one counted digit. Other inputs are the seed window ports, the address and alias literals, and the other counted digits. This is not all Boolean unary auxiliaries.')


def run_paired(source,receipt,seconds,max_paid=4):
    """Two wide count constraints sharing output literals."""
    stamp = inverse_leaf_fingerprint(source)
    rule = receipt.get('alias_rule')
    if receipt['source_fingerprint']!=stamp or rule is None:
        raise ValueError('an exact all-address seed receipt is required')
    b,x,y,ad = alias_context(certified_chart(source),source,rule)
    full = (1<<len(b))-1
    constant_or_old = {0,*(min(w,w^full) for w in map(pack,b.T))}
    windows = []
    states = {}
    seeds = receipt['arithmetic_seeds']
    if len(seeds)>128:
        raise ValueError('bounded 128-window menu')
    for axes,signs in seeds:
        S = (b[:,axes]^[(signs>>i)&1 for i in range(len(axes))]).sum(axis=1)
        signature = []
        for i in (1,2,3):
            d = S>>i&1
            w = pack(d)
            signature.append(min(w,w^full))
            if w!=signature[-1]:
                d = 1-d
            states.setdefault(signature[-1],d)
        windows.append(((axes,signs),set(signature)-constant_or_old))
    chunks,target = block_geometry(b,x,y,ad)
    stop = time.monotonic()+seconds
    known = set()
    tally = Counter()
    hits = []
    full_sweep = True
    for (a,p),(c,q) in combinations(windows,2):
        if time.monotonic()>=stop or len(hits)>=128:
            full_sweep = False
            break
        tally['pairs_considered'] += 1
        if not 2<=len(p|q)<=max_paid or p<=q or q<=p:
            continue
        tally['pairs_gaining_a_readout_within_budget'] += 1
        key = tuple(sorted(p|q))
        if key in known:
            continue
        known.add(key)
        cols = np.column_stack([states[w] for w in key])
        r = Mod32Basis()
        for d in cols.T:
            for col in combine(chunks(d)):
                r.insert(col)
        if r.solve(target)[1] is not None:
            hits.append((dict(first=a,second=c,distinct_paid_outputs=len(key)),cols))
    actual = common_fit(b,x,y,hits)
    return dict(source_fingerprint=stamp,alias_rule=rule,complete=full_sweep,windows=len(windows),max_paid=max_paid,
                tally=dict(tally),distinct_paired_menus=len(known),
                paired_coupled_passes=[h[0] for h in hits],full_common_witnesses=actual,
                scope='Two of the archived eight-input windows, merging identical or complemented digits and reusing old or constant digits. No unrestricted gate synthesis.')


def cyclic_classes(step,reduce):
    live = [ZERO32]
    for _ in range(32):
        w = reduce(add32(live[-1],step))
        if w==ZERO32:
            return live
        live.append(w)
    raise AssertionError('a quotient of Z32 cannot have larger exponent')


def two_gate_pairs(base,options,target,*,maximum_states=100000):
    """Exact two-sum of two two-generator submodules in the ring quotient."""
    reduce = base.quotient()
    need = reduce(target)
    if need==ZERO32:
        raise ValueError('expected a failed ungated model')
    points = {}
    for i,(a,b) in enumerate(options):
        x,y = cyclic_classes(reduce(a),reduce),cyclic_classes(reduce(b),reduce)
        for u in x:
            for v in y:
                w = reduce(add32(u,v))
                if w!=ZERO32:
                    points[w] = points.get(w,0)|(1<<i)
        if len(points)>maximum_states:
            return None,len(points)
    if need in points:
        raise AssertionError('one paid product unexpectedly solves the frozen input')
    pairs = set()
    for v,c in points.items():
        other = points.get(reduce(add32(need,neg32(v))),0)
        while c and other:
            h = c&-c
            c ^= h
            i = h.bit_length()-1
            options2 = other&(-1<<(i+1))
            while options2:
                k = options2&-options2
                options2 ^= k
                pairs.add((i,k.bit_length()-1))
    return sorted(pairs),len(points)


def run_two_products(source,receipt,seconds):
    stamp = inverse_leaf_fingerprint(source)
    rule = receipt.get('alias_rule')
    if receipt['source_fingerprint']!=stamp or rule is None:
        raise ValueError('an exact all-address seed receipt is required')
    b,x,y,ad = alias_context(certified_chart(source),source,rule)
    chunks,target = block_geometry(b,x,y,ad)
    seeds = receipt['arithmetic_seeds']
    if len(seeds)>128:
        raise ValueError('bounded 128-window menu')
    stop = time.monotonic()+seconds
    summary = Counter()
    leads = []
    for axes,signs in seeds:
        if time.monotonic()>=stop or len(leads)>=192:
            break
        S = (b[:,axes]^[(signs>>i)&1 for i in range(len(axes))]).sum(axis=1)
        ds = np.column_stack([S>>j&1 for j in (1,2,3)])
        q = Mod32Basis()
        for d in ds.T:
            for c in combine(chunks(d)):
                q.insert(c)
        words = [(j+1,i,d*b[:,i]) for j,d in enumerate(ds.T) for i in range(b.shape[1])]
        mods = [combine(chunks(w)) for _,_,w in words]
        joined,states = two_gate_pairs(q,mods,target)
        summary['windows_checked'] += 1
        summary['largest_single_gate_quotient_bank'] = max(summary['largest_single_gate_quotient_bank'],states)
        if joined is None:
            summary['state_limited_windows'] += 1
            continue
        summary['two_gate_local_matches'] += len(joined)
        for i,j in joined[:max(0,192-len(leads))]:
            p,r,u = words[i]
            m,f,v = words[j]
            leads.append((dict(axes=axes,signs=signs,gates=[[p,r],[m,f]]),np.column_stack((ds,u,v))))
    print('TWO PRODUCTS',dict(summary),'full followups',len(leads),flush=True)
    actual = common_fit(b,x,y,leads)
    complete = summary['windows_checked']==len(seeds) and not summary['state_limited_windows']
    return dict(source_fingerprint=stamp,alias_rule=rule,scaffold_variables_before_rank_removal=b.shape[1],
                summary=dict(summary),all_windows_examined=summary['windows_checked']==len(seeds),
                complete=complete,complete_local_screen=complete,
                local_leads=[w for w,_ in leads],full_common_witnesses=actual,
                scope='Two paid products of a counted digit and one retained port per gate. Quotient classes checked exactly for each window tested. Combining with the independently verified one-port affine removal would cost 55 bits if the full decoder and energy were verified.')


def run(source,receipt,seconds):
    stamp = inverse_leaf_fingerprint(source)
    if receipt['source_fingerprint']!=stamp or receipt.get('alias_rule') is None:
        raise ValueError('an exact all-address seed receipt is required')
    b,x,y,ad = alias_context(certified_chart(source),source,receipt['alias_rule'])
    chunks,target = block_geometry(b,x,y,ad)
    addresses = tuple((ad>>i)&1 for i in range(3))
    masks = tuple(sum(1<<a for a in range(8) if a>>i&1) for i in range(3))
    seeds = receipt['arithmetic_seeds']
    if len(seeds)>128:
        raise ValueError('bounded 128-window menu')
    stop = time.monotonic()+seconds
    cnt = Counter()
    address_hits = []
    old_hits = []
    full_candidates = {}
    for axes,signs in seeds:
        if time.monotonic()>=stop:
            break
        cnt['windows_checked'] += 1
        S = (b[:,axes]^[(signs>>i)&1 for i in range(len(axes))]).sum(axis=1)
        reads = np.column_stack([S>>k&1 for k in (1,2,3)])
        cs = [chunks(v) for v in reads.T]
        base = Mod32Basis()
        for c in cs:
            for v in combine(c):
                base.insert(v)
        if base.solve(target)[1] is not None:
            raise AssertionError('the seed already fits the ungated coupled model')

        def candidate(w,desc):
            key = tuple(map(pack,w.T))
            full_candidates.setdefault(key,(desc,w))

        for j,col in enumerate(cs):
            for m in range(2,256,2):
                cnt['address_truth_tables_checked'] += 1
                if not gate_fit(base,combine(col,m),target):
                    continue
                cnt['address_truth_tables_passing'] += 1
                desc = dict(axes=axes,signs=signs,digit=j+1,mask=m)
                address_hits.append(desc)
                if m in masks:
                    cnt['address_literal_gates_passing'] += 1
                    a = masks.index(m)
                    candidate(np.column_stack((reads,reads[:,j]*addresses[a])),desc|{'address_bit':a})
            for i in range(b.shape[1]):
                cnt['old_port_products_checked'] += 1
                v = b[:,i]*reads[:,j]
                if not gate_fit(base,combine(chunks(v)),target):
                    continue
                cnt['old_port_products_passing'] += 1
                desc = dict(axes=axes,signs=signs,digit=j+1,retained_port=i)
                old_hits.append(desc)
                candidate(np.column_stack((reads,v)),desc)
    c = list(full_candidates.values())
    print('ONE PAID',dict(cnt),'distinct concrete fits',len(c),flush=True)
    actual = common_fit(b,x,y,c[:128])
    return dict(source_fingerprint=stamp,alias_rule=receipt['alias_rule'],
                tally=dict(cnt),complete=cnt['windows_checked']==len(seeds),
                address_hits=address_hits,old_hits=old_hits,distinct_concrete_candidates=len(c),
                complete_full_followup=len(c)<=128,full_common_witnesses=actual,
                scope='A single paid Boolean product with a counter digit. Address-only predicates may be any truth table (not necessarily zero-hidden-bit encodable). Old physical port products are constructive AND2 cells. First require common paid-digit coefficients with local quartics and old shifts free, then exact shared coefficients without that relaxation.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,56),default=44)
    modes = p.add_mutually_exclusive_group()
    modes.add_argument('--majority-screen',action='store_true')
    modes.add_argument('--paired-counters',action='store_true')
    modes.add_argument('--two-products',action='store_true')
    p.add_argument('--max-paired-outputs',type=int,choices=(4,5),default=4)
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    leaf = next(r for r in json.loads(SHARED_CATALOG.read_bytes())['entries'] if r['modulus']==65536)
    fn = (run_majority if a.majority_screen else run_paired if a.paired_counters else
          run_two_products if a.two_products else run)
    src = json.loads(a.receipt.read_bytes())
    out = fn(leaf,src,a.seconds,a.max_paired_outputs) if a.paired_counters else fn(leaf,src,a.seconds)
    atomic_json(a.output,out)
    print('FULL',len(out['full_common_witnesses']),out['complete'],flush=True)


if __name__=='__main__':
    main()
