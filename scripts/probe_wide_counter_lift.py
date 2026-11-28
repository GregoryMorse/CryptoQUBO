"""Exact local and common-decoder tests for an eight-literal inverse-lift cell."""

import argparse
from collections import Counter
from copy import copy
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.probe_frozen_joint_count import (
    Mod32Basis, SHARED_CATALOG, certified_chart, full_module,
    inverse_leaf_fingerprint, lower_module, module_geometry,
    pack, phase_section, planes32, replay, small_translation_columns,
)
from scripts.probe_shared_lower_counter import packed_linear_projection
from scripts.probe_dyadic_paired_paid_phase import phase_grid,replay_rule,retained_axes
from scripts.probe_selected_mod32_orbit import find_address
from scripts.polish_streaming_fixed_leaf import atomic_json


ADDRESS_ORDER = (3,1,0,2,4,5,6,7)


def wide_digits(words,signs,full):
    """Exact care words for the 2-, 4-, and 8-weight output digits."""
    p0=p1=p2=p3=0
    for j,w in enumerate(words):
        if signs>>j&1:
            w ^= full
        c = w&p0
        p0 ^= w
        d = c&p1
        p1 ^= c
        p3 ^= d&p2
        p2 ^= d
    return p1,p2,p3


def signed_image(words,full):
    """Deterministic change of axes from physical to local literal gauge."""
    rows = sorted((min(w,w^full),i,w>(w^full)) for i,w in enumerate(words))
    canon = tuple(row[0] for row in rows)
    idx = tuple(row[1] for row in rows)
    flags = sum(row[2]<<j for j,row in enumerate(rows))
    return canon,idx,flags


def local_sieve(bits,x,y):
    base,target,cols,_,_ = lower_module(bits,x,y)
    a,inv,_,_ = module_geometry(bits,x,y)
    for col in small_translation_columns(64,a,x,y,inv,base):
        base.insert(col)
    project,decode = packed_linear_projection(base,len(bits))
    need = base.quotient()(target)
    full = (1<<len(bits))-1

    project = lru_cache(maxsize=32768)(project)
    decode = lru_cache(maxsize=4096)(decode)

    @lru_cache(maxsize=32768)
    def fit(codes):
        q = Mod32Basis()
        for col in codes:
            if col:
                q.insert(decode(col))
        return q.solve(need)[1] is not None

    @lru_cache(maxsize=8192)
    def one(words,signs):
        col = tuple(sorted(set(map(project,wide_digits(words,signs,full)))-{0}))
        return fit(col)

    def pass_mask(axes,allowed):
        w,idx,flags = signed_image(tuple(cols[i] for i in axes),full)
        found = 0
        while allowed:
            lo = allowed&-allowed
            allowed ^= lo
            before = lo.bit_length()-1
            canonical = sum(((before>>k)&1)<<j for j,k in enumerate(idx))^flags
            if one(w,canonical):
                found |= lo
        return found

    return pass_mask


def seed_extensions(receipt,width):
    bases = set()
    for row in receipt['records']:
        both = row.get('two_counters') or ()
        for entry in (*both,row.get('one_counter')):
            if entry and entry[0]=='six':
                bases.add(tuple(sorted(entry[1])))
    out = set()
    for core in bases:
        for a,b in combinations(sorted(set(range(width))-set(core)),2):
            out.add(tuple(sorted((*core,a,b))))
    return sorted(bases),sorted(out)


def try_common_decoder(bits,x,y,windows):
    if not windows:
        return []
    base,a,slope,target,labels,kernels = full_module(bits,x,y)
    found = []
    for axes,signs in windows:
        S = (bits[:,axes]^[(signs>>i)&1 for i in range(len(axes))]).sum(axis=1)
        digit = tuple(S>>k&1 for k in (1,2,3))
        trial = copy(base)
        trial.rows = tuple(row.copy() for row in base.rows)
        readouts = np.column_stack((a,*digit))
        names = list(labels)
        for i,c in enumerate(digit,a.shape[1]):
            trial.insert(planes32(c)); names.append(('phase',i))
            trial.insert(planes32(c*slope)); names.append(('shear',i))
        coeffs = trial.solve(target)[1]
        if coeffs is None:
            continue
        ls,rs = x.copy(),y.copy()
        recipe = []
        for j,label in enumerate(names):
            v = sum((c>>j&1)<<k for k,c in enumerate(coeffs))
            if not v:
                continue
            kind,*idx = label
            if kind=='shift':
                d,i = idx
                f,h = np.split(kernels[d][:,i],2)
                ls -= d*v*(a@f)
                rs -= d*v*(a@h)
            elif kind=='phase':
                rs += 4096*v*readouts[:,idx[0]]
            else:
                ls += 4096*v*readouts[:,idx[0]]
                rs -= 4096*v*readouts[:,idx[0]]
            recipe.append((label,v))
        ls,rs = ls%131072,rs%131072
        orbit = replay(4096,ls,rs,bits)
        if np.any(ls*rs%131072!=1) or orbit['status']!='verified':
            raise AssertionError('shared eight-input inverse decoder failed replay')
        found.append(dict(axes=axes,signs=signs,recipe=recipe,orbit=orbit,
                          logical_variables=bits.shape[1]+3+orbit['orbit_coordinates'],
                          materialized_qubo=False))
    return found


def extend_one_literal(bits,sieves,make_sieve,prefix):
    """Keep three outputs, but use a ninth literal to repair the failed slice."""
    windows = set()
    for axes,signs in prefix:
        for j in range(bits.shape[1]):
            for s in (0,1):
                # Count sums are invariant under input order, including
                # repeated literals. Keep each signed multiset only once.
                w = tuple(sorted([*((v,signs>>i&1) for i,v in enumerate(axes)),(j,s)]))
                windows.add((tuple(v for v,_ in w),sum(t<<i for i,(_,t) in enumerate(w))))
    order = (2,1,3,0,4,5,6,7)
    n = Counter()
    passed = []
    for axes,signs in sorted(windows):
        for address in order:
            if address not in sieves:
                sieves[address] = make_sieve(address)
            if not sieves[address](axes,1<<signs):
                break
            n[address] += 1
        else:
            passed.append((axes,signs))
    return dict(distinct_signed_windows=len(windows),address_order=order,
                surviving_signed_assignments={a:n[a] for a in order},arithmetic_seeds=passed)


def alias_context(chart,source,rule):
    B = chart['B']
    x,y = (chart[k]%65536 for k in ('L','R'))
    frozen,_ = retained_axes(source,4096)
    keep = [i for i in range(source['variables']) if i not in frozen]
    sel = replay_rule(B,phase_grid(B,x,frozen),frozen,rule)
    bits,x,y = B[np.ix_(sel,keep)],x[sel],y[sel]
    if not np.array_equal(x%4096,np.arange(1,4096,2)):
        raise AssertionError('aliased section did not remain a full inverse graph')
    slopes = (np.array([pow(int(v),-2,32) for v in x])-1)//8
    aa,_ = find_address(bits,slopes)
    if aa is None:
        raise ValueError('aliased section lost the one-anchor orbit interface')
    return bits,x,y,bits[:,aa]@np.array([1,2,4])


def coupled_addresses(source,receipt):
    """Only the three count readouts must share coefficients; quartics stay free."""
    stamp = inverse_leaf_fingerprint(source)
    if receipt['source_fingerprint']!=stamp or receipt.get('alias_rule') is None:
        raise ValueError('expected a signed-window receipt from this aliased chart')
    bits,x,y,ad = alias_context(certified_chart(source),source,receipt['alias_rule'])
    blocks = []
    off = 0
    for address in ADDRESS_ORDER:
        at = np.flatnonzero(ad==address)
        b,f,g = bits[at],x[at],y[at]
        q,target,_,_,_ = lower_module(b,f,g)
        a,inv,slope,_ = module_geometry(b,f,g)
        if np.any(slope!=slope[0]):
            raise ValueError('address derivative must be constant')
        for col in small_translation_columns(64,a,f,g,inv,q):
            q.insert(col)
        if any(set(d)!=set(q.rows[0]) for d in q.rows):
            raise ValueError('expected independent pivot-free rows in each slice')
        proj = q.quotient()
        blocks.append((at,int(slope[0]),off,proj,proj(target)))
        off += len(at)
    freq = Counter()
    hits = []
    for axes,signs in receipt['arithmetic_seeds']:
        S = (bits[:,axes]^[(signs>>j)&1 for j in range(len(axes))]).sum(axis=1)
        cols = [[0]*5 for _ in range(6)]
        t = [0]*5
        for i,(at,slope,off,proj,need) in enumerate(blocks):
            for k,v in enumerate(need):
                t[k] |= v<<off
            for j,bit in enumerate((1,2,3)):
                bp = S[at]>>bit&1
                for alpha,part in enumerate((bp,slope*bp)):
                    for k,v in enumerate(proj(planes32(part))):
                        cols[2*j+alpha][k] |= v<<off
            b = Mod32Basis()
            for c in cols:
                b.insert(tuple(c))
            coeff = b.solve(tuple(t))[1]
            if coeff is None:
                freq[ADDRESS_ORDER[i]] += 1
                break
        else:
            weights = [sum((w>>j&1)<<k for k,w in enumerate(coeff)) for j in range(6)]
            hits.append(dict(axes=axes,signs=signs,digit_phase_shear=weights))
    return dict(source_fingerprint=stamp,alias_rule=receipt['alias_rule'],address_order=ADDRESS_ORDER,
                exact_windows_checked=len(receipt['arithmetic_seeds']),first_coupled_failure=dict(freq),
                common_digit_coefficients_witnesses=hits,
                scope='Common phase/shear coefficients for the paid output digits across all addresses, but arbitrary quartics and old affine translations allowed separately per address. Membership still does not prove a full QUBO.')


def run(source,receipt,phase,seconds,try_ninth=False,alias=None):
    fingerprint = inverse_leaf_fingerprint(source)
    if receipt['source_fingerprint']!=fingerprint:
        raise ValueError('starting supports must come from the same frozen tower')
    chart = certified_chart(source)
    if alias is None:
        bits,x,y,_,_,ad = phase_section(chart,source,phase)
    else:
        bits,x,y,ad = alias_context(chart,source,alias)
    seeds,supports = seed_extensions(receipt,bits.shape[1])
    # Lazily build later sieves: most supports never get past address 3.
    sieves = {}
    stops = time.monotonic()+seconds
    visitors = 0
    counts = Counter()
    passing = []
    prefix = []
    def make_sieve(address):
        at = np.flatnonzero(ad==address)
        return local_sieve(bits[at],x[at],y[at])

    for support in supports:
        if time.monotonic()>=stops or len(passing)>=128:
            break
        visitors += 1
        allow = (1<<256)-1
        for address in ADDRESS_ORDER:
            if address not in sieves:
                sieves[address] = make_sieve(address)
            allow = sieves[address](support,allow)
            if not allow:
                break
            counts[address] += allow.bit_count()
            if try_ninth and address==0:
                prefix += [(support,p) for p in range(256) if allow>>p&1]
        if allow:
            passing += [(support,p) for p in range(256) if allow>>p&1]
    print('LOCAL',phase,visitors,len(supports),{a:counts[a] for a in ADDRESS_ORDER},len(passing),flush=True)
    verified = try_common_decoder(bits,x,y,passing[:128])
    ninth = None
    if try_ninth and len(prefix)<=256:
        ninth = extend_one_literal(bits,sieves,make_sieve,prefix)
        later = ninth['arithmetic_seeds']
        ninth['common_decoder_inputs'] = len(later[:128])
        ninth['common_decoder_witnesses'] = try_common_decoder(bits,x,y,later[:128])
        print('NINTH',len(prefix),ninth['distinct_signed_windows'],ninth['surviving_signed_assignments'],
              len(ninth['common_decoder_witnesses']),flush=True)
    return dict(source_fingerprint=fingerprint,phase=phase if alias is None else None,alias_rule=alias,
                seed_supports=seeds,supports=len(supports),
                tested_supports=visitors,local_sweep_complete=visitors==len(supports),
                surviving_signed_assignments={a:counts[a] for a in ADDRESS_ORDER},
                common_decoder_inputs=len(passing[:128]),common_decoder_witnesses=verified,
                ninth_prefix_count=len(prefix),ninth_extension=ninth,
                arithmetic_seeds=passing[:128],scope='All two-port extensions of the recorded six-coordinate seeds, not all eight-literal supports; local fits grant integer quartics, affine shifts down to 64 and independent local coefficient choices.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--phase',type=int,choices=(0,11),default=0)
    p.add_argument('--seconds',type=int,choices=range(1,56),default=40)
    p.add_argument('--try-ninth',action='store_true')
    p.add_argument('--best-aliased-section',type=Path)
    p.add_argument('--couple-local-digits',action='store_true')
    a = p.parse_args()
    if a.output.exists():
        p.error('write a new counter receipt')
    source = next(r for r in json.loads(SHARED_CATALOG.read_bytes())['entries'] if r['modulus']==65536)
    if a.couple_local_digits:
        result = coupled_addresses(source,json.loads(a.receipt.read_bytes()))
        atomic_json(a.output,result)
        print('COUPLED',result['exact_windows_checked'],result['first_coupled_failure'],
              len(result['common_digit_coefficients_witnesses']),flush=True)
        return
    alias = None
    if a.best_aliased_section is not None:
        data = json.loads(a.best_aliased_section.read_bytes())
        if data['source_fingerprint']!=inverse_leaf_fingerprint(source):
            p.error('aliased-section receipt does not refer to this source chart')
        alias = min(data['replayed_rules'],key=lambda r:sum(r['degrees_by_address']))['rule']
    result = run(source,json.loads(a.receipt.read_bytes()),a.phase,a.seconds,a.try_ninth,alias)
    atomic_json(a.output,result)
    print('GLOBAL',len(result['common_decoder_witnesses']),flush=True)


if __name__=='__main__':
    main()
