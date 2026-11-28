"""Mixed-plane correction on a frozen dyadic tower, using exact ring modules."""

import argparse
from collections import Counter
from copy import copy
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

import numpy as np

from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.dyadic_tangent_lift import kernel_mod_power_two
from compiler.five_bit_tangent_module import Mod32Basis,ZERO32,add32,neg32,planes32
from compiler.three_bit_tangent_module import tangent_word
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint
from scripts.audit_dyadic_frozen_orbit_sections import large_tangent_columns,retained_axes
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_selected_mod32_orbit import find_address,replay


def module_geometry(bits,x,y):
    m = 4096
    inv = np.array([pow(int(a),-1,32) for a in x],dtype=np.int64)
    a = np.c_[np.ones(len(bits),dtype=np.int64),bits]
    target = planes32((-inv*((x*y-1)//m))%32)
    return a,inv,(inv**2-1)%32,target


def relaxed_space(bits,x,y):
    a,inv,slope,target = module_geometry(bits,x,y)
    if len(set(map(int,slope)))!=1:
        raise ValueError('local address must have a constant mod-32 derivative')
    basis = Mod32Basis()
    for v in a.T:
        basis.insert(planes32(v))
    # With fiber equality relaxed, all larger shifts are already included.
    for col in large_tangent_columns(4096,256,a,x,y,inv):
        basis.insert(col)
    return basis,target


def monomial_filtration(binary,rows,degree):
    """Enumerate distinct actual product words, not an F2 approximation."""
    full = (1<<rows)-1
    columns = tuple(set(binary))
    found = {full}
    front = found
    yield {full}
    for _ in range(degree):
        new = {a&b for a in columns for b in front}-found
        found |= new
        front = new
        yield new


def lower_module(bits,x,y):
    g,target = relaxed_space(bits,x,y)
    cols = tuple(map(pack,bits.T))
    monomials = list(monomial_filtration(cols,len(bits),4))
    for v in monomials[2]:
        g.insert((v,0,0,0,0))
    for v in monomials[3]:
        g.insert((0,v,0,0,0))
    counts_close = g.solve(target)[1] is not None
    # Give the search an even larger module: all integer degree-four
    # polynomials, at all five bitplanes. This relaxation is necessary.
    for degree in (3,4):
        for v in monomials[degree]:
            g.insert((v,0,0,0,0))
    return g,target,cols,monomials,counts_close


def address_filter(bits,x,y):
    g,target,cols,monomials,counts_close = lower_module(bits,x,y)
    proj = g.quotient()
    need = proj(target)
    known = set().union(*monomials)
    cache = {}

    def feasible_weights(v):
        if v in known:
            return 255 if need==ZERO32 else 0
        if v not in cache:
            # Under the relaxed space, the two digits L,H of a five-input
            # counter contribute only -4*product at degree five, via H.
            # Its signed shear vanishes: the slope difference is a multiple
            # of 8, so this highest-degree contribution is unchanged by it.
            col = proj((0,0,v,v,v))
            z = ZERO32
            mask = 0
            for i in range(8):
                if z==need:
                    mask |= 1<<i
                z = proj(add32(z,col))
            if z!=ZERO32:
                raise AssertionError('a four-divisible count column has order greater than 8')
            cache[v] = mask
        return cache[v]

    return (cols,feasible_weights,dict(rows=len(bits),parallel_single_count_module_member=counts_close,
                arbitrary_degree4_module_member=need==ZERO32,relaxed_ranks=g.ranks(),
                distinct_monomials_by_degree=list(map(len,monomials))))


def least_sum_four(g,target,words,valuation):
    """A safe local relaxation: integer degree-four terms and up to four supports."""
    if valuation not in (1,2):
        raise ValueError('reviewed divisibility of the fifth-degree contribution required')
    proj = g.quotient()
    target = proj(target)
    pivots = [set(d) for d in g.rows]
    # On the frozen address fibers, degree four gives a free direct
    # summand. Then canonical representatives add without further reduction.
    canonical = all(p==pivots[0] for p in pivots)

    def add(a,b):
        v = add32(a,b)
        return v if canonical else proj(v)

    def neg(a):
        v = neg32(a)
        return v if canonical else proj(v)

    bank = {}
    for w in words:
        col = proj(tuple(w if j==valuation else 0 for j in range(5)))
        v = ZERO32
        for i in range(1,1<<(5-valuation)):
            v = add(v,col)
            if v!=ZERO32:
                bank.setdefault(v,(w,i))
    if len(bank)>1024:
        raise ValueError('bounded local exact weighted-block join exceeded its menu')
    if target==ZERO32:
        n = 0
    elif target in bank:
        n = 1
    elif any(add(target,neg(u)) in bank for u in bank):
        n = 2
    else:
        items = tuple(bank)
        # Reusing a signature is allowed in the relaxation. Repeated
        # supports could only make it easier to reach the target.
        two = {add(u,v) for i,u in enumerate(items) for v in items[i:]}
        if any(add(target,neg(u)) in two for u in items):
            n = 3
        else:
            n = 4 if any(add(target,neg(u)) in two for u in two) else None
    return dict(minimum_through_four=n,weights_examined=len(bank),target_is_degree4=target==ZERO32,
                fifth_term_divisor=1<<valuation,all_pairs_use_complete_menu=True,
                exhaustive_through=4,canonical_direct_summand=canonical)


def phase_section(chart,source,phase):
    B = chart['B']
    frozen,_ = retained_axes(source,4096)
    keep = [i for i in range(source['variables']) if i not in frozen]
    selected = np.flatnonzero(B[:,frozen]@np.array([1,2,4,8])==phase)
    x,y = (chart[k][selected]%65536 for k in ('L','R'))
    bits = B[np.ix_(selected,keep)]
    if sorted(map(int,x%4096))!=list(range(1,4096,2)):
        raise ValueError('frozen phase lost complete low coverage')
    slopes = (np.array([pow(int(v),-2,32) for v in x])-1)//8
    axes,flags = find_address(bits,slopes)
    if axes is None:
        raise ValueError('expected inherited mod-32 address')
    return bits,x,y,axes,flags,bits[:,axes]@np.array([1,2,4])


def local_block_limits(source):
    """Look for an address obstruction to two counter blocks on each section."""
    chart = certified_chart(source)
    rows = []
    for phase in range(16):
        bits,x,y,_,_,addresses = phase_section(chart,source,phase)
        limits = []
        for address in (3,2,0,5,7,6,4,1):
            idx = np.flatnonzero(addresses==address)
            g,target,cols,_,counts_close = lower_module(bits[idx],x[idx],y[idx])
            *_,fifth = monomial_filtration(cols,len(idx),5)
            ordinary = least_sum_four(g,target,fifth,2)
            # ANY affine sum on <=5 physical bits, provided the counter
            # exposes its two outputs and needs them on 0..7. Their parity
            # algebraic degrees are <=2 and <=4, so their sole possible
            # quintic coefficient is even. Grant all such coefficients.
            weighted = least_sum_four(g,target,fifth,1)
            limits.append(dict(address=address,ordinary_literal_count=ordinary,
                               arbitrary_weight_or_offset=weighted,parallel_single_counts_close=counts_close))
            k = weighted['minimum_through_four']
            if k is None or k>2:
                break
        rows.append(dict(phase=phase,addresses=limits))
        print('PHASE',phase,[(l['address'],l['ordinary_literal_count']['minimum_through_four'],
                              l['arbitrary_weight_or_offset']['minimum_through_four']) for l in limits],flush=True)
    return dict(source_fingerprint=inverse_leaf_fingerprint(source),sections=rows,
                scope='Per-address relaxed lower bounds on the number of five-input parallel counter blocks. All integer degree-four terms and arbitrary mod32 decoder shifts by multiples of 256 are free. No variable lower bound for general QUBOs.')


def small_translation_columns(d,a,x,y,inv32,poly):
    """Linearize the low translations modulo arbitrary half-count readouts."""
    if d not in (64,128):
        raise ValueError('reviewed lower tangent scales are 64 and 128')
    # With D=64 the nonlinear factor is x^-1*f*g. On this address,
    # x^-1 is c+16*s with a literal s. It is consequently a quadratic
    # plus an even-weight cubic. At D=128 the cubic vanishes modulo 32.
    c = int(inv32[0])%16
    if np.any(inv32%16!=c):
        raise ValueError('one low address is necessary')
    s = inv32>>4
    if d==64 and not any(np.array_equal(v,s) or np.array_equal(1-v,s) for v in a.T):
        raise ValueError('the high inverse bit must be an existing literal')
    m = 4096
    t = m//d
    matrix = np.c_[y[:,None]*a,x[:,None]*a]%t
    k,_ = kernel_mod_power_two(matrix,t,output_multiplier=32)
    h,j = np.split(k,2,axis=0)
    f,g = a@h,a@j
    v = y[:,None]*f+x[:,None]*g
    if np.any(v%t):
        raise AssertionError('relaxed small-decoder shift did not preserve mod 4096')
    linear = (inv32[:,None]*(v//t))%32
    square = (inv32[:,None]*(d*d//m)*f*g)%32
    for col in square.T:
        if poly.solve(planes32(col))[1] is None:
            raise AssertionError('nonlinear shift correction escaped the count module')
    if np.any(((x[:,None]+d*f)*(y[:,None]+d*g-m*((linear+square)%32))-x[:,None]*y[:,None])%(32*m)):
        raise AssertionError('small tangents failed direct integer replay')
    return tuple(planes32(col) for col in linear.T)


def local_low_translation_limits(source,address=1):
    chart = certified_chart(source)
    out = []
    for phase in range(16):
        bits,x,y,_,_,addr = phase_section(chart,source,phase)
        idx = np.flatnonzero(addr==address)
        bits,x,y = bits[idx],x[idx],y[idx]
        a,inv,_,target = module_geometry(bits,x,y)
        poly = Mod32Basis()
        p = list(monomial_filtration(tuple(map(pack,bits.T)),len(bits),3))
        for degree,words in enumerate(p):
            for col in words:
                poly.insert((0,col,0,0,0) if degree==3 else (col,0,0,0,0))
        basis,target = relaxed_space(bits,x,y)
        for row in poly.rows:
            for v,_ in row.values():
                basis.insert(v)

        def stage(d):
            residual = basis.quotient()(target)
            return dict(translation_multiple=d,ranks=basis.ranks(),member=residual==ZERO32,
                        quotient_weights=[v.bit_count() for v in residual])

        tested = [stage(256)]
        for d in (128,64):
            for col in small_translation_columns(d,a,x,y,inv,poly):
                basis.insert(col)
            tested.append(stage(d))
        out.append(dict(phase=phase,stages=tested))
        print('PHASE',phase,[(t['translation_multiple'],t['member']) for t in tested],flush=True)
    return dict(source_fingerprint=inverse_leaf_fingerprint(source),address=address,records=out,
                scope='Per-address relaxation, affine translations down to sqrt(M), and arbitrarily many single-output parallel affine half-counts with all mod32 coefficients. No global variable lower bound.')


def supports_reusing_low_output(bits,seconds,arity=5,*,affine_supports=None):
    """All signed unit-weight five/six-input counters that reuse a literal.

    Flips and integer bias add an affine Boolean term to the second bit
    of the sum, supported on the same five coordinates. Check every such
    term (up to constants via complemented existing literals).
    """
    n = bits.shape[1]
    if n>44 or not 0<seconds<=30 or arity not in (5,6):
        raise ValueError('bounded five/six-input literal census required')
    full = (1<<len(bits))-1
    cols = tuple(map(pack,bits.T))
    free = BinarySpan((full,*cols))
    old = {}
    for j,v in enumerate(cols):
        old.setdefault(v,(j,False))
        old.setdefault(v^full,(j,True))
    products = {pair:cols[pair[0]]&cols[pair[1]] for pair in combinations(range(n),2)}
    quotient = {pair:free.reduce(w)[0] for pair,w in products.items()}
    stop = time.monotonic()+seconds
    examined = possible = 0
    result = {}
    if arity==6:
        q = [[quotient.get((i,j),0) for j in range(n)] for i in range(n)]

        def signatures():
            for i,j,k,l,m in combinations(range(n),5):
                a,b,c,d,e = q[i],q[j],q[k],q[l],q[m]
                f = a[j]^a[k]^a[l]^a[m]^b[k]^b[l]^b[m]^c[l]^c[m]^d[m]
                for u in range(m+1,n):
                    yield (i,j,k,l,m,u),f^a[u]^b[u]^c[u]^d[u]^e[u]
    else:
        def signatures():
            for axes in combinations(range(n),5):
                f = 0
                for p in combinations(axes,2):
                    f ^= quotient[p]
                yield axes,f

    for axes,d in signatures():
        if examined%4096==0 and time.monotonic()>=stop:
            return result,dict(examined=examined,affine_quadratic_signature=possible,complete=False)
        examined += 1
        pairs = (*combinations(axes,2),)
        if d:
            continue
        possible += 1
        if affine_supports is not None:
            affine_supports.append(axes)
        unsigned = 0
        for p in pairs:
            unsigned ^= products[p]
        vals = [unsigned]
        for j in axes:
            vals += [v^cols[j] for v in vals]
        matches = [(i,*old[w]) for i,w in enumerate(vals) if w in old]
        if matches:
            result[axes] = matches
    return result,dict(examined=examined,affine_quadratic_signature=possible,complete=True)


def old_output_reuse(source,seconds):
    chart = certified_chart(source)
    report = []
    for phase in (0,11):
        bits,x,y,_,_,ad = phase_section(chart,source,phase)
        support,tally = supports_reusing_low_output(bits,seconds)
        addresses = []
        for address in (3,2,0,5,7,6,4,1):
            idx = np.flatnonzero(ad==address)
            g,target,cols,_,_ = lower_module(bits[idx],x[idx],y[idx])
            fifth = set()
            for axes in support:
                v = (1<<len(idx))-1
                for j in axes:
                    v &= cols[j]
                fifth.add(v)
            hi = least_sum_four(g,target,fifth,1)
            addresses.append(dict(address=address,relaxed_old_reuse_bound=hi))
            if hi['minimum_through_four'] is None:
                break
        row = dict(phase=phase,coverage=tally,reusable_supports=len(support),
                   sample_supports=[(s,p) for s,p in list(support.items())[:16]],addresses=addresses)
        print('REUSE',phase,tally,'support',len(support),'addresses',addresses,flush=True)
        report.append(row)
    return dict(source_fingerprint=inverse_leaf_fingerprint(source),records=report,
                scope='Signed unit-weight five-input counters whose low output is an existing coordinate or its complement. Top terms are relaxed to all even coefficients; no guarantee of a globally feasible decoder from local membership.')


def multiples(v):
    """All cyclic multiples, in coefficient order over Z/32Z."""
    out = [ZERO32]
    while (w := add32(out[-1],v)) != ZERO32:
        out.append(w)
    return out


def six_counter_columns(v,total,flipped):
    """The two outputs modulo all integer degree<=4 terms, up to sign."""
    def double(a):
        return add32(a,a)
    t = add32(v,neg32(flipped))
    d = double(v)
    return (neg32(double(double(t))),
            add32(add32(double(double(d)),d),neg32(add32(double(double(total)),double(flipped)))))


def six_counter_join(bits,x,y,seconds):
    """One-address count-character join with independent correction weights.

    Quotient by all quartics. Signed axis choices only change a single
    subset sum of the six fivefold products; dedup before making weights.
    Degeneracies using <=5 distinct care coordinates are granted every
    even quintic coefficient, including bias and repeated inputs.
    """
    g,target,binary,_,_ = lower_module(bits,x,y)
    a,inv,_,_ = module_geometry(bits,x,y)
    for col in small_translation_columns(64,a,x,y,inv,g):
        g.insert(col)
    if any(set(d)!=set(g.rows[0]) for d in g.rows):
        raise ValueError('six-count quotient is not a free summand')
    project = g.quotient()
    need = project(target)
    full = (1<<len(bits))-1
    by_word = {min(w,w^full):j for j,w in reversed(tuple(enumerate(binary))) if w not in (0,full)}
    cols = tuple(by_word)
    fifth = {}
    bank = {ZERO32:None}

    def project_word(w):
        if w not in fifth:
            fifth[w] = project((w,0,0,0,0))
        return fifth[w]

    for support in combinations(cols,5):
        w = full
        for u in support:
            w &= u
        p = project_word(w)
        if p == ZERO32:
            continue
        axes = tuple(by_word[u] for u in support)
        for k,sig in enumerate(multiples(add32(p,p))):
            bank.setdefault(sig,('relaxed_five',axes,k))

    stop = time.monotonic()+seconds
    shapes = set()
    n = active = 0
    complete = True
    for support in combinations(cols,6):
        n += 1
        if n%512==0 and (time.monotonic()>=stop or len(bank)>32768):
            complete = False
            break
        prefix = [full]
        for u in support:
            prefix.append(prefix[-1]&u)
        v = project_word(prefix[-1])
        suff = full
        terms = []
        for j in range(5,-1,-1):
            terms.append(project_word(prefix[j]&suff))
            suff &= support[j]
        terms = terms[::-1]
        active += v!=ZERO32 or any(p!=ZERO32 for p in terms)
        key = (v,tuple(sorted(p for p in terms if p!=ZERO32)))
        if key in shapes:
            continue
        shapes.add(key)
        sub = {ZERO32:0}
        total = ZERO32
        for j,t in enumerate(terms):
            total = add32(total,t)
            if t!=ZERO32:
                for p,mask in tuple(sub.items()):
                    sub.setdefault(add32(p,t),mask|(1<<j))
        axes = tuple(by_word[u] for u in support)
        poles = sum((binary[j]!=u)<<i for i,(j,u) in enumerate(zip(axes,support)))
        for f,mask in sub.items():
            lo,hi = six_counter_columns(v,total,f)
            hi_weights = multiples(hi)
            for l,p in enumerate(multiples(lo)):
                for h,q in enumerate(hi_weights):
                    bank.setdefault(add32(p,q),('six',axes,mask^poles,l,h))

    one = bank.get(need)
    two = None
    if need not in bank:
        for v,left in bank.items():
            right = bank.get(add32(need,neg32(v)))
            if right is not None:
                two = (left,right)
                break
    return dict(local_coordinate_classes=len(cols),six_supports_visited=n,active_supports=active,
                distinct_high_shapes=len(shapes),signature_bank=len(bank),complete=complete,
                quotient_ranks=g.ranks(),target_is_free=need==ZERO32,
                one_counter=one,two_counters=two)


def six_counter_limits(source,seconds):
    chart = certified_chart(source)
    records = []
    for phase,address in ((0,1),(0,3),(11,1),(11,3)):
        bits,x,y,_,_,ad = phase_section(chart,source,phase)
        idx = np.flatnonzero(ad==address)
        row = six_counter_join(bits[idx],x[idx],y[idx],seconds)
        row.update(phase=phase,address=address)
        records.append(row)
        print('SIX',row,flush=True)
    return dict(source_fingerprint=inverse_leaf_fingerprint(source),records=records,
                scope='One-address relaxation for up to two signed ordinary six-input parallel counters on retained coordinates. Affine shifts by multiples of 64 and arbitrary quartic readouts free. Allows arbitrary even quintics for degenerate local supports. A match is not a global lift.')


def six_reused_outputs(source,seconds):
    """Use an old low output to expose a new high output with one bit."""
    chart = certified_chart(source)
    records = []
    for phase in (0,11):
        bits,x,y,_,_,ad = phase_section(chart,source,phase)
        support,tally = supports_reusing_low_output(bits,seconds,6)
        high = {}
        for axes,options in support.items():
            window = bits[:,axes]
            for coeff,j,_ in options:
                # For six ports, the polarity->linear Gauss map of e2
                # over F2 is its own inverse. Constant folded into j.
                mask = coeff^(63 if coeff.bit_count()%2 else 0)
                score = (window^[(mask>>k)&1 for k in range(6)]).sum(axis=1)
                low = score>>1&1
                if not (np.array_equal(low,bits[:,j]) or np.array_equal(low,1-bits[:,j])):
                    raise AssertionError('signed six-count did not replay the old low port')
                high.setdefault(pack(score>>2),(axes,mask,j,not np.array_equal(low,bits[:,j])))
        limits = []
        for address in (3,1,0,2,4,5,6,7):
            idx = np.flatnonzero(ad==address)
            b,x2,y2 = bits[idx],x[idx],y[idx]
            g,target,_,_,_ = lower_module(b,x2,y2)
            a,inv,_,_ = module_geometry(b,x2,y2)
            for col in small_translation_columns(64,a,x2,y2,inv,g):
                g.insert(col)
            proj = g.quotient()
            ranks = g.ranks()
            independent = set()
            for axes,mask,_,_ in high.values():
                w = (b[:,axes]^[(mask>>k)&1 for k in range(6)]).sum(axis=1)>>2
                code = proj(planes32(w))
                if code!=ZERO32 and code not in independent:
                    independent.add(code)
                    g.insert(code)
            possible = g.solve(target)[1] is not None
            limits.append(dict(address=address,nonzero_high_signatures=len(independent),
                               base_ranks=ranks,extended_ranks=g.ranks(),member=possible))
            if not possible:
                break
        row = dict(phase=phase,coverage=tally,reusable_supports=len(support),
                   distinct_high_outputs=len(high),limits=limits,
                   sample_counts=list(high.values())[:8])
        print('SIX REUSE',row,flush=True)
        records.append(row)
    return dict(source_fingerprint=inverse_leaf_fingerprint(source),records=records,
                scope='All ordinary six-input counters with a globally reused low output. Membership allows arbitrarily many high outputs and whole quartic plus translation relaxation, so only an exhaustive negative is decisive.')


class Mod128Basis(Mod32Basis):
    _width = 7


def weighted_reuse_bound(source,six_receipt,seconds):
    """Allow arbitrarily many even input weights, and at most six odd ones."""
    chart = certified_chart(source)
    prior = json.loads(six_receipt.read_bytes())
    digest = inverse_leaf_fingerprint(source)
    if prior['source_fingerprint']!=digest or {r['phase'] for r in prior['records']}!={0,11}:
        raise ValueError('expected the exhaustive signed-six support receipt of this chart')
    out = []
    for r in prior['records']:
        bits,x,y,_,_,addr = phase_section(chart,source,r['phase'])
        expected = dict(examined=comb(bits.shape[1],6),affine_quadratic_signature=0,complete=True)
        if r['coverage']!=expected:
            raise ValueError('six-odd supports have not all been eliminated')
        eligible = []
        _,tally = supports_reusing_low_output(bits,seconds,affine_supports=eligible)
        trials = []
        for address in (3,1,0,2,4,5,6,7):
            idx = np.flatnonzero(addr==address)
            b,x2,y2 = bits[idx],x[idx],y[idx]
            g,target,cols,monomials,_ = lower_module(b,x2,y2)
            # Clearing the denominator 4 produces an integer quartic.
            # Prove cancellation of 4 in the quotient both exactly and
            # locally: the integer quartics span a free direct summand
            # modulo 128, not just modulo 32.
            poly = Mod128Basis()
            for words in monomials:
                for w in words:
                    poly.insert((w,0,0,0,0,0,0))
            if any(set(d)!=set(poly.rows[0]) for d in poly.rows):
                raise ValueError('quartic quotient not saturated for cancelling 4')
            a,inv,_,_ = module_geometry(b,x2,y2)
            for col in small_translation_columns(64,a,x2,y2,inv,g):
                g.insert(col)
            project = g.quotient()
            codes = set()
            for axes in eligible:
                v = (1<<len(b))-1
                for j in axes:
                    v &= cols[j]
                z = project((0,0,v,0,0))
                if z!=ZERO32 and z not in codes:
                    codes.add(z)
                    g.insert(z)
            possible = g.solve(target)[1] is not None
            trials.append(dict(address=address,saturated_quartic_ranks=poly.ranks(),
                               five_odd_nonzero_projections=len(codes),member=possible))
            if not possible:
                break
        result = dict(phase=r['phase'],five_odd_census=tally,six_odd_census=expected,addresses=trials)
        out.append(result)
        print('WEIGHTED REUSE', result, flush=True)
    return dict(source_fingerprint=digest,source_six_census=six_receipt.as_posix(),records=out,
                scope='Any number of parallel affine counters taking values in [0,7] on care rows, each with at most six odd weights and a lower bit equal to an integer-affine readout of the retained coordinates. Arbitrarily many even weights and arbitrary offsets. Free quartics and shifts by multiples of 64.')


def odd_support_master(bits,minimum):
    """SAT on the exact GF2 equations for affine exposure of the second bit."""
    from pycryptosat import Solver
    from pysat.card import CardEnc, EncType

    cols = tuple(map(pack,bits.T))
    n = len(cols)
    free = BinarySpan(((1<<len(bits))-1,*cols))
    edges = tuple(combinations(range(n),2))
    words = tuple(free.reduce(cols[i]&cols[j])[0] for i,j in edges)
    echelon = BinarySpan(words)
    f = Solver(threads=1)
    for k,(i,j) in enumerate(edges,n+1):
        f.add_clause([-k,i+1]); f.add_clause([-k,j+1]); f.add_clause([k,-i-1,-j-1])
    equations = {}
    for k,v in enumerate(words,n+1):
        rem,code = echelon.reduce(v)
        if rem:
            raise AssertionError('inexact binary projection')
        for i in range(len(edges)):
            if code>>i&1:
                equations.setdefault(i,[]).append(k)
    for row in equations.values():
        f.add_xor_clause(row,False)
    for clause in CardEnc.atleast(lits=list(range(1,n+1)),bound=minimum,top_id=n+len(edges),
                                  encoding=EncType.seqcounter).clauses:
        f.add_clause(clause)
    return f,edges,words,len(equations)


def broader_weighted_supports(source,seconds):
    """Generate genuine larger affine-support candidates, not QUBO guesses."""
    chart = certified_chart(source)
    out = []
    for phase in (0,11):
        bits,x,y,_,_,addr = phase_section(chart,source,phase)
        f,edges,words,rank = odd_support_master(bits,7)
        idx = np.flatnonzero(addr==3)
        b,x,y = bits[idx],x[idx],y[idx]
        g,target,_,monomials,_ = lower_module(b,x,y)
        a,inv,_,_ = module_geometry(b,x,y)
        for col in small_translation_columns(64,a,x,y,inv,g):
            g.insert(col)
        poly = Mod128Basis()
        for degree in monomials:
            for w in degree:
                poly.insert((w,0,0,0,0,0,0))
        if any(set(d)!=set(poly.rows[0]) for d in poly.rows):
            raise ValueError('quartic quotient not saturated for cancelling 4')
        project = poly.quotient()
        n = count = 0
        open_states = []
        hist = Counter()
        stop = time.monotonic()+seconds
        complete = False
        while n<5000 and (left:=stop-time.monotonic())>0:
            sat,sol = f.solve(time_limit=max(left,0.001))
            if sat is not True:
                complete = sat is False
                break
            mask = sum(bool(sol[i+1])<<i for i in range(bits.shape[1]))
            axes = tuple(i for i in range(bits.shape[1]) if mask>>i&1)
            w = 0
            for (i,j),c in zip(edges,words):
                if mask>>i&1 and mask>>j&1:
                    w ^= c
            if w or len(axes)<7:
                raise AssertionError('master witness failed exact affine check')
            remainder = project((pack(b[:,axes].sum(axis=1)%2),0,0,0,0,0,0))
            if remainder[0] or remainder[1]:
                raise AssertionError('Boolean parity polynomial did not divide by four')
            col = remainder[2:]
            if g.insert(col):
                count += 1
                open_states.append((axes,[v.bit_count() for v in col]))
            n += 1
            hist[len(axes)] += 1
            if g.solve(target)[1] is not None:
                break
            f.add_clause([-(i+1) if mask>>i&1 else i+1 for i in range(bits.shape[1])])
        row = dict(phase=phase,affine_supports_at_least_7=n,histogram=dict(hist),sat_equations=rank,
                   complete=complete,new_module_generators=count,generators=open_states,
                   member=g.solve(target)[1] is not None,quartic_ranks=poly.ranks())
        out.append(row)
        print('BROADER ODD SUPPORTS',row,flush=True)
    return dict(source_fingerprint=inverse_leaf_fingerprint(source),records=out,
                scope='A necessary global affine parity equation, then a one-address exact quotient. No range/decoder certificate from SAT support alone. A time limit is not infeasibility.')


def windows(filters,n,seconds):
    found = []
    failures = Counter()
    stop = time.monotonic()+seconds
    tested = 0
    complete = True
    for axes in combinations(range(n),5):
        tested += 1
        if tested%4096==0 and time.monotonic()>=stop:
            complete = False
            break
        i,j,k,l,m = axes
        mask = 255
        for address,(b,check,_) in filters:
            mask &= check(b[i]&b[j]&b[k]&b[l]&b[m])
            if not mask:
                failures[address] += 1
                break
        if mask:
            found.append((axes,mask))
            if len(found)>20000:
                complete = False
                break
    return found,dict(windows_visited=tested,complete=complete,eliminated_by_address=dict(failures))


def full_module(bits,x,y):
    a,inv,slope,target = module_geometry(bits,x,y)
    g = Mod32Basis()
    labels = []
    kernels = {}

    def add(col,label):
        g.insert(col)
        labels.append(label)

    for j,v in enumerate(a.T):
        add(planes32(v),('phase',j))
        add(planes32(slope*v),('shear',j))
    # Here the actual affine translations obey their fiber guard.
    for d in (256,512,1024,2048):
        cols,kernels[d],_ = tangent_word(dict(B=bits,L=x,R=y,modulus=4096),d,bits=5)
        for j,v in enumerate(cols):
            add(v,('shift',d,j))
    return g,a,slope,target,labels,kernels


def fit_windows(bits,x,y,winners,limit):
    base,a,slope,target,labels,kernels = full_module(bits,x,y)
    checked = 0
    for axes,mask in winners:
        # Complementing every literal merely complements/rephases the
        # low-two-digit chart up to its constant width 5. Still enumerate
        # all polarities in this bounded exact follow-up.
        for polarity in range(32):
            s = (bits[:,axes]^[(polarity>>i)&1 for i in range(5)]).sum(axis=1)
            L,H = s>>1&1,s>>2
            trial = copy(base)
            trial.rows = tuple(row.copy() for row in base.rows)
            for col in (L,H,L*slope,H*slope):
                trial.insert(planes32(col))
            checked += 1
            w = trial.solve(target)[1]
            if w is not None:
                ls,rs = x.copy(),y.copy()
                readouts = np.column_stack((a,L,H))
                recipe = []
                for j,label in enumerate([*labels,('phase',a.shape[1]),('phase',a.shape[1]+1),
                                           ('shear',a.shape[1]),('shear',a.shape[1]+1)]):
                    v = sum((z>>j&1)<<k for k,z in enumerate(w))
                    if not v:
                        continue
                    kind,*ind = label
                    if kind=='shift':
                        d,k = ind
                        f,h = np.split(kernels[d][:,k],2)
                        ls -= d*v*(a@f)
                        rs -= d*v*(a@h)
                    elif kind=='shear':
                        ls += 4096*v*readouts[:,ind[0]]
                        rs -= 4096*v*readouts[:,ind[0]]
                    else:
                        rs += 4096*v*readouts[:,ind[0]]
                    recipe.append((label,v))
                ls %= 131072
                rs %= 131072
                if np.any(ls*rs%131072!=1):
                    raise AssertionError('full affine count witness failed product replay')
                result = replay(4096,ls,rs,bits)
                if result['status']!='verified':
                    raise AssertionError('successful correction lost its orbit')
                return dict(checked=checked,axes=axes,polarity=polarity,coefficients=recipe,
                            orbit=result,variables=bits.shape[1]+2+result['orbit_coordinates'],
                            materialized_qubo=False)
            if checked>=limit:
                return dict(checked=checked,complete_followup=False,match=None)
    return dict(checked=checked,complete_followup=True,match=None)


def probe(source,phase,seconds,limit):
    chart = certified_chart(source)
    bits,x,y,axes,flags,addresses = phase_section(chart,source,phase)
    filters = []
    for address in (1,0,2,3,4,5,6,7):
        idx = np.flatnonzero(addresses==address)
        filt = address_filter(bits[idx],x[idx],y[idx])
        filters.append((address,filt))
        print('ADDRESS',address,filt[2],flush=True)
    choices,tally = windows(filters,bits.shape[1],seconds)
    detail = fit_windows(bits,x,y,choices,limit) if choices else None
    return dict(source_fingerprint=inverse_leaf_fingerprint(source),frozen_phase=phase,addresses=axes,
                address_complements=flags,scope='One signed unit-weight five-input two-output count on the frozen chart; exhaustive only when join and follow-up both complete.',
                projections={ad:f[2] for ad,f in filters},sparse_window_filter=tally,
                passing_count_supports=choices,full_followup=detail)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--phase',type=int,default=0,choices=range(16))
    p.add_argument('--seconds',type=int,default=25,choices=range(1,36))
    p.add_argument('--followup',type=int,default=256,choices=range(1,513))
    p.add_argument('--local-block-limits',action='store_true')
    p.add_argument('--low-translations',action='store_true')
    p.add_argument('--reuse-low',action='store_true')
    p.add_argument('--six-count',action='store_true')
    p.add_argument('--reuse-six',action='store_true')
    p.add_argument('--weighted-reuse-six-receipt',type=Path)
    p.add_argument('--broader-odd-supports',action='store_true')
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh mixed-plane receipt required')
    source = next(r for r in json.loads(SHARED_CATALOG.read_bytes())['entries'] if r['modulus']==65536)
    summary_modes = (a.low_translations,a.local_block_limits,a.reuse_low,a.six_count,a.reuse_six,
                     a.weighted_reuse_six_receipt is not None,a.broader_odd_supports)
    if sum(summary_modes)>1:
        p.error('choose one analysis mode')
    out = (old_output_reuse(source,min(a.seconds,30)) if a.reuse_low else
           broader_weighted_supports(source,min(a.seconds,22)) if a.broader_odd_supports else
           weighted_reuse_bound(source,a.weighted_reuse_six_receipt,min(a.seconds,30)) if a.weighted_reuse_six_receipt else
           six_reused_outputs(source,min(a.seconds,30)) if a.reuse_six else
           six_counter_limits(source,min(a.seconds,24)) if a.six_count else
           local_low_translation_limits(source) if a.low_translations else
           local_block_limits(source) if a.local_block_limits else probe(source,a.phase,a.seconds,a.followup))
    atomic_json(a.output,out)
    if not any(summary_modes):
        print(out['sparse_window_filter'],len(out['passing_count_supports']),out['full_followup'],flush=True)


if __name__=='__main__':
    main()
