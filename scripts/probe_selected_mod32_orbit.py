"""Replay the solver-free mod-32 orbit on certified dyadic parent charts."""

import argparse
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np

from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.five_bit_tangent_orbit import compact_orbit_layout, compact_orbit_words, orbit_layout, orbit_words
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def local_controls(complement_b=False, complement_c=False, *, reuse_majority=False, complement_majority=False):
    flags = dict(complement_b=complement_b, complement_c=complement_c)
    n,left = (11,4) if reuse_majority else (12,3)
    layout = (compact_orbit_layout(complement_majority=complement_majority,**flags)
              if reuse_majority else orbit_layout(**flags))
    q = layout['coefficients']
    c, linear, edges = _zero_auxiliary_terms(q,n)
    biases = [2*h+sum(w for ij,w in edges.items() if i in ij) for i,h in enumerate(linear)]
    t, f = [], []
    outputs = n-left
    for a,b,c2 in product((0,1),repeat=3):
        d = (a^b^complement_b)+2*(a^c2^complement_c)
        old = (a,b,c2)
        if reuse_majority:
            old += (int(a+(b^complement_b)+(c2^complement_c)>=2)^complement_majority,)
        expected = set((compact_orbit_words if reuse_majority else orbit_words)(a,b,c2,**flags))
        ts, fs = [], []
        inputs = (0,1) if reuse_majority else (0,)
        for w,u in product(inputs,range(1<<outputs)):
            promise = not reuse_majority or w==old[-1]
            bits = (*(old[:3]+(w,) if reuse_majority else old),*(u>>i&1 for i in range(outputs)))
            energy = c+sum(h*v for h,v in zip(linear,bits))+sum(
                w*bits[i]*bits[j] for (i,j),w in edges.items() if w)
            if energy < 0 or promise and (energy==0) != (u in expected):
                raise ValueError('integer selector energy failed native cube replay')
            if promise and energy == 0:
                read = [off+sum(w*v for w,v in zip(ws,bits)) for off,ws in
                        (layout['phase'],layout['correction'])]
                if (read[1]-d*read[0])%4:
                    raise ValueError('incorrect affine correction for a legal selector word')
                ts.append(read[0])
                fs.append(read[1])
        if sorted(v%32 for v in ts)!=list(range(32)):
            raise ValueError('expected exactly one word per orbit phase')
        t.append(ts)
        f.append(fs)
    cap = max(map(abs,q))
    if any(biases) or cap > (12 if reuse_majority else 2):
        raise ValueError('orbit lost its field-neutral bounded-coefficient representation')
    return np.asarray(t,dtype=np.int64),np.asarray(f,dtype=np.int64),dict(
        local_cube_rows=1<<n,maxQ=cap,max_abs_h=0,max_abs_J=max(map(abs,edges.values()))/4,
        couplers=sum(bool(j) for j in edges.values()),orbit_coordinates=outputs,extra_coordinates=outputs-5)


def find_address(bits, slopes):
    """Find the two literal XORs sharing an anchor, up to complements."""
    cols = list(map(pack,bits.T))
    targets = [pack(slopes >> i & 1) for i in range(2)]
    full = (1 << len(bits))-1
    options = []
    for goal in targets:
        options.append([(i,j,cols[i]^cols[j]!=goal) for i,j in combinations(range(len(cols)),2)
                        if cols[i]^cols[j] in (goal,full^goal)])
    for i,j,fb in options[0]:
        for k,l,fc in options[1]:
            shared = set((i,j)) & set((k,l))
            if len(shared)==1:
                a = shared.pop()
                return (a,j if i==a else i,l if k==a else k),dict(complement_b=fb,complement_c=fc)
    return None,None


def replay(m,left,right,bits,*,prefer_compact=True):
    if not 32<=m<=16384 or m & (m-1) or np.any((left*right-1)%m):
        raise ValueError('expected exact bounded dyadic inverse chart')
    inv32 = np.array([pow(int(x),-1,32) for x in left],dtype=np.int64)
    slopes = (inv32**2%32-1)//8
    axes, flags = find_address(bits,slopes)
    if axes is None:
        return dict(status='no_shared_anchor_address')
    a,b,c = bits[:,axes].T
    if not np.array_equal((a^b^flags['complement_b'])+2*(a^c^flags['complement_c']),slopes):
        raise AssertionError('slope address failed verification')
    majority = (a+(b^flags['complement_b'])+(c^flags['complement_c'])>=2)
    known = None
    if prefer_compact:
        for i,col in enumerate(bits.T):
            if i not in axes and (np.array_equal(col,majority) or np.array_equal(1-col,majority)):
                known = (i,not np.array_equal(col,majority))
                break
    t,f,metrics = local_controls(**flags,reuse_majority=known is not None,
                                complement_majority=known[1] if known is not None else False)
    n = 32*m
    base_correction = -(left*right-1)//m*inv32 % 32
    L = left % n
    R = (right+m*base_correction) % n
    if np.any(L*R%n != 1):
        raise ValueError('row-wise base correction failed')
    address = 4*a+2*b+c
    x = (L[:,None]+m*t[address]) % n
    y = (R[:,None]-m*(t[address]+8*f[address])) % n
    if (np.any(x*y % n != 1) or not np.array_equal(np.sort(x.ravel()),np.arange(1,n,2))):
        raise ValueError('high orbit lost a unit pair or some phase')
    return dict(status='verified', parent_modulus=m, modulus=n, axes=axes, address_complements=flags,
                reused_majority_port=known,
                unit_pairs=int(x.size), base_correction_compiled=False, **metrics)


def low_phase_coverage(columns_count):
    """All low phase maps, with the last three binary positions left free."""
    if columns_count not in (3,4):
        raise ValueError('bounded orbit census needs three or four lower digits')
    columns = [(a,b) for a,b in product(range(4),repeat=2)
               if (a or b) and (a,b)<=((-a)%4,(-b)%4)]
    tested = 0
    covering = []
    for cols in combinations_with_replacement(columns,columns_count):
        tested += 1
        code = [tuple(sum(z*x[i] for z,x in zip(bits,cols))%4 for i in (0,1))
                for bits in product((0,1),repeat=columns_count)]
        hits = [tuple(r for r in range(4) if {t for t,v in code if (v-d*t)%4==r}==set(range(4)))
                for d in range(4)]
        if all(hits):
            covering.append((cols,hits))
    return dict(low_coordinates=columns_count, examined=tested, arithmetic_covering_charts=covering)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path)
    p.add_argument('--catalog', type=Path, default=SHARED_CATALOG)
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh orbit receipt required')
    rows = []
    for leaf in json.loads(a.catalog.read_bytes())['entries']:
        m = leaf['modulus']
        if m not in (1024,2048,4096,8192,16384):
            continue
        chart = certified_chart(leaf)
        record = replay(m,chart['L'],chart['R'],chart['B'])
        rows.append(dict(record,parent_variables=leaf['variables'],parent_fingerprint=inverse_leaf_fingerprint(leaf)))
        print(rows[-1],flush=True)
    arithmetic = [low_phase_coverage(n) for n in (3,4)]
    atomic_json(a.output,dict(records=rows,low_phase_census=arithmetic,catalog_modified=False))


if __name__ == '__main__':
    main()
