"""Locate and verify the one conditional free-orbit term for four high bits."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.four_bit_tangent_module import selected_low_orbit_words
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def orbit_fix(x):
    """The unique Boolean chi with x**-2 == 1+8*chi mod 16 for odd x."""
    u=np.asarray(x,dtype=np.int64)%8
    if np.any((u&1)==0):raise ValueError('the orbit derivative requires odd x')
    return ((u>>1)^(u>>2))&1


def affine_chi(B,chi):
    """Find short exact integer-affine readouts, including signed XOR covers."""
    n=B.shape[1];full=(1<<len(B))-1;target=pack(chi);V=list(map(pack,B.T))
    bits={v:(i,False) for i,v in enumerate(V)}
    for i,v in enumerate(V):bits.setdefault(full^v,(i,True))
    if target in bits:
        i,s=bits[target]
        return dict(offset=int(s),terms=[(i,1-2*int(s))]),'signed_input'
    for i,j in combinations(range(n),2):
        if (V[i]^V[j]) not in (target,full^target):continue
        neg=(V[i]^V[j])!=target; word=V[i]&V[j]
        if word in bits:
            k,s=bits[word];sg=1-2*int(neg)
            return dict(offset=int(neg)-2*sg*int(s),terms=[(i,sg),(j,sg),(k,-2*sg*(1-2*int(s)))]), 'xor_with_existing_product'
    # An exact signed conjunction of disjoint literals is their integer sum.
    for i,j in combinations(range(n),2):
        for p in range(4):
            a=V[i]^(full if p&1 else 0);b=V[j]^(full if p&2 else 0)
            if a&b==0 and (a|b)==target:
                return dict(offset=p.bit_count(),terms=[(i,1 if p&1==0 else -1),(j,1 if p&2==0 else -1)]),'disjoint_signed_sum'
            if (a|b)==full and (a&b)==target:
                return dict(offset=p.bit_count()-1,terms=[(i,1 if p&1==0 else -1),(j,1 if p&2==0 else -1)]),'covering_signed_sum'
    return None,None


def xor_chi(B,chi):
    """Exact two-wire derivative; its controlled value costs two count states."""
    n=B.shape[1];target=pack(chi);full=(1<<len(B))-1;cols=list(map(pack,B.T))
    for a,b in combinations(range(n),2):
        value=cols[a]^cols[b]
        if value in (target,full^target):
            return dict(axes=(a,b),complement=value!=target)
    return None


def verify_orbit(M,L,R):
    """Exhaustive inverse pairs for the corrected four-bit free orbit."""
    if M<16 or M%16 or M&(M-1):raise ValueError('reviewed dyadic parent modulus')
    if np.any((L*R)%M!=1) or sorted(map(int,L%M))!=list(range(1,M,2)):
        raise ValueError('complete low inverse chart required')
    N=16*M;x=L%N
    inv=np.asarray([pow(int(a),-1,16) for a in x],dtype=np.int64)
    delta=(-inv*((L*R-1)//M))%16
    y=(R+M*delta)%N
    chi=orbit_fix(x);bad=0;seen=[]
    for t in range(16):
        u=(x+M*t)%N; raw=y-M*t
        bad+=int(np.count_nonzero((u*raw)%N!=1))
        v=(raw+8*M*chi*(t&1))%N
        if np.any(u*v%N!=1):raise AssertionError('conditional four-bit orbit failed')
        seen.extend(map(int,u))
    if sorted(seen)!=list(range(1,N,2)):raise AssertionError('four-bit orbit lost coverage')
    return delta,chi,dict(verified_pairs=len(seen),uncorrected_signed_orbit_failures=bad)


def verify_selected_orbit(modulus, left, right, columns, derivative):
    """Check the five-digit orbit by direct replay of both affine decoders."""
    if not 16 <= modulus <= 16384 or modulus & (modulus-1):
        raise ValueError('bounded dyadic parent modulus required')
    child = 16 * modulus
    x = left % child
    if np.any((left*right-1) % modulus):
        raise ValueError('expected a valid low inverse pair before the high orbit')
    y = (right - modulus * ((left*right-1)//modulus) *
         np.asarray([pow(int(a), -1, 16) for a in left], dtype=np.int64)) % child
    if np.any(x*y % child != 1):
        raise ValueError('initial high correction failed')
    i, j = derivative['axes']
    flip = derivative['complement']
    words = np.empty((2, 2, 16), dtype=np.int64)
    for a in (0, 1):
        for b in (0, 1):
            words[a, b] = tuple(selected_low_orbit_words(a, b, complement=flip))
    a, b = columns[:, i], columns[:, j]
    if not np.array_equal(a ^ b ^ flip, orbit_fix(x)):
        raise ValueError('selector lost its derivative identity')
    zero_words = words[a, b]
    u = zero_words & 1
    t = u + (zero_words >> 1 & 1) + 2*(zero_words >> 2)
    out_l = (x[:, None] + modulus*t) % child
    out_r = (y[:, None] + modulus*(-t + 8*(u-a[:, None]))) % child
    if (np.any(out_l*out_r % child != 1)
            or not np.array_equal(np.sort(out_l.ravel()), np.arange(1, child, 2))):
        raise ValueError('new high orbit lost a unit or inverse pair')
    return dict(unit_pairs=int(out_l.size), high_orbit_bits=5, extra_orbit_bits=1)


def run(catalog,output):
    if output.exists():raise ValueError('new orbit results required')
    data=json.loads(catalog.read_bytes());results=[]
    for p in data['entries']:
        M=p['modulus']
        if M not in (4096,8192,16384) or p['target']!=1:continue
        c=certified_chart(p);L,R,B=(c[k] for k in ('L','R','B'))
        delta,chi,proof=verify_orbit(M,L,R)
        desc,kind=affine_chi(B,chi);xor=xor_chi(B,chi)
        if desc:
            w=desc['offset']+sum(k*B[:,i] for i,k in desc['terms'])
            if not np.array_equal(w,chi):raise AssertionError('affine derivative proposal failed')
        dims=dict(parent_modulus=M,child_modulus=16*M,parent_variables=p['variables'],
            parent_fingerprint=inverse_leaf_fingerprint(p),
            derivative_readout_kind=kind,exact_affine_derivative=desc,
            chi_one_rows=int(chi.sum()),correction_digit_census=np.bincount(delta,minlength=16).tolist(),
            raw_correction_compiled=False,
            orbit_product_can_use_one_count_state=desc is not None,exact_xor_derivative=xor,**proof)
        dims['orbit_product_states_upper_bound']=1 if (desc or xor) else None
        if xor:
            dims['selected_low_orbit']=verify_selected_orbit(M,L,R,B,xor)
        if dims['orbit_product_states_upper_bound'] is not None and M==8192:
            dims['correction_cells_available_at_51_variables']=51-p['variables']-4-dims['orbit_product_states_upper_bound']
        results.append(dims);print(json.dumps(dims),flush=True)
    atomic_json(output,dict(records=results))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.catalog,a.output)
