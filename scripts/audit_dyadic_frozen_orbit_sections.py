"""Exact obstructions to recycling the phase ports of a certified dyadic tower."""

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

import numpy as np

from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.dyadic_tangent_lift import FORMAT,kernel_mod_power_two
from compiler.five_bit_tangent_module import Mod32Basis,planes32
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_selected_mod32_orbit import find_address


def retained_axes(point,root_modulus):
    """Strip exactly the free high port of each verified one-bit lift."""
    slots = []
    node = point
    while node['modulus']!=root_modulus:
        link = node['affine_port_lift']
        if link.get('format')!=FORMAT or link['parent']['modulus']*2!=node['modulus']:
            raise ValueError('reviewed sequence of one-bit tangent lifts required')
        slots.append(node['variables']-1)
        node = link['parent']
    return tuple(sorted(slots)),node


def large_tangent_columns(m,d,affine,x,y,inv32):
    """Complete rowwise-preserving tangent generators, relaxing fiber equality."""
    if d*d<16*m or m%d or not 2<=m//d<=16 or d%32:
        raise ValueError('reviewed five-bit tangent translation scale required')
    t = m//d
    rows = np.c_[y[:,None]*affine,x[:,None]*affine] % t
    kernel,_ = kernel_mod_power_two(rows,t,output_multiplier=32)
    left,right = np.split(kernel,2,axis=0)
    f,g = affine@left,affine@right
    delta = y[:,None]*f+x[:,None]*g
    if np.any(delta%t) or np.any((f-g)&1):
        raise AssertionError('failed original relaxed congruence')
    phase = (delta//t+(16*(f&1) if d*d==16*m else 0))*inv32[:,None]%32
    if np.any(((x[:,None]+d*f)*(y[:,None]+d*g-m*phase)-x[:,None]*y[:,None])%(32*m)):
        raise AssertionError('relaxed generator failed direct finite product replay')
    return tuple(planes32(col) for col in phase.T)


def obstruction(columns,target):
    """Return an integer row trade, independently checked on every column."""
    span = BinarySpan(tuple(columns))
    rem,_ = span.reduce(target)
    if not rem:
        return dict(member=True,rank=len(span.basis),dual_rows=None)
    w = 1 << (rem.bit_length()-1)
    for j in sorted(span.basis):
        if (w&span.basis[j][0]).bit_count()&1:
            w ^= 1 << j
    if any((w&v).bit_count()&1 for v in columns) or not (w&target).bit_count()&1:
        raise AssertionError('exact dual row trade does not separate')
    return dict(member=False,rank=len(span.basis),residual_weight=rem.bit_count(),
                dual_rows=[i for i in range(w.bit_length()) if w>>i&1])


def degree_profile(columns,affine_high,target,rows,maximum=7):
    """Exact filtered polynomial span, without enumerating all monomials."""
    unit = (1<<rows)-1
    old = BinarySpan((unit,))
    out = []
    for degree in range(maximum+1):
        polys = [v for v,_ in old.basis.values()]
        certificate = obstruction([*affine_high,*polys],target)
        out.append(dict(degree=degree,polynomial_rank=len(polys),**certificate))
        if certificate['member'] or degree==maximum or len(polys)==rows:
            break
        # Multiplication by each physical digit is GF(2)-linear on row
        # words. Old basis columns (not the free decoder shifts) generate
        # precisely the new monomials when multiplied by those digits.
        nxt = BinarySpan([*polys,*(a&b for a in polys for b in columns)])
        if len(nxt.basis)==len(old.basis):
            break
        old = nxt
    return out


def test_context(m,x,y,bits):
    """Allow all decoder adjustments and successive degrees of top-plane outputs."""
    inv = np.array([pow(int(z),-1,32) for z in x],dtype=np.int64)
    slope = (inv**2-1)%32
    if len(set(map(int,slope)))!=1 or np.any((x*y-1)%(16*m)):
        raise ValueError('constant derivative and known 16M inverse section required')
    target = (-inv*((x*y-1)//m))%32
    if np.any(target%16):
        raise AssertionError('missing correction must be in the very top plane')
    affine = np.c_[np.ones(len(x),dtype=np.int64),bits]
    free = Mod32Basis()
    for i in affine.T:
        free.insert(planes32(i))
        free.insert(planes32(slope*i))
    for d in (256,512,1024,2048):
        for col in large_tangent_columns(m,d,affine,x,y,inv):
            free.insert(col)
    for d in range(4):
        for col,_ in free.rows[d].values():
            # Pure high-plane membership can use only generators in the
            # last valuation row; every earlier pivot is independent.
            if any(col[:d]):
                raise AssertionError('incorrect quotient valuation')
    affine_high = [v[-1] for v,_ in free.rows[-1].values()]
    columns = tuple(map(pack,bits.T))
    profile = degree_profile(columns,affine_high,pack(target>>4),len(x))
    return dict(rows=len(x),ranks=free.ranks(),degree_filtration=profile,
                least_degree=next((r['degree'] for r in profile if r['member']),None))


def probe(point,address=0):
    if point['modulus']!=65536 or point['variables']!=48 or not 0<=address<8:
        raise ValueError('verified 48-variable four-step tower required')
    m = 4096
    frozen,root = retained_axes(point,m)
    values = certified_chart(point)
    B = values['B']
    l,r = (values[s]%point['modulus'] for s in ('L','R'))
    slopes = (np.array([pow(int(x),-2,32) for x in l])-1)//8
    axes,signs = find_address(B,slopes)
    if not axes or set(axes)&set(frozen):
        raise ValueError('expected a shared address in retained coordinates')
    code = B[:,axes]@np.array([1,2,4])
    phase = B[:,frozen]@np.array([1,2,4,8])
    kept = [i for i in range(point['variables']) if i not in frozen]
    records = []
    control = []
    for k in range(16):
        ab = np.flatnonzero(phase==k)
        if sorted(map(int,l[ab]%m))!=list(range(1,m,2)):
            raise AssertionError('a fixed phase section loses low residues')
        block = ab[code[ab]==address]
        if len(block)!=m//16 or len(set(l[block]%16))!=1:
            raise AssertionError('address is not exactly a low residue class')
        control.append(int(l[block[0]]%16))
        row = test_context(m,l[block],r[block],B[np.ix_(block,kept)])
        records.append(dict(phase=k,**row))
        print('PHASE',k,'least degree',row['least_degree'],'ranks',[
            v['polynomial_rank'] for v in row['degree_filtration']],flush=True)
    if len(set(control))!=1:
        raise AssertionError('old phase choice changes the selected address fiber')
    return dict(source_fingerprint=inverse_leaf_fingerprint(point),root_fingerprint=inverse_leaf_fingerprint(root),
                child_modulus=32*m,frozen_axes=frozen,retained_coordinates=len(kept),verified_fixed_phase_sections=16,
                tested_address=address,address_axes=axes,address_complements=signs,selected_low_class=control[0],
                relaxed_fiber_equality_for_tangents=True,records=records,
                minimum_observed_degree=min((r['least_degree'] for r in records if r['least_degree'] is not None),default=None),
                scope='Per-address choice of frozen phases; free affine mod32 retunings, shifts D>=256, and polynomial readouts affecting only the top plane. Not a lower bound on different chart, phase policy, or lower-plane count cells.')


def one_selector_probe(point,address):
    """Replace one frozen phase by a signed, already paid low literal."""
    m = 4096
    frozen,root = retained_axes(point,m)
    values = certified_chart(point)
    B = values['B']
    l,r = (values[s]%point['modulus'] for s in ('L','R'))
    slopes = (np.array([pow(int(x),-2,32) for x in l])-1)//8
    axes,_ = find_address(B,slopes)
    kept = [i for i in range(point['variables']) if i not in frozen]
    code = B[:,axes]@np.array([1,2,4])
    phase = B[:,frozen]@np.array([1,2,4,8])
    selectors = []
    for i,col in enumerate(B[:,:root['variables']].T):
        mask = col.astype(bool)
        table = np.bincount(l[mask]%32,minlength=32)>0
        conflict = np.bincount(l[~mask]%32,minlength=32)>0
        if not (table&conflict).any() and len(set(map(int,col[code==address])))==2:
            selectors.append(i)
    if not selectors:
        raise ValueError('no reviewed literal that refines the failing address')
    records = []
    for i in selectors:
        for a in range(16):
            for j in range(4):
                b = a^(1<<j)
                selection = np.flatnonzero(phase==np.where(B[:,i],b,a))
                if sorted(map(int,l[selection]%m))!=list(range(1,m,2)):
                    raise AssertionError('periodic literal selection lost a low residue')
                block = selection[code[selection]==address]
                report = test_context(m,l[block],r[block],B[np.ix_(block,kept)])
                records.append(dict(selector=i,phase_zero=a,phase_one=b,least_degree=report['least_degree']))
        print('selector',i,'degrees',[rec['least_degree'] for rec in records if rec['selector']==i],flush=True)
    passing = [rec for rec in records if rec['least_degree'] is not None and rec['least_degree']<=4]
    for rec in passing[:4]:
        selection = np.flatnonzero(phase==np.where(B[:,rec['selector']],rec['phase_one'],rec['phase_zero']))
        rec['all_address_control'] = [test_context(m,l[sub],r[sub],B[np.ix_(sub,kept)])['least_degree']
                                      for i in range(8) for sub in [selection[code[selection]==i]]]
    return dict(source_fingerprint=inverse_leaf_fingerprint(point),tested_address=address,
                available_selectors=selectors,retained_coordinates=len(kept),
                scoped_quartic_candidates=passing,records=records,
                scope='One variable phase port, replaced by an existing literal determined by x modulo 32; the other phases are fixed. Membership is only a per-address degree-span condition, not a compact completion.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--address',type=int,default=0,choices=range(8))
    p.add_argument('--one-selector',action='store_true')
    args = p.parse_args()
    if args.output.exists():
        p.error('fresh proof receipt required')
    point = next(row for row in json.loads(SHARED_CATALOG.read_bytes())['entries'] if row['modulus']==65536)
    atomic_json(args.output,(one_selector_probe if args.one_selector else probe)(point,args.address))


if __name__=='__main__':
    main()
