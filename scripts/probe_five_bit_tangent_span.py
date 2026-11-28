"""Find exact affine/count correction words under the mod-32 orbit."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np

from compiler.bounded_next_carry_profile import certified_chart
from compiler.five_bit_tangent_module import Mod32Basis, planes32, ZERO32
from compiler.three_bit_tangent_module import tangent_word
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_selected_mod32_orbit import replay


def probe(parent):
    chart = dict(certified_chart(parent),modulus=parent['modulus'])
    m, b, left, right = (chart[k] for k in ('modulus','B','L','R'))
    if m not in (2048,4096) or b.shape[1]>24:
        raise ValueError('bounded five-bit correction geometry required')
    n = 32*m
    inv = np.array([pow(int(x),-1,32) for x in left],dtype=np.int64)
    slope = (inv**2%32-1)
    rhs = (-inv*((left*right-1)//m))%32
    source = planes32(rhs)
    affine = np.column_stack((np.ones(len(b),dtype=np.int64),b))
    basis = Mod32Basis()
    labels = []
    kernels = {}
    stages = []

    def add(col,label):
        basis.insert(col)
        labels.append(label)

    def stage(name):
        rest,w = basis.solve(source)
        stages.append(dict(name=name,ranks=basis.ranks(),columns=basis.count,member=rest==ZERO32,
                           quotient_residual_bit_counts=[item.bit_count() for item in basis.quotient()(source)]))
        return w

    for i,v in enumerate(affine.T):
        add(planes32(v),('phase',i))
        add(planes32(slope*v),('shear',i))
    for j in range(5,m.bit_length()-1):
        d = 1<<j
        if d*d<16*m or m//d>128:
            continue
        cols,kernels[d],_ = tangent_word(chart,d,bits=5)
        for i,v in enumerate(cols):
            add(v,('tangent',d,i))
    w = stage('affine_and_tangent_translations')
    # Order the anchored supports first; identical columns are legal but
    # later inserts cannot erase the early compact architecture.
    for count_width in (2,3):
        for axes in combinations(range(b.shape[1]),count_width):
            f = b[:,axes].sum(axis=1)//2
            add(planes32(f),('count',*axes))
            add(planes32(slope*f),('count_shear',*axes))
        w = stage(f'unsigned_counts_through_arity_{count_width}')
        if w is not None:
            break
    info = dict(parent_modulus=m,child_modulus=n,parent_variables=b.shape[1],
                parent_fingerprint=inverse_leaf_fingerprint(parent),stages=stages,
                orbit=inspect_orbit(parent,left,right,b),witness=None)
    if w is None:
        return info
    x,y = left.copy(),right.copy()
    active_counts = set()
    recipe = []
    for j,label in enumerate(labels):
        a = sum((v>>j&1)<<k for k,v in enumerate(w))
        if not a:
            continue
        recipe.append((label,a))
        kind,*idx = label
        if kind=='tangent':
            d,k = idx
            f,g = np.split(kernels[d][:,k],2)
            x -= a*d*(affine@f)
            y -= a*d*(affine@g)
            continue
        column = affine[:,idx[0]] if kind in ('phase','shear') else b[:,idx].sum(axis=1)//2
        if kind in ('shear','count_shear'):
            x += m*a*column
            y -= m*a*column
        else:
            y += m*a*column
        if kind.startswith('count'):
            active_counts.add(tuple(idx))
    x,y = x%n,y%n
    if np.any(x*y%n!=1) or len(set(map(int,x%m)))!=m//2:
        raise AssertionError('constructed mod-32 base correction did not replay')
    checked = replay(m,x,y,b)
    if checked['status']!='verified':
        raise ValueError('mod-32 correction lost its inherited orbit address')
    info['witness'] = dict(count_digits=len(active_counts),coefficients=recipe,
                           variables=b.shape[1]+len(active_counts)+checked['orbit_coordinates'],
                           verified_pairs=checked['unit_pairs'],materialized_qubo=False)
    return info


def inspect_orbit(parent,left,right,bits):
    result = replay(parent['modulus'],left,right,bits)
    if result['status']!='verified':
        raise ValueError('selected parent needs the shared-anchor mod-32 orbit')
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--modulus',type=int,nargs='+',default=[4096],choices=[2048,4096])
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh output required')
    records = []
    for point in json.loads(SHARED_CATALOG.read_bytes())['entries']:
        if point['modulus'] in a.modulus:
            out = probe(point)
            records.append(out)
            print(out['child_modulus'],out['stages'],out['witness'] and {
                k:v for k,v in out['witness'].items() if k!='coefficients'},flush=True)
    atomic_json(a.output,dict(records=records,scope='Fixed parent, affine/tangent map and parallel unsigned AND/majority count outputs. No lower bound on other interfaces.'))


if __name__=='__main__':
    main()
