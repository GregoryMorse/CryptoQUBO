"""Generate the verified compact shared square JSON and its text inventory."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from sat_qubo.shared_modular_square import (
    SQUARE_CATALOG, binary_square_witness, bind_shared_square_binary_input,
    bind_shared_square_binary_output, compile_shared_dyadic_square, square_metrics,
    square_witness, verify_shared_dyadic_square,
)


def full_cube(leaf):
    """Independent explicit Boolean check, for at most one million words."""
    n,r = leaf['variables'],leaf['exponent']
    m = 1<<r
    if n>20:raise ValueError('explicit validation limit is 20 variables')
    count = 0
    x_seen = set()
    least = None
    for start in range(0,1<<n,16384):
        words = np.arange(start,min(1<<n,start+16384),dtype=np.int64)
        masks = [(words>>i)&1 for i in range(n)]
        energies = np.full(len(words),leaf['energy_offset'],dtype=np.int64)
        for bit,q in enumerate(leaf['linear']):
            if q:energies += q*masks[bit]
        for i,j,q in leaf['quadratic']:
            energies += q*masks[i]*masks[j]
        if (energies<0).any():raise ValueError('negative square energy')
        zero = energies==0
        data = np.full(int(zero.sum()),leaf['output_offset'],dtype=np.int64)
        for bit,w in enumerate(leaf['output_weights']):
            if w:data += w*masks[bit][zero]
        values = words[zero] % m
        if (data%m!=values**2%m).any():raise ValueError('incorrect explicit square zero')
        x_seen.update(map(int,values))
        count += len(values)
        positive = energies[energies>0]
        if len(positive):
            candidate = int(positive.min())
            least = candidate if least is None else min(least,candidate)
    if count != m or x_seen != set(range(m)):
        raise ValueError('square cube did not cover every input exactly once')
    return dict(assignments=1<<n,zero_words=count,minimum_positive_energy=least)


def verify_witnesses(leaf):
    m = leaf['modulus']
    image = set()
    for x in range(m):
        u = square_witness(leaf,x)
        y = (leaf['output_offset']+sum(a*b for a,b in zip(leaf['output_weights'],u))) % m
        energy = (leaf['energy_offset']+sum(a*b for a,b in zip(leaf['linear'],u))
                  +sum(c*u[i]*u[j] for i,j,c in leaf['quadratic']))
        if y != x*x % m or energy:
            raise ValueError('direct input witness failed')
        image.add(y)
    return len(image)


def atomic(path, content):
    tmp = path.with_suffix(path.suffix+'.tmp')
    tmp.write_bytes(content.encode('utf-8'))
    tmp.replace(path)


def generate(output):
    lines = [
        '# Verified shared-input modular square cores (generated).',
        '# Relation X^2=Y mod n. Input bits overlap the affine output; not a disjoint X/Y radix entry.',
        '# Input bindings cost zero for ordinary binary wires; separate binary-output bindings are not included.',
        '# Scope: <=3r physical state bits, zero hidden auxiliaries, maxQ<=2 including constant.',
        '# Constructive quadratic-size family, not a claim of global minimality.',
    ]
    entries = []
    for r in range(1,12):
        x = compile_shared_dyadic_square(r)
        s = square_metrics(x)
        if s['variables']>3*r or s['maxQ_including_offset']>2:
            continue
        verification = verify_shared_dyadic_square(x)
        verification['distinct_square_residues'] = verify_witnesses(x)
        if x['variables']<=20:
            verification['independent_explicit_cube'] = full_cube(x)
        row = {key:x[key] for key in ('modulus','exponent','method','input_offset','input_weights',
                                      'output_offset','output_weights')}
        row.update(metrics=s,verification=verification)
        entries.append(row)
        lines.append(f"n={x['modulus']} square vars={s['variables']} aux=0 "
                     f"max|Q|={s['maxQ_including_offset']} max|h|={s['max_ising_h']:g} "
                     f"max|J|={s['max_ising_J']:g} edges={s['quadratic_terms']} degree={s['max_degree']} "
                     f"X=binary_shared Yoffset={x['output_offset']} Y={tuple(x['output_weights'])}")
    payload = dict(format='cryptoqubo.shared-dyadic-square-catalog.v1',
        scope=dict(ordinary_binary_input=True,overlapping_affine_output=True,
            maximum_vars_per_modulus_bit=3,maximum_abs_binary_coefficient_including_offset=2,
            independent_explicit_cube_through_variables=20,binary_output_binding_counted=False),
        entries=entries)
    atomic(output,json.dumps(payload,indent=2)+'\n')
    atomic(output.with_suffix('.txt'),'\n'.join(lines)+'\n')
    return payload


def measure_binary_binding(output):
    rows = []
    for r in range(3,12):
        leaf = compile_shared_dyadic_square(r)
        verify_shared_dyadic_square(leaf)
        x = [f'x{i}' for i in range(r)]
        y = [f'y{i}' for i in range(r)]
        model = bind_shared_square_binary_output(bind_shared_square_binary_input(leaf,x),y)
        for number in range(1<<r):
            w = binary_square_witness(model,{v:(number>>j)&1 for j,v in enumerate(x)})
            if sum(w[u]<<j for j,u in enumerate(y)) != number*number % (1<<r):
                raise ValueError('binary witness decoded an invalid square')
            e = (model['energy_offset']+sum(c*w[u] for u,c in model['linear'].items())
                 +sum(c*w[u]*w[v] for (u,v),c in model['quadratic'].items()))
            if e:raise ValueError('binary witness does not have energy zero')
        field = {v:2*q for v,q in model['linear'].items()}
        for (i,j), q in model['quadratic'].items():
            field[i] = field.get(i,0)+q
            field[j] = field.get(j,0)+q
        rows.append(dict(modulus=1<<r,core=square_metrics(leaf),
            binary_input_output_vars=model['variables'],output_carries=model['output_binding_carry_variables'],
            max_binary_linear=max(map(abs,model['linear'].values()),default=0),
            max_binary_coupling=max(map(abs,model['quadratic'].values()),default=0),
            max_ising_h=max(map(abs,field.values()),default=0)/4,
            max_ising_J=max(map(abs,model['quadratic'].values()),default=0)/4,
            quadratic_terms=len(model['quadratic']),max_degree=model['max_degree'],
            all_input_witnesses=1<<r))
    atomic(output,json.dumps(dict(format='cryptoqubo.dyadic-square-binary-binding.v1',
        excludes_embedding_and_factorization=True,entries=rows),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=SQUARE_CATALOG)
    p.add_argument('--interface-report',type=Path)
    a=p.parse_args()
    print('VERIFIED_SHARED_SQUARES',[(x['modulus'],x['metrics']['variables'])
          for x in generate(a.output)['entries']],flush=True)
    if a.interface_report:
        measure_binary_binding(a.interface_report)
