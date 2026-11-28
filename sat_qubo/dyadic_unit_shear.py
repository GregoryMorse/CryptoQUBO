"""Uniform tangent shear on the unit inverse curve modulo2**r, r>=6.

Let delta=2**(r-3). For every xy=1 and integer c,
 (x-delta*c)(y+delta*c)=1 mod2**r,
since x=y mod8 and delta**2=0 mod2**r. If c depends only on
y mod delta, each8-lift fiber is merely rotated, hence coverage is preserved.
This activates a low-prefix auxiliary's decoder weights without removing
any physical variable. It does NOT by itself give a linear leaf compiler.
"""
from __future__ import annotations
from .shared_inverse_leaf import verify_shared_leaf,residues,metrics


def shear_delta(modulus):
    if modulus<64 or modulus&(modulus-1):raise ValueError('dyadic modulus>=64 required')
    return modulus>>3


def unit_shear(modulus,x,y,shift):
    delta=shear_delta(modulus)
    if x*y%modulus!=1:raise ValueError('canonical unit inverse pair required')
    if (x-y)%8 or delta*delta%modulus:raise AssertionError('uniform unit shear divisibility failed')
    return (x-delta*shift)%modulus,(y+delta*shift)%modulus


def activate_low_prefix_carriers(source,indices):
    """Finite verified compiler for genuine low-prefix carrier coordinates.

    Both old decoder weights must be zero. Every low-prefix8-lift fiber
    must admit a common aggregate carrier value. Fail closed without that
    coverage proof. Recheck both old and new FULL cubes, not just witnesses.
    """
    modulus=source['modulus'];delta=shear_delta(modulus)
    if source['target']!=1:raise ValueError('activate before unit target scaling')
    indices=tuple(indices)
    if not indices or len(set(indices))!=len(indices):raise ValueError('distinct carrier indices required')
    if any(not 0<=i<source['variables'] or source['left_weights'][i] or source['right_weights'][i] for i in indices):
        raise ValueError('carrier was not a genuine zero-decoder auxiliary')
    old_audit=verify_shared_leaf(source);available={y:set() for y in range(1,modulus,2)}
    for word in old_audit['all_zero_words']:
        bits=tuple((word>>i)&1 for i in range(source['variables']))
        x,y=residues(source,bits);shift=sum(bits[i] for i in indices)%8
        unit_shear(modulus,x,y,shift);available[y].add(shift)
    for prefix in range(1,delta,2):
        common=set.intersection(*(available[prefix+delta*j] for j in range(8)))
        if not common:raise ValueError('no common low-prefix carrier; unit coverage not proved')
    leaf=dict(source);left=list(source['left_weights']);right=list(source['right_weights'])
    for i in indices:left[i]=(-delta)%modulus;right[i]=delta
    leaf.update(left_weights=tuple(left),right_weights=tuple(right),
        auxiliary_bits=sum(not a and not b for a,b in zip(left,right)),
        source_auxiliary_bits=source['auxiliary_bits'],carrier_indices=indices,
        carrier_activation=dict(delta=delta,opposite_residue_shifts=True,
            all_unit_prefixes_verified=delta//2,unchanged_physical_variable_count=True,
            remaining_auxiliary_bits=sum(not a and not b for a,b in zip(left,right)),
            controller_recovery='cyclic addition of carrier sum in the top3controller bits'),
        uniform_linear_recurrence_proved=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf
