"""Exact compositional proof for a finite chain of promoted-orbit cells.

Root:independent full active-cube integer audit. Each step:independent sparse
coefficient reconstruction,all local cell cubes,and EVERY old zero with both
new input values. These characterize the complete new zero set,so checking
all eight restored high shifts proves soundness and every unit pair without
enumerating a growing2^n cube. No supplied verification/trust flag is used.
"""
from dataclasses import fields
from pathlib import Path
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.probe_promoted_orbit_vector_carry import CarryTile,audit_local_tile
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import metrics,restrict_coefficients
from sat_qubo.modular_qubo import qubo_energy,_covered_residues


def parsed_tile(data):
    names={f.name for f in fields(CarryTile)}
    if set(data)!=names:raise ValueError('complete explicit technology descriptor required')
    obj=dict(data)
    for key in ('inputs','output_columns','local_coefficients','output_words'):obj[key]=tuple(obj[key])
    if any(type(v) is not int for v in (*obj['inputs'],*obj['output_columns'],*obj['local_coefficients'],*obj['output_words'])):
        raise ValueError('literal integer cell data required')
    tile=CarryTile(**obj);audit_local_tile(tile);return tile


def audit_step(parent,tile_records,child):
    """Caller must establish parent nonnegativity and its COMPLETE zero set."""
    tiles=[parsed_tile(data) for data in tile_records];n=parent['width'];m=parent['modulus'];M=2*m
    width=n+1+sum(t.cost for t in tiles);phase=tuple(child['lift_phase'])
    if (child['width']!=width or child['modulus']!=M or len(phase)!=n+2 or
            any(type(v) is not int or v not in (0,1) for v in phase)):
        raise ValueError('lift dimension,modulus or Boolean phase changed')
    expected_left=tuple((a+m*d)%M for a,d in zip((*parent['left_weights'],-m//8),phase[1:]))+(m,)*sum(t.cost for t in tiles)
    expected_right=(*parent['right_weights'],m//8)+(0,)*sum(t.cost for t in tiles)
    if (tuple(child['left_weights'])!=expected_left or tuple(child['right_weights'])!=expected_right or
            child['left_offset']!=(parent['left_offset']+m*phase[0])%M or
            child['right_offset']!=parent['right_offset']):
        raise ValueError('lifted affine decoder differs from the exact construction')
    if any(not a and not b for a,b in zip(expected_left,expected_right)):raise ValueError('uncounted hidden auxiliary')
    constant=0;linear=[0]*width;pairs={}
    def embed(q,ports):
        nonlocal constant
        if any(type(v) is not int for v in q):raise ValueError('integer polynomial required')
        c,l,p=_zero_auxiliary_terms(q,len(ports));constant+=c
        for i,v in enumerate(l):linear[ports[i]]+=v
        for (i,j),v in p.items():
            a,b=ports[i],ports[j]
            if a==b:linear[a]+=v
            else:
                key=tuple(sorted((a,b)));pairs[key]=pairs.get(key,0)+v
    embed(tuple(parent['seed']),tuple(range(n)));cursor=n+1
    for tile in tiles:
        if any(not 0<=i<cursor for i in tile.inputs):raise ValueError('technology binding is cyclic or has a hidden input')
        embed(tile.local_coefficients,(*tile.inputs,*range(cursor,cursor+tile.cost)));cursor+=tile.cost
    q=tuple(_zero_auxiliary_vector(constant,linear,pairs))
    if any(type(v) is not int for v in child['seed']) or q!=tuple(child['seed']):
        raise ValueError('assembled polynomial is not exactly parent plus verified cells')
    selected=[];computed_columns=[[] for _ in tiles];covered=set();shared_zeros=[]
    for old in parent['selected']:
        for u in (0,1):
            bits=[old >> i & 1 for i in range(n)]+[u]
            for k,tile in enumerate(tiles):
                if tile.kind=='reused_vector3x2':
                    pattern=sum(bits[i] << j for j,i in enumerate(tile.inputs[:3]));value=tile.output_words[pattern]
                    if bits[tile.inputs[3]]!=value&1:raise ValueError('claimed old output does not match the complete care chart')
                    output=value >> 1
                else:
                    pattern=sum(bits[i] << j for j,i in enumerate(tile.inputs));output=tile.output_words[pattern]
                if not 0<=output<1 << tile.cost:raise ValueError('local output word exceeds emitted width')
                new=tuple(output >> j & 1 for j in range(tile.cost));computed_columns[k].append(new);bits.extend(new)
            word=sum(b << i for i,b in enumerate(bits));selected.append(word)
            if qubo_energy(q,bits):raise ValueError('constructed complete zero chart has nonzero energy')
            x=(child['left_offset']+sum(a*b for a,b in zip(expected_left,bits)))%M
            y=(child['right_offset']+sum(a*b for a,b in zip(expected_right,bits)))%M
            for t in range(8):
                a,b=(x-(M//8)*t)%M,(y+(M//8)*t)%M
                if a*b%M!=1:raise ValueError('false inverse zero after high-orbit restoration')
                covered.add((a,b));shared_zeros.append(word+(t << width))
    for tile,rows in zip(tiles,computed_columns):
        actual=tuple(sum(row[bit] << j for j,row in enumerate(rows)) for bit in range(tile.cost))
        if actual!=tile.output_columns:raise ValueError('stored cell truth column is not its bound local function')
    if tuple(sorted(selected))!=tuple(child['selected']) or len(set(selected))!=len(selected):
        raise ValueError('reported zero set differs from complete compositional zero characterization')
    expected={(a,pow(a,-1,M)) for a in range(1,M,2)}
    if covered!=expected:raise ValueError('restored chart does not cover every unit inverse pair')
    leaf=dict(modulus=M,target=1,variables=width+3,auxiliary_bits=0,
              left_offset=child['left_offset'],right_offset=child['right_offset'],
              left_weights=(*expected_left,*((-w)%M for w in (M//8,M//4,M//2))),
              right_weights=(*expected_right,M//8,M//4,M//2),
              coefficients=restrict_coefficients(q,tuple((i,0,1) for i in range(width)),width+3),
              interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False)
    # t in the loop is the ordinary binary high-word,with weightsH,2H,4H.
    leaf['verification']=dict(status='verified',all_zero_words=sorted(shared_zeros),unit_pairs=len(covered),
        complete_cube_assignments=1 << (width+3),integer_arithmetic=True,
        invalid_semantic_gap_at_least=1,compositional_integer_proof=True,
        complete_zero_set_characterized=True,cell_cubes_independently_replayed=True,
        parent_plus_cells_coefficientwise_verified=True)
    leaf['metrics']=metrics(leaf)
    for side in ('left','right'):
        basis=(leaf[side+'_offset'],*(w for w in leaf[side+'_weights'] if w))
        if _covered_residues(M,basis)!=frozenset(range(M)):
            raise ValueError('counted zero-offset radix wrapper would omit a residue')
    leaf['verification']['full_wrapped_residue_interfaces_DP_verified']=True
    return dict(status='exact_finite_compositional_lift_verified',parent_modulus=m,modulus=M,
                source_core_variables=n,core_variables=width,shared_variables=width+3,
                disjoint_variables=2+sum(bool(w) for w in leaf['left_weights'])+sum(bool(w) for w in leaf['right_weights']),
                source_zero_rows=len(parent['selected']),new_zero_rows=len(selected),unit_pairs=len(covered),
                metrics=leaf['metrics'],shared_leaf=leaf,uniform_linear_compiler_proved=False)


def replay(record):
    root=audited_active_core(record['source']);audits=[]
    for step in record['steps']:
        if step['status']!='finite_carry_identity':break
        checked=audit_step(root,step['tiles'],step['compiled_core']);audits.append(checked)
        root=dict(step['compiled_core'])
    return dict(format='cryptoqubo.promoted-orbit-chain-independent-replay.v1',steps=audits,
                verified_finite_lifts=len(audits),uniform_linear_compiler_proved=False,public_catalog_mutated=False)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=replay(json.loads(a.source.read_text()));atomic_json(a.output,result)
    print(dict(verified_finite_lifts=result['verified_finite_lifts']),flush=True)
