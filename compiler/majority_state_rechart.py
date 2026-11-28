"""Change a stored majority polarity, rebuilding roots BEFORE idempotence.

If m=MAJ(a,b,c), store u=MAJ(!a,b,c) instead. The lattice involution
m=b+c-u is Boolean on the source zero set. Conversely, the new defining
root forces this recovered m to be Boolean on EVERY new zero. All other
integer roots are substituted as integer forms, so global nonnegativity
survives. A Boolean-cell port using m is explicitly forbidden.

This is not a Boolean-cube energy gauge: arbitrary nonzero assignments can
change energy. Do not substitute into an already Boolean-reduced QUBO.
"""
import copy
import itertools
from compiler.affine_count_circuit import expression,add,scale,literal,value
from compiler.certified_cell_program import (FORMAT,substitute_form,physical_literal,
    coefficients,verify_leaf_program)
from compiler.butterfly_rewriter import program_for
from compiler.affine_port_lift_certificate import MATERIAL
from compiler.zero_chart_dyadic_lift import energy
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import residues,metrics


def definition(leaf,axis,flip):
    n=leaf['variables'];program=program_for(leaf)
    if type(axis)is not int or not 0<=axis<n or type(flip)is not int or not 0<=flip<3:
        raise ValueError('exact physical majority axis and input polarity required')
    found=[a for a in program['atoms']if a.get('majority',{}).get('output')==axis]
    if len(found)!=1:raise ValueError('one explicit physical-input majority definition required')
    atom=found[0];parts=atom['majority']['inputs']
    for p in parts:
        physical_literal(p,n)
        if any(i==axis for i,_ in p['terms']):raise ValueError('majority output occurs in its own input')
    if any(i==axis for a in program['atoms']if a['kind']=='Boolean_cell'for p in a['ports']for i,_ in p['terms']):
        raise ValueError('majority rechart would make a Boolean-cell port nonphysical')
    form=add(*(p for j,p in enumerate(parts)if j!=flip))
    return program,atom,parts,form


def map_word(leaf,axis,flip,word):
    _,_,_,form=definition(leaf,axis,flip)
    bit=value(form,word)-(word>>axis&1)
    if bit not in(0,1):return None
    return word^((bit^(word>>axis&1))<<axis)


def _integer_energy(program,bits):
    """Independent scalar evaluation without using an old reduced QUBO."""
    total=0
    for atom in program['atoms']:
        weight=atom.get('weight',1)
        if atom['kind']=='integer_root':
            p=atom['form'];t=p['constant']+sum(v*bits[i]for i,v in p['terms'])
            total+=weight*t*(t-1)//2
        else:
            values=[p['constant']+sum(v*bits[i]for i,v in p['terms'])for p in atom['ports']]
            if any(v not in(0,1)for v in values):raise ValueError('non-Boolean local-cell evaluation forbidden')
            c,h,J=_zero_auxiliary_terms(atom['coefficients'],len(values))
            total+=weight*(c+sum(a*b for a,b in zip(h,values))+sum(v*values[i]*values[j]for(i,j),v in J.items()))
    return total


def transform(leaf,axis,flip,*,independent_basis=True):
    program,selected,parts,F=definition(leaf,axis,flip);n=leaf['variables']
    if n>48 or len(program['atoms'])>128:raise ValueError('bounded physical-majority rechart required')
    aliases=[expression(0,[(i,1)])for i in range(n)]
    aliases[axis]=add(F,expression(0,[(axis,-1)]))
    atoms=[]
    for original in program['atoms']:
        atom=copy.deepcopy(original)
        if atom['id']==selected['id']:
            incoming=[literal(p,int(j==flip))for j,p in enumerate(parts)]
            atom['form']=add(*incoming,expression(0,[(axis,-2)]))
            atom['majority']=dict(output=axis,inputs=incoming)
        elif atom['kind']=='integer_root':
            atom['form']=substitute_form(atom['form'],aliases)
            if 'majority'in atom:
                atom['majority']['inputs']=[substitute_form(p,aliases)for p in atom['majority']['inputs']]
                try:
                    for p in atom['majority']['inputs']:physical_literal(p,n)
                except ValueError:atom.pop('majority')
        # Boolean-cell ports cannot use axis, checked above; preserve them.
        atoms.append(atom)
    ir=dict(format=FORMAT,variables=n,atoms=atoms)
    point={k:copy.deepcopy(leaf[k])for k in MATERIAL}
    point.update(coefficients=coefficients(ir),certified_cell_program=ir,
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction='physical_majority_polarity_rechart',uniform_linear_recurrence_proved=False,
        global_minimality_proved=False)
    for side in('left','right'):
        offset=leaf[side+'_offset'];weights=[0]*n
        for w,p in zip(leaf[side+'_weights'],aliases):
            offset+=w*p['constant']
            for i,v in p['terms']:weights[i]+=w*v
        point[side+'_offset']=offset%leaf['modulus'];point[side+'_weights']=[v%leaf['modulus']for v in weights]
    point['auxiliary_bits']=sum(not a and not b for a,b in zip(point['left_weights'],point['right_weights']))
    verify_leaf_program(point)
    if independent_basis:
        for word in [0,*[1<<i for i in range(n)],*[(1<<i)|(1<<j)for i,j in itertools.combinations(range(n),2)]]:
            bits=[word>>i&1 for i in range(n)];old=bits.copy();old[axis]=value(F,word)-bits[axis]
            if energy(point['coefficients'],n,word)!=_integer_energy(program,old):
                raise ValueError('independent integer-root rechart identity failed')
            for side in('left','right'):
                before=(leaf[side+'_offset']+sum(a*b for a,b in zip(leaf[side+'_weights'],old)))%leaf['modulus']
                after=(point[side+'_offset']+sum(a*b for a,b in zip(point[side+'_weights'],bits)))%leaf['modulus']
                if before!=after:raise ValueError('integer-affine rechart changed a residue decoder')
    point['metrics']=metrics(point)
    return point


def recharted_lift(leaf,axis,flip,*,independent_basis=True):
    if 'affine_port_lift'not in leaf:raise ValueError('typed lift source required for portable rechart')
    point=transform(leaf,axis,flip,independent_basis=independent_basis)
    payload=copy.deepcopy(leaf['affine_port_lift'])
    operations=payload.setdefault('post_transforms',[])
    if len(operations)>=24:raise ValueError('bounded ordered typed-transform count required')
    operations.append(dict(kind='majority_polarity',axis=axis,input=flip))
    point['affine_port_lift']=payload
    return point


def transport_proof(proof,raw,point,axis,flip):
    n=point['variables'];result=copy.deepcopy(proof);words=[]
    _,_,_,F=definition(raw,axis,flip)
    def mapped(word):
        bit=value(F,word)-(word>>axis&1)
        return None if bit not in(0,1)else word^((bit^(word>>axis&1))<<axis)
    for word in proof['all_zero_words']:
        changed=mapped(word)
        if changed is None or mapped(changed)!=word or energy(point['coefficients'],n,changed):
            raise ValueError('majority zero-bijection or inverse integer mapping failed')
        if residues(raw,[word>>i&1 for i in range(n)])!=residues(point,[changed>>i&1 for i in range(n)]):
            raise ValueError('recharted zero changed a residue witness')
        words.append(changed)
    if len(set(words))!=len(words):raise ValueError('majority zero map is not injective')
    result.update(all_zero_words=sorted(words),majority_zero_bijection_replayed=True,
        majority_converse_zero_soundness_by_defining_root=True,
        invalid_semantic_gap_lower_bound=1,invalid_semantic_gap=None,exact_gap_witness=None)
    old=proof.get('exact_gap_witness')
    if old:
        zero=mapped(old['zero_word']);bad=mapped(old['invalid_word'])
        if zero is not None and bad is not None and energy(point['coefficients'],n,bad)==old['energy']:
            x,y=residues(point,[bad>>i&1 for i in range(n)])
            if x*y%point['modulus']!=point['target']:
                result.update(invalid_semantic_gap=old['energy'],exact_gap_witness=dict(
                    zero_word=zero,invalid_word=bad,energy=old['energy'],transported_not_necessarily_single_flip=True))
    return result
