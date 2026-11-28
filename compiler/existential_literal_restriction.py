"""Drop literal-related coordinates while keeping ONE zero per semantic pair.

Unlike a forced alias census, these equalities need NOT hold at every source
zero. They may discard redundant representations, never an arithmetic pair.
Every polynomial is an exact Boolean-literal substitution, with affine port
offsets and original source aliases composed explicitly. No hidden auxiliaries
are allowed in accepted restrictions. Independent full-cube audits still gate
publication, and a restricted-family negative is not a global lower bound.
"""
from collections import defaultdict
from sat_qubo.shared_inverse_leaf import (
    restrict_coefficients, verify_shared_leaf, inverse_leaf_fingerprint)


def admissible_literals(leaf, audit=None):
    if audit is None:
        audit=verify_shared_leaf(leaf)
    n,p=leaf['variables'],leaf['modulus'];groups=defaultdict(list)
    for word in audit['all_zero_words']:
        a=(leaf['left_offset']+sum(v*(word>>i&1)for i,v in enumerate(leaf['left_weights'])))%p
        b=(leaf['right_offset']+sum(v*(word>>i&1)for i,v in enumerate(leaf['right_weights'])))%p
        groups[a,b].append(word)
    result=[]
    for i in range(n):
        for j in range(i,n):
            for phase in(0,1):
                if all(any(((w>>i&1)if i==j else((w>>i^w>>j)&1))==phase for w in rows)
                       for rows in groups.values()):
                    result.append(dict(first=i,second=j,phase=phase))
    return result


def restrict_literal(leaf, literal):
    n,p=leaf['variables'],leaf['modulus']
    i,j,phase=[literal[k]for k in('first','second','phase')]
    if any(type(v)is not int for v in(i,j,phase))or not 0<=i<=j<n or phase not in(0,1):
        raise ValueError('canonical Boolean literal equality or fixed bit required')
    removed=j; kept=[k for k in range(n)if k!=removed];ids={k:t for t,k in enumerate(kept)}
    mapping=[((None,phase,0)if i==j else(ids[i],phase,1-2*phase))
             if k==removed else(ids[k],0,1)for k in range(n)]
    child=dict(leaf,variables=n-1,coefficients=restrict_coefficients(leaf['coefficients'],mapping,n-1))
    for side in('left','right'):
        offset=leaf[side+'_offset'];weights=[0]*(n-1)
        for w,(index,base,sign)in zip(leaf[side+'_weights'],mapping):
            offset+=w*base
            if index is not None:
                weights[index]+=w*sign
        child[side+'_offset']=offset%p;child[side+'_weights']=[w%p for w in weights]
    child['auxiliary_bits']=sum(not a and not b for a,b in zip(child['left_weights'],child['right_weights']))
    for alias_field in ('aliases','decoder_source_aliases'):
        if alias_field not in leaf:continue
        composed=[]
        for index,base,sign in leaf[alias_field]:
            if index is None:
                composed.append((None,base,0));continue
            new_index,new_base,new_sign=mapping[index]
            composed.append((new_index,base+sign*new_base,sign*new_sign))
        child[alias_field]=composed
    child['literal_restriction_history']=[*leaf.get('literal_restriction_history',[]),dict(
        parent_fingerprint=inverse_leaf_fingerprint(leaf),parent_variables=n,literal=literal,
        parent_to_child_aliases=mapping,
        semantic_contract='one or more zero representatives per pair;not every redundant minterm')]
    for key in('verification','metrics','selected_complement_gauge_word','selected_literal_gauge'):
        child.pop(key,None)
    return child
