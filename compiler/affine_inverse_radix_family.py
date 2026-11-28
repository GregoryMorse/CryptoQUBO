"""Finite affine inverse coordinate systems on the odd unit hypercube.

The product of two affine decoders has degree two. Therefore constant,
single-coordinate and pair coefficients suffice to certify XY=1 identically
modulo the small base. The census normalizes Roffset=1 and has one digit of
each2-adic valuation. NOT/unit orbits are exact ONLY at that base modulus;
one chosen larger-modulus lift is not an exhaustive larger QUBO family.
"""
from itertools import product
import hashlib,json


def inverse_weights(weights,modulus):
    return tuple((pow((1+w)%modulus,-1,modulus)-1)%modulus for w in weights)


def normalized_affine_inverse_possible(weights,modulus,offset=1):
    """Exact affine-inverse classification for a saturated unit radix.

    After normalizing the odd offset to1, all valuation bases work through32;
    at64 the valuation-one digit must equal2mod8; at128and above none work.
    The mixed coefficient is -bc(2+b+c)/((1+b)(1+c)). At128, valuation pairs
    (1,2) and(1,3) require b=2mod8 and b=6mod8 respectively. Odd denominators
    cannot change this contradiction. This excludes only zero-state affine
    inversion, not compact nonlinear QUBOs with additional coordinates.
    """
    if(type(modulus)is not int or not 8<=modulus<=4096 or modulus&(modulus-1)or
       type(offset)is not int or offset%2!=1 or len(weights)!=modulus.bit_length()-2 or
       any(type(w)is not int or not 0<w<modulus or(w&-w)!=(1<<i)for i,w in enumerate(weights,1))):
        raise ValueError('literal complete valuation basis and odd offset required')
    if modulus<=32:return True
    if modulus==64:return weights[0]*pow(offset,-1,modulus)%8==2
    return False


def saturated_affine_inverse_obstruction(exponent):
    """Mod128 contradiction, hence at least one extra shared affine bit."""
    if type(exponent)is not int or not 7<=exponent<=4096:raise ValueError('exponent at least7 required')
    return dict(exponent=exponent,unit_information_bits=exponent-1,
        normalized_right_offset=1,denominators_are_odd_units=True,
        valuation_one_two_pair_requires_first_digit_mod8=2,
        valuation_one_three_pair_requires_first_digit_mod8=6,
        contradictory_requirements=True,
        shared_affine_decoder_variables_at_least=exponent,
        reasoning='At exactlyr-1bits every Boolean word must be a valid zero to cover all2**(r-1)unit pairs; bijective affine unit radices then have one digit of each valuation, contradicting the two mixed coefficients mod128.',
        more_than_one_extra_bit_or_superlinear_growth_NOT_proved=True)


def identity_coefficients(weights,modulus):
    left=inverse_weights(weights,modulus)
    singles=[(a+b+a*b)%modulus for a,b in zip(left,weights)]
    pairs=[(left[i]*weights[j]+left[j]*weights[i])%modulus for i in range(len(left))for j in range(i+1,len(left))]
    return left,singles,pairs


def orbit_key(weights,modulus):
    answers=[];width=len(weights)
    for mask in range(1<<width):
        base=(1+sum(w for i,w in enumerate(weights)if mask>>i&1))%modulus
        unit=pow(base,-1,modulus)
        answers.append(tuple((1-2*((mask>>i)&1))*w*unit%modulus for i,w in enumerate(weights)))
    return min(answers)


def census(modulus=64):
    if type(modulus)is not int or not 8<=modulus<=64 or modulus&(modulus-1):
        raise ValueError('dyadic base modulus8through64 required')
    width=modulus.bit_length()-2;families={};checked=0;feasible=0
    for right in product(*[range(1<<v,modulus,1<<(v+1))for v in range(1,width+1)]):
        checked+=1;left,singles,pairs=identity_coefficients(right,modulus)
        if any(singles)or any(pairs):continue
        feasible+=1;key=orbit_key(right,modulus);families.setdefault(key,[]).append(list(right))
    classes=[]
    for right,members in sorted(families.items()):
        left,singles,pairs=identity_coefficients(right,modulus)
        if any(singles)or any(pairs):raise AssertionError('canonical NOT/unit representative lost identity')
        classes.append(dict(right_weights=list(right),left_weights=list(left),members=members,
            inverse_input_class_representative=list(orbit_key(left,modulus))))
    return dict(base_modulus=modulus,right_offset=1,left_offset=1,unit_input_variables=width,
        raw_valuation_bases_checked=checked,affine_inverse_bases=feasible,NOT_unit_classes=classes,
        exact_low_modulus_identity_census_complete=True,
        higher_modulus_quadratic_separator_or_uniform_family_NOT_implied=True,
        port_exchange_is_NOT_used_to_prune_state_cell_search=True)


def lift_template(modulus,base_weights,base_modulus=64):
    if(not 128<=modulus<=1024 or modulus&(modulus-1)or base_modulus!=64 or
       len(base_weights)!=5 or any(type(w)is not int or not 0<w<64 for w in base_weights)):
        raise ValueError('literal five-digit base64 and target128through1024 required')
    left,singles,pairs=identity_coefficients(base_weights,64)
    if any(singles)or any(pairs):raise ValueError('base radix does not have an affine inverse identity')
    if any((w&-w)!=(1<<i)for i,w in enumerate(base_weights,1)):
        raise ValueError('one digit of each input valuation required')
    right=list(base_weights)+[1<<i for i in range(6,modulus.bit_length()-1)]
    prefix=list(inverse_weights(right,modulus));order=modulus//64
    states=[64*(1<<i)for i in range(order.bit_length()-1)]
    return dict(modulus=modulus,target=1,variables=len(right)+len(states),auxiliary_bits=0,
        left_offset=1,right_offset=1,left_weights=prefix+states,right_weights=right+[0]*len(states),
        arithmetic_template_only_NOT_a_QUBO_formula=True,
        complete_residual_state_coverage_is_NOT_quadratic_feasibility=True,
        lower_affine_inverse_identity=dict(modulus=64,right_weights=list(base_weights),left_weights=list(left),
            constant_product=1,single_coefficients=singles,pair_coefficients=pairs),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False)
