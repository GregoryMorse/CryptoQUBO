"""Seeded zero-chart moves respecting the paired negation symmetry of a leaf."""
import math
from compiler.inverse_witness_groups import census
from scripts.audit_partial_alias_candidate import scalar_energy


def orbit_mutations(point,*,maximum_per_orbit=4,leverage=None):
    n,m=point['variables'],point['modulus'];mask=(1<<n)-1
    if not 1<=n<=17 or not 1<=maximum_per_orbit<=8:raise ValueError('bounded complement-witness neighborhood required')
    if any((2*point[s+'_offset']+sum(point[s+'_weights']))%m for s in('left','right')):
        raise ValueError('bit complement must transport BOTH decoders to their negatives')
    groups=census(point);by=dict(zip(groups['unit_labels'],groups['groups']))
    zeros=set(point['verification']['all_zero_words']);old={};pairs=[]
    for a in sorted(by):
        b=(-a)%m
        if a>=b:continue
        choices=[w for w in by[a]if w in zeros and(w^mask)in zeros]
        if not choices:raise ValueError('verified source has no paired zero representative for a unit orbit')
        w=min(choices);old[a]=w;old[b]=w^mask;pairs.append((a,b,w))
    if len(old)!=len(by):raise ValueError('self-negative units require a separate mutation profile')
    base=sorted(old.values());leverage=leverage or {};result=[]
    for a,b,w in pairs:
        alternatives=[]
        for v in by[a]:
            if v==w or(v^mask)not in by[b]:continue
            energy=scalar_energy(point['coefficients'],n,v)
            if energy<0:raise ValueError('verified source has a negative mutation energy')
            alternatives.append((energy,(v^w).bit_count(),v))
        for position,(energy,distance,v)in enumerate(sorted(alternatives)[:maximum_per_orbit]):
            care=sorted((set(base)-{w,w^mask})|{v,v^mask})
            if len(care)!=len(base):raise ValueError('orbit move did not preserve exactly one witness per unit')
            result.append(dict(unit_pair=[a,b],old_words=[w,w^mask],new_words=[v,v^mask],care_words=care,
                source_energy_at_new_witness=energy,changed_physical_bits=distance,
                alternative_rank_within_orbit=position,coefficient_certificate_leverage=leverage.get(a,0)+leverage.get(b,0)))
    result.sort(key=lambda r:(r['alternative_rank_within_orbit'],-r['coefficient_certificate_leverage'],
        r['source_energy_at_new_witness'],r['changed_physical_bits'],r['unit_pair']))
    return dict(base_care_words=base,source_unit_orbits=len(pairs),mutations=result,
        all_unit_groups_preserved=True,global_mutation_exhaustiveness_claimed=False)
