"""Exact fixed-decoder QUBO feasibility reduction by spectator coordinates.

Two finite conditions justify BOTH directions, not just an arithmetic guess:
validity is cylindrical, and projected unit fibers coincide with slice fibers,
each of which is itself a whole full-unit fiber on the zero-spectator face.
Restricting any ideal QUBO to that face therefore preserves slice coverage.
Conversely a slice QUBO lifted with zero spectator couplings covers all fibers.
No claim concerns other decoders or an all-width variable bound.
"""
import copy,hashlib,json
import numpy as np
from scripts.polish_streaming_fixed_leaf import features
from scripts.probe_small_NAE_merge_charts import cube,chart_for_new_separator
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics
from sat_qubo.modular_cache import _zero_auxiliary_vector


def quotient(chart,axes=None):
    n=chart['variables'];_,_,X,valid=cube(chart);words=np.arange(1<<n,dtype=np.int64)
    available=[i for i in range(n)if np.array_equal(valid,valid[words^(1<<i)])]
    axes=available if axes is None else list(axes)
    if(not axes or len(axes)!=len(set(axes))or any(type(i)is not int or i not in available for i in axes)):
        raise ValueError('nonempty literal validity-invariant spectator axes required')
    axes=sorted(axes);keep=[i for i in range(n)if i not in axes];k=len(keep)
    if not 1<=k<=13:raise ValueError('nonempty reduced cube through13 variables required')
    small=np.arange(1<<k,dtype=np.int64)
    embedded=sum(((small>>j)&1)<<i for j,i in enumerate(keep))
    projected=sum(((words>>i)&1)<<j for j,i in enumerate(keep))
    flags=valid[embedded]
    if not np.array_equal(valid,flags[projected]):raise AssertionError('joint cylindrical validity failed')
    full=[words[valid&(X==a)].tolist()for a in sorted(set(X[valid]))]
    labels=X[embedded];groups=[small[flags&(labels==a)].tolist()for a in sorted(set(labels[flags]))]
    signatures={tuple(g)for g in groups};projected_groups={tuple(sorted(set(map(int,projected[g]))))for g in full}
    if signatures!=projected_groups:raise ValueError('unit-fiber projections do not match reduced groups')
    mask=sum(1<<i for i in axes)
    entire_slice={tuple(sorted(set(map(int,projected[g]))))for g in full if all(not(w&mask)for w in g)}
    if signatures!=entire_slice:raise ValueError('a reduced fiber is not a whole full fiber on the zero slice')
    _,F=features(small,k)
    binding={key:chart[key]for key in('modulus','variables','left_offset','right_offset','left_weights','right_weights')}
    digest=hashlib.sha256(json.dumps(binding,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    proof=dict(full_decoder_sha256=digest,full_variables=n,reduced_variables=k,spectator_axes=axes,
        kept_axes=keep,full_cube_assignments=1<<n,reduced_cube_assignments=1<<k,
        full_unit_groups=len(full),reduced_unit_groups=len(groups),
        validity_cylindrical_on_entire_cube=True,all_projected_fibers_equal_reduced_fibers=True,
        every_reduced_fiber_is_a_whole_full_fiber_on_zero_slice=True,
        fixed_decoder_QUBO_feasibility_equivalent=True,arbitrary_decoder_or_uniform_complexity_NOT_claimed=True)
    return dict(features=F.astype(np.int64),valid=flags,groups=groups,embed=embedded,
        project=projected,proof=proof)


def restrict_coefficients(full_coefficients,n,keep):
    if len(full_coefficients)!=1+n+n*(n-1)//2:raise ValueError('literal full quadratic vector required')
    positions={i:j for j,i in enumerate(keep)};linear=[int(full_coefficients[i])for i in keep];pairs={}
    index=n
    for i in range(n):
        for j in range(i+1,n):
            if i in positions and j in positions:pairs[positions[i],positions[j]]=int(full_coefficients[index])
            index+=1
    return tuple(_zero_auxiliary_vector(int(full_coefficients[-1]),linear,pairs))


def lift_candidate(chart,cell_coefficients,axes=None):
    data=quotient(chart,axes);F=data['features'];q=list(cell_coefficients);keep=data['proof']['kept_axes']
    if len(q)!=F.shape[1]or any(type(v)is not int for v in q):raise ValueError('exact integer reduced quadratic vector required')
    energy=F@np.asarray(q,dtype=np.int64);valid=data['valid']
    if np.any(energy<(~valid).astype(np.int64))or any(not any(energy[g]==0)for g in data['groups']):
        raise ValueError('reduced polynomial lacks positivity or complete reduced-fiber zero coverage')
    n=chart['variables'];linear=[0]*n;pairs={};k=len(keep)
    for i,old in enumerate(keep):linear[old]=q[i]
    index=k
    for i in range(k):
        for j in range(i+1,k):pairs[keep[i],keep[j]]=q[index];index+=1
    candidate=chart_for_new_separator(chart)
    candidate['coefficients']=tuple(_zero_auxiliary_vector(q[-1],linear,pairs))
    candidate['verification']=verify_shared_leaf(candidate);scalar=gray_audit(candidate)
    if scalar['all_zero_words']!=candidate['verification']['all_zero_words']:
        raise AssertionError('spectator-lift integer vector/Gray oracles disagree')
    candidate.update(mapped_source_zero_words=scalar['all_zero_words'],independent_scalar_audit=scalar,
        spectator_quotient_proof=data['proof'],spectator_cell_coefficients=q,
        source_polynomial_restriction_claimed=False,ANY_unit_section_chosen_jointly=True,
        all_mapped_source_words_required_as_energy_zeros=False)
    candidate['metrics']=metrics(candidate)
    return candidate


def restrict_and_restore_energy(parent,axes):
    """Positive-only collective energy rewrite; NOT a feasibility equivalence.

    Aliased unit fibers need not lie on the restriction face. Their coverage
    can be lost by a single restriction yet recovered after several axes are
    restored as free decoder coordinates. Audit the FINAL full cube literally.
    """
    verify_shared_leaf(parent);n=parent['variables'];axes=list(axes)
    if not axes or len(set(axes))!=len(axes)or any(type(i)is not int or not 0<=i<n for i in axes):
        raise ValueError('literal nonempty energy restriction axes required')
    _,_,_,valid=cube(parent);words=np.arange(1<<n,dtype=np.int64)
    if any(not np.array_equal(valid,valid[words^(1<<i)])for i in axes):
        raise ValueError('energy rewrite requires validity-invariant axes')
    keep=[i for i in range(n)if i not in axes];q=restrict_coefficients(parent['coefficients'],n,keep)
    linear=[0]*n;pairs={};k=len(keep);index=k
    for i,j in enumerate(keep):linear[j]=q[i]
    for i in range(k):
        for j in range(i+1,k):pairs[keep[i],keep[j]]=q[index];index+=1
    candidate=chart_for_new_separator(parent)
    inherited=copy.deepcopy(candidate.get('source_coordinate_proposal',{}))
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    candidate.update(coefficients=tuple(_zero_auxiliary_vector(q[-1],linear,pairs)),
        source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(parent),
            construction_type='collective_spectator_energy_restriction_then_decoder_restoration',
            ancestral_coordinate_proposal_NOT_current_rewrite=inherited))
    candidate['verification']=verify_shared_leaf(candidate);scalar=gray_audit(candidate)
    if scalar['all_zero_words']!=candidate['verification']['all_zero_words']:
        raise AssertionError('collective spectator integer oracles disagree')
    candidate.update(mapped_source_zero_words=scalar['all_zero_words'],independent_scalar_audit=scalar,
        spectator_energy_restriction_proof=dict(axes=sorted(axes),source_axes_set_to=0,
            all_decoder_coordinates_restored=True,validity_invariant_on_entire_cube=True,
            final_full_unit_coverage_independently_verified=True,
            whole_fiber_feasibility_equivalence_NOT_claimed=True),
        source_polynomial_restriction_claimed=False,global_minimality_proved=False)
    candidate['metrics']=metrics(candidate)
    return candidate
