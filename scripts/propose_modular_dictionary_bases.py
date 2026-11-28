"""Finite collective coordinate rewrites through modular dictionary subspaces.

Sample subspaces containing BOTH decoded outputs. Boolean dictionary columns
lying in each subspace supply alternative physical coordinate bases. No QUBO
energy is projected; a fresh cap-free separator is required for every chart.
This samples subspaces and bases, and makes no global minimality claim.
"""
from pathlib import Path
import argparse,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.modular_boolean_dictionary import (
    Boolean_modular_affine_family,rref_mod_prime,nullspace_mod_prime,independent_column_readout)
from scripts.propose_Boolean_affine_decoder_merges import hypothesis_words
from scripts.probe_small_NAE_merge_charts import canonical_chart,chart_key,run as separate
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,verify_shared_leaf,inverse_leaf_fingerprint,shared_leaf_rank)


def dictionary_data(parent,words,*,maximum_rank=16,maximum_functions=None):
    p=parent['modulus'];n=parent['variables']
    bits=(np.array(words,dtype=np.int64)[:,None]>>np.arange(n))&1
    family,metadata=Boolean_modular_affine_family(bits,p,maximum_rank=maximum_rank,
        maximum_functions=maximum_functions)
    columns=metadata['source_coordinate_basis_columns'];rows=metadata['pivot_rows']
    if columns[0]!=0:raise AssertionError('constant must be the first affine basis column')
    B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits))[:,columns]
    decoders=(np.array([parent['left_offset'],parent['right_offset']])+
        bits@np.array(list(zip(parent['left_weights'],parent['right_weights']))))%p
    targets=independent_column_readout(B,decoders,p)
    if targets is None:raise AssertionError('source outputs left their affine field span')
    coefficients=np.column_stack([c[columns]for c,_ in family])
    truth=np.column_stack([v for _,v in family])
    if not np.array_equal(B@coefficients%p,truth):raise AssertionError('dictionary reconstruction failed')
    return bits,coefficients,truth,targets,metadata


def collective_proposals(parent,words,*,trials=256,maximum=24,excluded=(),seed=20261028):
    if not 1<=trials<=2048 or not 1<=maximum<=128:raise ValueError('bounded collective portfolio required')
    audit=verify_shared_leaf(parent);p=parent['modulus'];n=parent['variables']
    bits,C,truth,T,metadata=dictionary_data(parent,words)
    old_decoded=(np.array([parent['left_offset'],parent['right_offset']])+
        bits@np.array(list(zip(parent['left_weights'],parent['right_weights']))))%p
    if np.any(old_decoded[:,0]*old_decoded[:,1]%p!=1)or len(set(old_decoded[:,0]))!=audit['unit_pairs']:
        raise ValueError('complete valid unit section required')
    dimension=C.shape[0]-1;V=C[1:];target=T[1:]
    rng=np.random.default_rng(seed);seen=set(excluded);subspaces=set();proposals=[];attempts=0
    target_rank=len(rref_mod_prime(target.T,p)[1]);lower=(audit['unit_pairs']-1).bit_length()
    sizes=[k for k in range(min(n-1,dimension),max(lower,min(n-1,dimension)-1)-1,-1)]
    for k in sizes:
        if k<target_rank:continue
        wanted_samples=k-target_rank
        for attempt in range(trials):
            attempts+=1
            if k==dimension:
                normals=np.empty((0,dimension),dtype=np.int64)
            else:
                chosen=rng.choice(V.shape[1],size=wanted_samples,replace=False)
                constraints=np.vstack((target.T,V[:,chosen].T))
                if len(rref_mod_prime(constraints,p)[1])!=k:continue
                normals=nullspace_mod_prime(constraints,p)
            normalized=rref_mod_prime(normals,p)[0]
            signature=(k,normalized.tobytes())
            if signature in subspaces:continue
            subspaces.add(signature)
            roots=np.flatnonzero(np.all(normals@V%p==0,axis=0))
            if len(roots)<k:continue
            for variant in range(3 if k<dimension else min(24,trials)):
                order=roots if variant==0 else rng.permutation(roots)
                pivots=rref_mod_prime(V[:,order],p)[1]
                if len(pivots)!=k:break
                selected=order[pivots];W=independent_column_readout(V[:,selected],target,p)
                if W is None:raise AssertionError('full subspace basis lost the decoded outputs')
                nonzero=np.flatnonzero(np.any(W!=0,axis=1));selected=selected[nonzero];W=W[nonzero]
                new_bits=truth[:,selected];offsets=(T[0]-C[0,selected]@W)%p
                if np.any((offsets+new_bits@W)%p!=old_decoded):
                    raise AssertionError('collective modular readout changed arithmetic')
                mapped=sorted({sum(int(b)<<j for j,b in enumerate(row))for row in new_bits})
                proposal=dict(modulus=p,source_population='verified_modular_dictionary_collective_basis_parent',
                    source_fingerprint=inverse_leaf_fingerprint(parent),source_variables=n,
                    proposed_variables=len(selected),left_offset=int(offsets[0]),right_offset=int(offsets[1]),
                    left_weights=W[:,0].tolist(),right_weights=W[:,1].tolist(),mapped_source_zero_words=mapped,
                    construction_type='collective_prime_field_Boolean_dictionary_basis_and_new_quadratic_separator',
                    source_coordinate_hypothesis_words=list(words),semantic_pairs_preserved=audit['unit_pairs'],
                    source_hypothesis_uses_only_old_energy_zeros=set(words)<=set(audit['all_zero_words']),
                    all_parent_zero_words_used_for_coordinate_hypothesis=list(words)==audit['all_zero_words'],
                    collective_dictionary_indices=selected.tolist(),collective_dictionary_coefficients=C[:,selected].tolist(),
                    source_affine_basis_columns=metadata['source_coordinate_basis_columns'],
                    exact_field_readout_weights=W.tolist(),source_output_basis_coefficients=T.tolist(),
                    subspace_annihilator=normals.tolist(),subspace_dimension=k,coefficient_identity_modulus=p,
                    separator_constructed=False,quadraticity_NOT_assumed=True,
                    coordinate_subspace_enumeration_complete=False,global_minimality_proved=False)
                key=chart_key(canonical_chart(proposal))
                if key not in seen:seen.add(key);proposals.append(proposal)
                if len(proposals)>=maximum:
                    return proposals,dict(metadata,subspaces_examined=len(subspaces),random_trials=attempts,
                        status='bounded_collective_proposal_limit_reached',projection_enumeration_complete=False)
            if k==dimension:break
    return proposals,dict(metadata,subspaces_examined=len(subspaces),random_trials=attempts,
        status='bounded_collective_subspace_scan_complete',projection_enumeration_complete=False)


def run(output,moduli,sources=(),exclusions=(),maximum=24,trials=256):
    if output.exists():raise ValueError('fresh immutable collective field report required')
    parents=[];seen=set();excluded=set();portfolio=[];proposals=[];records=[];started=time.monotonic()
    for path in(SHARED_CATALOG,SHARED_MAXQ2_CATALOG):
        data=json.loads(path.read_bytes());parents.extend(data['entries']);parents.extend(data.get('coefficient_frontier_variants',[]))
    for path in sources:parents.extend(r['candidate']for r in json.loads(path.read_bytes())['records']if r.get('candidate')is not None)
    available=len(parents);groups={}
    for parent in parents:
        key=(parent['modulus'],parent['variables'])
        groups.setdefault(key,{})[inverse_leaf_fingerprint(parent)]=parent
    parents=[parent for key in sorted(groups)for parent in sorted(
        groups[key].values(),key=lambda p:(shared_leaf_rank(p),inverse_leaf_fingerprint(p)))[:2]]
    for path in exclusions:
        excluded.update(chart_key(canonical_chart(p))for p in json.loads(path.read_bytes())['proposals'])
    for parent in parents:
        if parent['modulus']not in moduli or not 2<=parent['variables']<=15:continue
        identity=inverse_leaf_fingerprint(parent)
        if identity in seen:continue
        seen.add(identity);audit=verify_shared_leaf(parent);domains=set();retained=False
        for mode in('all','arithmetic_complement_section'):
            words=hypothesis_words(parent,audit,mode)
            if tuple(words)in domains:continue
            domains.add(tuple(words))
            found,metadata=collective_proposals(parent,words,trials=trials,maximum=maximum,
                excluded=excluded,seed=20261028+int(identity[:8],16))
            proposals.extend(found)
            excluded.update(chart_key(canonical_chart(p))for p in found)
            if found and not retained:portfolio.append(parent);retained=True
            records.append(dict(modulus=parent['modulus'],source_variables=parent['variables'],
                source_fingerprint=identity,source_hypothesis_mode=mode,new_arithmetic_charts=len(found),**metadata))
            atomic_json(output,dict(status='in_progress',source_points_examined=records,proposals=proposals))
            print(parent['modulus'],parent['variables'],mode,len(found),metadata['subspaces_examined'],flush=True)
    result=dict(status='finite_collective_modular_dictionary_proposals_complete',
        source_catalog_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        verified_candidate_parent_portfolio=portfolio,source_points_examined=records,proposals=proposals,
        parent_candidates_available=available,parent_candidates_selected=len(parents),
        parent_selection='at most two ranked source charts per modulus and physical width',
        coordinate_subspace_enumeration_complete=False,polynomial_feasibility_NOT_established=True,
        seconds=time.monotonic()-started)
    atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--moduli',type=int,nargs='+',required=True)
    p.add_argument('--candidate-source',type=Path,action='append',default=[])
    p.add_argument('--exclude-proposals',type=Path,action='append',default=[])
    p.add_argument('--maximum-per-parent',type=int,default=24);p.add_argument('--trials',type=int,default=256)
    p.add_argument('--separator-output',type=Path);p.add_argument('--seconds',type=float,default=65)
    a=p.parse_args();run(a.output,set(a.moduli),a.candidate_source,a.exclude_proposals,a.maximum_per_parent,a.trials)
    if a.separator_output:separate(a.output,a.separator_output,a.seconds)
