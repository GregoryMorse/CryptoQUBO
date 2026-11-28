"""Collective dyadic coordinate proposals using exact ring membership.

Sample annihilators from primitive INTEGER nullspaces containing both
decoded outputs; this is a restricted portfolio, not a complete ring-kernel
enumeration. Odd-minor membership then verifies every readout modulo 2**r.
Every emitted chart still needs an independent, cap-free QUBO separator.
"""
from pathlib import Path
import argparse,hashlib,json,math,sys,time
import numpy as np
from sympy import Matrix,ZZ
from sympy.polys.matrices import DomainMatrix
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.dyadic_boolean_dictionary import Boolean_dyadic_affine_family
from compiler.modular_boolean_dictionary import rref_mod_prime
from compiler.affine_decoder_equivalence import decoder_geometry_key
from scripts.probe_small_NAE_merge_charts import canonical_chart
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf,verify_shared_leaf,inverse_leaf_fingerprint,SHARED_CATALOG)
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient


def primitive_integer_annihilators(rows,modulus):
    M=DomainMatrix.from_Matrix(Matrix(np.asarray(rows,dtype=np.int64).tolist())).convert_to(ZZ)
    basis=M.nullspace().to_Matrix();result=[]
    for row in basis.tolist():
        values=list(map(int,row));g=math.gcd(*values)
        if not g:continue
        result.append([(v//g)%modulus for v in values])
    H=np.asarray(result,dtype=np.int64).reshape((-1,len(rows[0])))
    if np.any(np.asarray(rows,dtype=np.int64)@H.T%modulus):raise AssertionError('integer annihilator lost ring membership')
    return H


def collective_proposals(parent,*,trials=256,maximum=16,seed=20261028):
    if not 1<=trials<=1024 or not 1<=maximum<=64:raise ValueError('finite dyadic basis portfolio required')
    audit=verify_shared_leaf(parent);n=parent['variables'];m=parent['modulus'];words=audit['all_zero_words']
    bits=(np.asarray(words,dtype=np.int64)[:,None]>>np.arange(n))&1
    family,metadata=Boolean_dyadic_affine_family(bits,m)
    C=np.column_stack([c for c,_ in family]);truth=np.column_stack([v for _,v in family]);V=C[1:]
    B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits))
    source=compile_full_rank_power_two_quotient(B.tolist(),m)
    decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+
        bits@np.asarray(list(zip(parent['left_weights'],parent['right_weights']))))%m
    T=np.column_stack([source.coefficients(decoded[:,j].tolist())for j in range(2)])
    if np.any(B@T%m!=decoded):raise AssertionError('source dyadic outputs left their exact module')
    rng=np.random.default_rng(seed);seen=set();annihilators=set();proposals=[];attempts=0
    lower=(audit['unit_pairs']-1).bit_length();rank_deficient=0;membership_failures=0
    for k in (n-1,n-2):
        if k<lower or k<1:continue
        for attempt in range(trials):
            attempts+=1;count=max(0,k-2)
            chosen=rng.choice(V.shape[1],size=count,replace=False)
            rows=np.vstack((T[1:].T,V[:,chosen].T))
            H=primitive_integer_annihilators(rows,m)
            signature=(k,H.tobytes())
            if signature in annihilators:continue
            annihilators.add(signature);roots=np.flatnonzero(np.all(H@V%m==0,axis=0))
            if len(roots)<k:continue
            for variant in range(3):
                order=roots if variant==0 else rng.permutation(roots)
                pivots=rref_mod_prime(V[:,order]%2,2)[1]
                if len(pivots)<k:rank_deficient+=1;break
                selected=order[pivots[:k]];basis=V[:,selected]
                quotient=compile_full_rank_power_two_quotient(basis.tolist(),m)
                if not all(quotient.contains(T[1:,j].tolist())for j in range(2)):
                    membership_failures+=1;continue
                W=np.column_stack([quotient.coefficients(T[1:,j].tolist())for j in range(2)])
                keep=np.flatnonzero(np.any(W!=0,axis=1));selected=selected[keep];W=W[keep]
                offsets=(T[0]-C[0,selected]@W)%m;new_bits=truth[:,selected]
                if np.any((offsets+new_bits@W)%m!=decoded):raise AssertionError('collective dyadic projection changed arithmetic')
                mapped=sorted({sum(int(v)<<j for j,v in enumerate(row))for row in new_bits})
                proposal=dict(modulus=m,source_population='verified_dyadic_dictionary_collective_basis_parent',
                    source_fingerprint=inverse_leaf_fingerprint(parent),source_variables=n,proposed_variables=len(selected),
                    left_offset=int(offsets[0]),right_offset=int(offsets[1]),left_weights=W[:,0].tolist(),right_weights=W[:,1].tolist(),
                    mapped_source_zero_words=mapped,semantic_pairs_preserved=audit['unit_pairs'],
                    source_coordinate_hypothesis_words=words,source_hypothesis_uses_only_old_energy_zeros=True,
                    all_parent_zero_words_used_for_coordinate_hypothesis=True,
                    construction_type='collective_dyadic_Boolean_dictionary_basis_and_new_quadratic_separator',
                    collective_dictionary_indices=selected.tolist(),collective_dictionary_coefficients=C[:,selected].tolist(),
                    source_output_basis_coefficients=T.tolist(),exact_ring_readout_weights=W.tolist(),
                    integer_annihilator_reduced_modulus=H.tolist(),coefficient_identity_modulus=m,
                    separator_constructed=False,quadraticity_NOT_assumed=True,
                    coordinate_subspace_enumeration_complete=False,global_minimality_proved=False)
                key=decoder_geometry_key(canonical_chart(proposal))
                if key not in seen:seen.add(key);proposals.append(proposal)
                if len(proposals)>=maximum:break
            if len(proposals)>=maximum:break
        if len(proposals)>=maximum:break
    return proposals,dict(metadata,random_trials=attempts,distinct_integer_annihilators=len(annihilators),
        rank_deficient_dictionary_subspaces=rank_deficient,failed_exact_output_membership_checks=membership_failures,
        sampled_integer_nullspaces_NOT_complete_ring_annihilator_enumeration=True,
        projection_enumeration_complete=False)


def run(output,moduli,trials=256,maximum=16):
    if output.exists():raise ValueError('fresh dyadic dictionary portfolio required')
    records=[];proposals=[];parents=[];started=time.monotonic()
    for m in moduli:
        p=compile_shared_inverse_leaf(m);found,metadata=collective_proposals(p,trials=trials,maximum=maximum)
        records.append(dict(modulus=m,source_variables=p['variables'],new_arithmetic_charts=len(found),**metadata))
        proposals.extend(found)
        if found:parents.append(p)
        atomic_json(output,dict(status='in_progress',records=records,proposals=proposals))
        print(m,p['variables'],metadata['Boolean_functions_up_to_NOT'],len(found),metadata['distinct_integer_annihilators'],flush=True)
    atomic_json(output,dict(status='finite_collective_dyadic_dictionary_proposals_complete',
        source_catalog_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        source_points_examined=records,proposals=proposals,verified_candidate_parent_portfolio=parents,
        public_catalog_mutated=False,polynomial_feasibility_NOT_established=True,
        uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',default=[128,256,512,1024]);p.add_argument('--trials',type=int,default=256)
    p.add_argument('--maximum-per-parent',type=int,default=16);a=p.parse_args();run(a.output,a.moduli,a.trials,a.maximum_per_parent)
