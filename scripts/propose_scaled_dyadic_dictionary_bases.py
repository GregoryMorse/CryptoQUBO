"""Finite collective proposals with dyadically SCALED Boolean coordinates.

Uses exact Howell membership and unit-normalized modular annihilators, not
real-field subspaces. All labels, offsets, zero witnesses and non-hidden
coordinates are replayed before a proposal is emitted. No QUBO closure claim.
"""
from pathlib import Path
import argparse,hashlib,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.dyadic_boolean_dictionary import scaled_Boolean_dyadic_family
from compiler.affine_decoder_equivalence import decoder_geometry_key
from scripts.probe_small_NAE_merge_charts import canonical_chart
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf,inverse_leaf_fingerprint,SHARED_CATALOG
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient,solve_power_of_two_modular_linear_system


def proposals(parent,*,trials=128,maximum=12,seed=20261028):
    if not 1<=trials<=512 or not 1<=maximum<=32:raise ValueError('bounded scaled-coordinate search required')
    audit=verify_shared_leaf(parent);n=parent['variables'];m=parent['modulus'];words=audit['all_zero_words']
    bits=(np.asarray(words,dtype=np.int64)[:,None]>>np.arange(n))&1
    family,metadata=scaled_Boolean_dyadic_family(bits,m)
    # Keep every strongest-layer coordinate plus a small low-XOR-support
    # portfolio from each remaining layer. This is NOT exhaustive synthesis.
    indices=[]
    for scale in sorted({row[2]for row in family}):
        group=[i for i,row in enumerate(family)if row[2]==scale]
        indices.extend(group[:256 if scale==1 else 32])
    family=[family[i]for i in indices]
    C=np.column_stack([row[0]for row in family]);truth=np.column_stack([row[1]for row in family])
    scales=np.asarray([row[2]for row in family],dtype=np.int64);V=C[1:]
    B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits));source=compile_full_rank_power_two_quotient(B.tolist(),m)
    decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+
        bits@np.asarray(list(zip(parent['left_weights'],parent['right_weights']))))%m
    T=np.column_stack([source.coefficients(decoded[:,j].tolist())for j in range(2)])
    rng=np.random.default_rng(seed);seen=set();found=[];normal_failures=membership_failures=0;attempts=0
    lower=(audit['unit_pairs']-1).bit_length()
    for k in (n-1,n-2):
        if k<lower or k<1:continue
        for trial in range(trials):
            attempts+=1;count=max(0,k-2)
            sampled=rng.choice(len(family),size=count,replace=False)
            rows=np.vstack((T[1:].T,V[:,sampled].T)).tolist();rhs=[0]*len(rows)
            anchor=int(rng.integers(n));fixed=[int(j==anchor)for j in range(n)]
            rows.append(fixed);rhs.append(1)
            if trial%2 and n>1:
                zero=int(rng.choice([j for j in range(n)if j!=anchor]));rows.append([int(j==zero)for j in range(n)]);rhs.append(0)
            solved=solve_power_of_two_modular_linear_system(rows,rhs,m)
            if solved is None:normal_failures+=1;continue
            H=np.asarray(solved.particular,dtype=np.int64)
            residual=H@V%m;adjust=np.ones(len(family),dtype=np.int64)
            for i,value in enumerate(residual):
                v=int(value)
                if v:adjust[i]=m//(v&-v)
            effective=scales*adjust;roots=np.flatnonzero(effective<m)
            if len(roots)<k:continue
            columns=V*adjust[None,:]%m;constants=C[0]*adjust%m
            if np.any(H@columns[:,roots]%m):raise AssertionError('scaled annihilator identity failed')
            for variant in range(12):
                if variant==0:
                    ordered=sorted(map(int,roots),key=lambda i:(int(effective[i]),family[i][3],i));selected=np.asarray(ordered[:k])
                else:
                    alpha=(.5,1.,2.)[(variant-1)%3];probabilities=effective[roots].astype(float)**(-alpha);probabilities/=probabilities.sum()
                    selected=rng.choice(roots,size=k,replace=False,p=probabilities)
                A=columns[:,selected].tolist();weights=[]
                for j in range(2):
                    result=solve_power_of_two_modular_linear_system(A,T[1:,j].tolist(),m)
                    if result is None:break
                    weights.append(result.particular)
                if len(weights)!=2:membership_failures+=1;continue
                Z=np.asarray(weights,dtype=np.int64).T
                W=Z*effective[selected,None]%m;offsets=(T[0]-constants[selected]@Z)%m
                keep=np.flatnonzero(np.any(W!=0,axis=1));selected=selected[keep];W=W[keep]
                new_bits=truth[:,selected]
                if np.any((offsets+new_bits@W)%m!=decoded):raise AssertionError('scaled-coordinate ring readout changed arithmetic')
                mapped=sorted({sum(int(v)<<j for j,v in enumerate(row))for row in new_bits})
                proposal=dict(modulus=m,source_population='verified_scaled_dyadic_dictionary_parent',
                    source_fingerprint=inverse_leaf_fingerprint(parent),source_variables=n,proposed_variables=len(selected),
                    left_offset=int(offsets[0]),right_offset=int(offsets[1]),left_weights=W[:,0].tolist(),right_weights=W[:,1].tolist(),
                    mapped_source_zero_words=mapped,semantic_pairs_preserved=audit['unit_pairs'],
                    source_coordinate_hypothesis_words=words,source_hypothesis_uses_only_old_energy_zeros=True,
                    all_parent_zero_words_used_for_coordinate_hypothesis=True,
                    construction_type='collective_scaled_dyadic_Boolean_dictionary_and_Howell_readout',
                    collective_scaled_dictionary_indices=selected.tolist(),
                    selected_source_affine_numerators=C[:,selected].tolist(),
                    selected_minimum_dyadic_scales=scales[selected].tolist(),
                    selected_effective_dyadic_scales=effective[selected].tolist(),
                    modular_annihilator=H.tolist(),coefficient_identity_modulus=m,
                    separator_constructed=False,quadraticity_NOT_assumed=True,
                    projection_enumeration_complete=False,global_minimality_proved=False)
                key=decoder_geometry_key(canonical_chart(proposal))
                if key not in seen:seen.add(key);found.append(proposal)
                if len(found)>=maximum:break
            if len(found)>=maximum:break
        if len(found)>=maximum:break
    return found,dict(metadata,dictionary_functions_searched=len(family),random_trials=attempts,
        failed_unit_normal_queries=normal_failures,failed_exact_readout_queries=membership_failures,
        finite_basis_search_NOT_exhaustive=True)


def run(output,moduli,trials=128):
    if output.exists():raise ValueError('fresh scaled dyadic proposal report required')
    records=[];points=[];parents=[];started=time.monotonic()
    for m in moduli:
        parent=compile_shared_inverse_leaf(m);found,details=proposals(parent,trials=trials)
        records.append(dict(modulus=m,source_variables=parent['variables'],new_arithmetic_charts=len(found),**details));points.extend(found)
        if found:parents.append(parent)
        atomic_json(output,dict(status='in_progress',source_points_examined=records,proposals=points))
        print(m,parent['variables'],details['minimum_scale_counts'],len(found),flush=True)
    atomic_json(output,dict(status='finite_scaled_dyadic_dictionary_proposals_complete',source_points_examined=records,
        proposals=points,verified_candidate_parent_portfolio=parents,
        source_catalog_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',default=[128,256,512,1024]);p.add_argument('--trials',type=int,default=128)
    a=p.parse_args();run(a.output,a.moduli,a.trials)
