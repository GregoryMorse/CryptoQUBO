"""Exhaust all 2-/4-torsion two-port folds from the scaled dictionary.

If scale*f=C0+sum(Ci*bi) modulo m, subtract v times this identity from
each decoder. All old columns Ci*v that match BOTH ports disappear;
one new coordinate f carries scale*v. No division by a nonunit is used.
All q**2 choices of v in Z/q squared are checked for q=m/scale in{2,4}.
This grammar is complete for THESE dictionary columns and torsion orders,
not for all coordinate systems, decoders, or QUBOs.
"""
from pathlib import Path
import argparse,hashlib,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.dyadic_boolean_dictionary import scaled_Boolean_dyadic_family
from compiler.affine_decoder_equivalence import decoder_geometry_key
from scripts.probe_small_NAE_merge_charts import canonical_chart
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf,inverse_leaf_fingerprint,SHARED_CATALOG


def folds(parent,maximum_per_order=32):
    if not 1<=maximum_per_order<=128:raise ValueError('bounded candidate emission required')
    audit=verify_shared_leaf(parent);m=parent['modulus'];n=parent['variables'];words=audit['all_zero_words']
    bits=(np.asarray(words,dtype=np.int64)[:,None]>>np.arange(n))&1
    family,metadata=scaled_Boolean_dyadic_family(bits,m)
    source_columns=np.asarray(list(zip(parent['left_weights'],parent['right_weights'])),dtype=np.int64)
    offsets=np.asarray([parent['left_offset'],parent['right_offset']],dtype=np.int64)
    decoded=(offsets+bits@source_columns)%m;seen=set();result=[];counts={};best_retired={};eligibility_counts={};emission_complete=True
    for q in (2,4):
        scale=m//q
        selected=[(i,(row[0]*(scale//row[2])%m,row[1],scale,row[3]))
            for i,row in enumerate(family)if m%q==0 and row[2]<=scale]
        counts[q]=len(selected);best=0
        if not selected:best_retired[q]=0;eligibility_counts[q]=0;continue
        C=np.column_stack([row[0]for _,row in selected])
        choices=[]
        for a in range(q):
            for b in range(q):
                if a==b==0:continue
                retired=(C[1:].T*a%m==source_columns[None,:,0])&(C[1:].T*b%m==source_columns[None,:,1])
                number=retired.sum(axis=1);best=max(best,int(number.max()))
                choices.extend((-int(number[j]),selected[int(j)][1][3],a,b,int(j))for j in np.flatnonzero(number>=2))
        eligibility_counts[q]=len(choices);emitted=0
        for position,(_,_,a,b,j)in enumerate(sorted(choices)):
            dictionary_index,(coefficients,truth,scale,_) = selected[j]
            v=np.asarray([a,b]);new_columns=(source_columns-coefficients[1:,None]*v)%m
            keep=np.flatnonzero(np.any(new_columns!=0,axis=1))
            columns=np.vstack((new_columns[keep],scale*v%m));new_offsets=(offsets-coefficients[0]*v)%m
            new_bits=np.column_stack((bits[:,keep],truth))
            if np.any((new_offsets+new_bits@columns)%m!=decoded):raise AssertionError('scaled cyclic fold changed decoded arithmetic')
            mapped=sorted({sum(int(v)<<i for i,v in enumerate(row))for row in new_bits})
            proposal=dict(modulus=m,source_population='verified_scaled_cyclic_decoder_fold_parent',
                source_fingerprint=inverse_leaf_fingerprint(parent),source_variables=n,proposed_variables=len(columns),
                left_offset=int(new_offsets[0]),right_offset=int(new_offsets[1]),
                left_weights=columns[:,0].tolist(),right_weights=columns[:,1].tolist(),mapped_source_zero_words=mapped,
                semantic_pairs_preserved=audit['unit_pairs'],source_coordinate_hypothesis_words=words,
                source_hypothesis_uses_only_old_energy_zeros=True,all_parent_zero_words_used_for_coordinate_hypothesis=True,
                construction_type='exact_scaled_Boolean_cyclic_subgroup_column_fold_and_new_separator',
                scaled_dictionary_index=dictionary_index,scaled_affine_numerators=coefficients.tolist(),
                Boolean_coordinate_scale=scale,cyclic_subgroup_order=q,two_port_multipliers=[a,b],
                retired_source_axes=[i for i in range(n)if i not in keep],retained_source_axes=keep.tolist(),
                separator_constructed=False,quadraticity_NOT_assumed=True,global_minimality_proved=False)
            key=decoder_geometry_key(canonical_chart(proposal))
            if key not in seen:seen.add(key);result.append(proposal);emitted+=1
            if emitted>=maximum_per_order:
                emission_complete&=position==len(choices)-1;break
        best_retired[q]=best
    return result,dict(metadata,eligible_coordinate_counts_by_torsion_order=counts,
        maximum_retired_columns_by_torsion_order=best_retired,
        qualifying_fold_descriptors_by_torsion_order=eligibility_counts,
        all_two_port_torsion_multipliers_tested=True,fold_eligibility_enumeration_complete=True,
        proposal_emission_complete=emission_complete,maximum_emitted_per_order=maximum_per_order,
        no_fold_is_NOT_QUBO_infeasibility=True)


def run(output,moduli):
    if output.exists():raise ValueError('fresh immutable cyclic-fold report required')
    records=[];proposals=[];parents=[];started=time.monotonic()
    for m in moduli:
        parent=compile_shared_inverse_leaf(m);found,metadata=folds(parent)
        records.append(dict(modulus=m,source_variables=parent['variables'],new_arithmetic_charts=len(found),**metadata));proposals.extend(found)
        if found:parents.append(parent)
        atomic_json(output,dict(status='in_progress',source_points_examined=records,proposals=proposals))
        print(m,len(found),metadata['maximum_retired_columns_by_torsion_order'],flush=True)
    atomic_json(output,dict(status='finite_exact_scaled_cyclic_fold_proposals_complete',source_points_examined=records,
        proposals=proposals,verified_candidate_parent_portfolio=parents,
        source_catalog_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',default=[128,256,512,1024]);a=p.parse_args();run(a.output,a.moduli)
