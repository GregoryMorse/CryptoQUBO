"""Transfer exact28pair-merge obstructions and select genuinely new gauges.

All924single-existing-input XOR gauges are represented compactly. A cubic
moment identity transfers old proofs whenever possible. Remaining choices
are UNRESOLVED,not feasible;only a bounded,explicitly labelled pilot is
scheduled for fresh rank/LP checks.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.quadratic_obstruction_gauge import anchored_cubic_moments
from scripts.solve_streamed_carry_codebook import replay_dual
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase


def run(source,zero_results,LP_results,carry,output,report_output,manifest,*,maximum_pilot=84):
    if not 1<=maximum_pilot<=128:raise ValueError('bounded1..128case pilot required')
    started=time.monotonic();base=json.loads(source.read_text());actual=json.loads(carry.read_text());digest=hashlib.sha256(source.read_bytes()).hexdigest()
    if(base['inputs']!=33 or base['outputs']!=7 or len(base['variants'])!=28 or actual['outputs']!=8):raise ValueError('explicit actual8state pair-merge family required')
    variants=[];transferred=[];unresolved=[];certificates=[];matrices=[];options={};canonical=[]
    fullmask=(1<<len(base['input_words']))-1
    input_columns=[sum((w>>axis&1)<<j for j,w in enumerate(base['input_words']))for axis in range(33)]
    for i,old in enumerate(base['variants']):
        direct=json.loads((zero_results/f'case{i}.json').read_text())
        if direct['status']=='exact_fixed_collective_teacher_zero_closure_infeasible':
            c=direct['certificate'];cert=dict(positive_rhs=c['positive_wrong_weight'],
                inequality_word_weights=[(c['wrong_word'],c['positive_wrong_weight'])],zero_word_weights=[(w,-a)for w,a in c['zero_word_weights']])
            proof_path=zero_results/f'case{i}.json'
        else:
            direct=json.loads((LP_results/f'case{i}.json').read_text());proof_path=LP_results/f'case{i}.json'
            if direct['status']!='exact_fixed_teacher_conditional_QUBO_infeasible':raise ValueError('all base cases need actual exact negative certificates')
            cert=direct['exact_infeasibility']
        if direct['source_sha256']!=digest or direct['case_index']!=i:raise ValueError('base negative is source/case misbound')
        replay_dual(base,i,cert);points=[*cert['inequality_word_weights'],*cert['zero_word_weights']]
        M=anchored_cubic_moments(points,33,40,39);matrices.append(M)
        certificates.append(dict(base_case_index=i,proof=proof_path.as_posix(),proof_sha256=hashlib.sha256(proof_path.read_bytes()).hexdigest(),certificate=cert))
        support=set()
        for j in old['merged_pair']:
            for _,row in actual['cells'][j]['forms']:support.update(k for k,a in enumerate(row)if a)
        candidates=[]
        output_columns=[sum((code>>axis&1)<<j for j,code in enumerate(old['output_codes']))for axis in range(7)]
        for axis in range(33):
            phase=list(old['phase']);phase[axis+1]^=1;index=len(variants)
            variants.append(dict(seed=0,kernel=old['kernel'],base_case_index=i,base_codebook_index=i,xor_input_axis=axis,xor_output_axis=6,
                phase=phase,balance_top_phase=True,port_accounting=balance_promoted_top_phase(base['parent_case'],tuple(phase),7)))
            changed=(*output_columns[:6],output_columns[6]^input_columns[axis])
            canonical.append(tuple(sorted(min(v,fullmask^v)for v in changed)))
            nonzero=sum(v!=0 for v in M[axis]);quality=(int(axis not in support),nonzero,sum(abs(v)for v in M[axis]),axis)
            if not nonzero:transferred.append(index)
            else:unresolved.append(index);candidates.append((quality,index))
        options[i]=[v for _,v in sorted(candidates)]
    negative_classes={canonical[i]for i in transferred}
    symmetry_excluded=[i for i in unresolved if canonical[i]in negative_classes]
    selected=[];selected_classes=set()
    # Round-robin keeps every merged pair represented before adding variants
    # from a single apparently promising pair. This is scheduling,not proof.
    for depth in range(33):
        for i in range(28):
            if len(options[i])>depth:
                candidate=options[i][depth];key=canonical[candidate]
                if key not in negative_classes and key not in selected_classes:
                    selected.append(candidate);selected_classes.add(key)
            if len(selected)>=maximum_pilot:break
        if len(selected)>=maximum_pilot:break
    data=dict(base,variants=variants,base_codebooks=[v['output_codes']for v in base['variants']],
        base_pair_source_sha256=digest,all924single_input_literal_gauges_represented=True,
        candidate_family='28pair-XOR merges times33single input-bit corrections;not all nonlinear coordinate changes')
    atomic_json(output,data);directory=manifest.parent/manifest.stem.removesuffix('_manifest')
    jobs=[dict(name=f'obstruction_guided_gauge{i}',threads=1,args=['scripts/check_actual_carry_gauge.py',
        '--source',output.as_posix(),'--case-index',str(i),'--output-directory',directory.as_posix()])for i in selected]
    atomic_json(manifest,dict(output_directory=directory.as_posix(),jobs=jobs))
    result=dict(format='cryptoqubo.cubic-obstruction-guided-carry-gauges.v1',status='exact_transfers_and_bounded_unresolved_pilot_prepared',
        base_source_sha256=digest,gauge_source_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
        all_base_negatives_replayed_with_integer_moments=True,base_certificates=certificates,anchored_cubic_moment_matrices=matrices,
        proposed_gauges=len(variants),exactly_transferred_negative_variants=transferred,
        additional_output_permutation_NOT_equivalent_negative_variants=symmetry_excluded,
        nonredundant_unresolved_teacher_classes=len({canonical[i]for i in unresolved if canonical[i]not in negative_classes}),
        all_selected_teachers_distinct_mod_output_permutation_NOT=True,
        unresolved_variants=unresolved,selected_pilot_variants=selected,all_untransferred_are_NOT_feasible=True,
        mathematical_identity='z XOR x_i=z+x_i-2z*x_i;only anchored cubic moments can change quadratic cancellation',
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(report_output,result);print({k:len(result[k])if isinstance(result[k],list)else result[k]for k in('status','proposed_gauges','exactly_transferred_negative_variants','additional_output_permutation_NOT_equivalent_negative_variants','nonredundant_unresolved_teacher_classes','unresolved_variants','selected_pilot_variants','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','zero-results','LP-results','carry','output','report-output','manifest'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum-pilot',type=int,default=84);a=p.parse_args()
    run(a.source,a.zero_results,a.LP_results,a.carry,a.output,a.report_output,a.manifest,maximum_pilot=a.maximum_pilot)
