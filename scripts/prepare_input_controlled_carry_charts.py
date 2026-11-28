"""Exploit equal carry radix weights by nonlinear,input-dependent swaps."""
from pathlib import Path
import hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.parity_output_shears import input_controlled_swap
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(directory):
    source=directory/'round864/literal_gauges7.json';data=json.loads(source.read_text());record,_,_=care_geometry(data,889)
    words=data['input_words'];old=record['output_codes'];full=(1<<len(words))-1
    def signature(codes):
        columns=[sum((code>>j&1)<<i for i,code in enumerate(codes))for j in range(7)]
        return tuple(sorted(min(column,full^column)for column in columns))
    seen={signature(old)};variants=[];skipped=[]
    for control in(32,31):
        for target in range(6):
            codes=tuple(input_controlled_swap(code,w>>control&1,(target,6),7)for w,code in zip(words,old))
            if any(a.bit_count()!=b.bit_count()for a,b in zip(codes,old)):raise ValueError('integer carry count changed')
            key=signature(codes)
            if key in seen:skipped.append((control,target));continue
            seen.add(key);variants.append(dict(output_codes=codes,phase=record['phase'],balance_top_phase=True,
                input_controlled_output_swap=dict(control_input_axis=control,targets=(target,6))))
    header={k:data[k]for k in('format','inputs','outputs','input_words','source','parent_case','parent_proof_sha256','carry_sha256','ancestor_reference_sha256')}
    output=directory/'round899/nonlinear_charts7.json'
    atomic_json(output,dict(header,variants=variants,base_case_index=889,base_source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        arithmetic_invariant='Each changed pair has identical top-bit radix weight;conditional swap preserves integer output count,not merely parity',
        all7output_states_counted=True,constant_offsets_and_old_input_coordinates_unchanged=True,
        skipped_identity_or_output_permutation_NOT_equivalents=skipped,candidates_are_NOT_feasible_QUBOs=True))
    jobs=[dict(name=f'nonlinear_chart{i}',threads=1,args=['scripts/check_actual_carry_gauge.py','--source',output.as_posix(),
        '--case-index',str(i),'--output-directory',(directory/'round900').as_posix()])for i in range(len(variants))]
    atomic_json(directory/'round900_manifest.json',dict(output_directory=(directory/'round900').as_posix(),jobs=jobs))
    print(dict(nonredundant_nonlinear_charts=len(variants),identity_or_symmetry_skips=skipped),flush=True)


if __name__=='__main__':run(Path('research_results/compact_campaign_20261001'))
