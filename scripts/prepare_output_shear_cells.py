"""Prepare all105three-output coordinate shears and relation-cell controls."""
from pathlib import Path
import hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.parity_output_shears import two_target_shear,all_two_target_shears
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(directory):
    source=directory/'round864/literal_gauges7.json';data=json.loads(source.read_text());record,_,_=care_geometry(data,889)
    previous=json.loads((directory/'round882/cover889.json').read_text())
    if previous['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('bound previous obstruction rows required')
    holes=previous['remaining_care_indices'];probe_indices=[holes[i*len(holes)//16]for i in range(16)]
    probes=[previous['teacher_words'][i]^(1<<39)for i in probe_indices]
    header={k:data[k]for k in('format','inputs','outputs','input_words','source','parent_case','parent_proof_sha256','carry_sha256','ancestor_reference_sha256')}
    variants=[]
    for control,targets in all_two_target_shears(7,6):
        codes=tuple(two_target_shear(code,control,targets,7)for code in record['output_codes'])
        if any((a.bit_count()^b.bit_count())%2 for a,b in zip(codes,record['output_codes'])):raise ValueError('carry parity changed')
        bads=[(w&((1<<33)-1))|(two_target_shear(w>>33,control,targets,7)<<33)for w in probes]
        variants.append(dict(output_codes=codes,phase=record['phase'],balance_top_phase=True,
            output_shear=dict(control=control,targets=targets),wrong_probe_words=bads))
    path=directory/'round887/shears7.json'
    atomic_json(path,dict(header,variants=variants,base_case_index=889,base_source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        all105parity_preserving_three_output_shears=True,all_new_outputs_still_counted=7,
        candidates_are_NOT_feasible_QUBOs=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False))
    toy=directory/'round887/toy_controls.json'
    popcounts=[i.bit_count()for i in range(8)]
    atomic_json(toy,dict(format='cryptoqubo.fixed-care-carry-codebook.v1',inputs=3,outputs=1,input_words=list(range(8)),
        variants=[dict(output_codes=[int(v>=2)for v in popcounts]),dict(output_codes=[int(v==3)for v in popcounts])]))
    identity=json.loads((directory/'round860/identity8.json').read_text());n=identity['inputs']+identity['outputs'];terms=[]
    for j,gate in enumerate(identity['known_nonnegative_root_sum']):
        row=[0]*n;c=0
        for offset,values in gate['forms']:
            c+=offset
            for i,a in enumerate(values):row[i]+=a
        row[identity['inputs']+j]=-2;terms.append(dict(constant=c,coefficients=row))
    identity['variants'][0]['seed_integer_root_terms']=terms
    identity_path=directory/'round887/identity8_seeded.json';atomic_json(identity_path,identity)
    jobs=[]
    for name,src,i in(('majority_synthesis',toy,0),('AND3_negative',toy,1),('actual_eight_state_seed',identity_path,0)):
        jobs.append(dict(name=name,threads=1,args=['scripts/synthesize_multioutput_root_cell.py','--source',src.as_posix(),
            '--case-index',str(i),'--output',(directory/'round888'/f'{name}.json').as_posix(),'--seconds','35']))
    atomic_json(directory/'round888_manifest.json',dict(output_directory=(directory/'round888').as_posix(),jobs=jobs))
    # The15control=last shears genuinely alter THREE coordinates whenever
    # the merged bit changes. Pilot these before scheduling the other90.
    jobs=[dict(name=f'output_shear{i}',threads=1,args=['scripts/synthesize_multioutput_root_cell.py','--source',path.as_posix(),
        '--case-index',str(i),'--output',(directory/'round889'/f'cell{i}.json').as_posix(),'--seconds','40'])for i in range(15)]
    atomic_json(directory/'round889_manifest.json',dict(output_directory=(directory/'round889').as_posix(),jobs=jobs))
    print(dict(shears=105,first_pilot=15,positive_controls=2,negative_controls=1,source_sha256=hashlib.sha256(path.read_bytes()).hexdigest()),flush=True)


if __name__=='__main__':run(Path('research_results/compact_campaign_20261001'))
