"""Prepare a finite nonredundant scan after replaying earlier exclusions."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
import numpy as np
from compiler.quadratic_obstruction_gauge import transfer_certificate
from scripts.solve_streamed_carry_codebook import replay_dual
from scripts.filter_projected_teacher_zero_closure import replay as replay_row
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.synthesize_affine_teacher_root import verify_dual
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(directory,manifest):
    source=directory/'round864/literal_gauges7.json';data=json.loads(source.read_text());digest=hashlib.sha256(source.read_bytes()).hexdigest()
    base=json.loads((directory/'round860/pair_merges7.json').read_text());transfer=json.loads((directory/'round864/cubic_transfer.json').read_text())
    if transfer['gauge_source_sha256']!=digest or transfer['base_source_sha256']!=hashlib.sha256((directory/'round860/pair_merges7.json').read_bytes()).hexdigest():
        raise ValueError('bound earlier proofs required')
    certs={i['base_case_index']:i['certificate']for i in transfer['base_certificates']};skip=set()
    for i in transfer['exactly_transferred_negative_variants']:
        variant=data['variants'][i];replay_dual(data,i,transfer_certificate(certs[variant['base_case_index']],variant['xor_input_axis'],39));skip.add(i)
    for path in(directory/'round865').glob('*.json'):
        record=json.loads(path.read_text());status=record.get('status')
        if status not in('exact_fixed_collective_teacher_zero_closure_infeasible','exact_fixed_teacher_conditional_QUBO_infeasible'):continue
        if record['source_sha256']!=digest:raise ValueError('pilot source changed')
        if status=='exact_fixed_collective_teacher_zero_closure_infeasible':replay_row(data,record['case_index'],record['certificate'])
        else:replay_dual(data,record['case_index'],record['exact_infeasibility'])
        skip.add(record['case_index'])
    for i in(595,873,889):
        record=json.loads((directory/f'round879/root{i}.json').read_text());_,teacher,_=care_geometry(data,i)
        if record['source_sha256']!=digest or record['case_index']!=i:raise ValueError('root pilot source changed')
        A=np.asarray([[1,*(w>>j&1 for j in range(40))]for w in sorted(teacher)],dtype=np.int64)
        verify_dual(A,40,record['certificate']);skip.add(i)
    indices=[i for i in range(len(data['variants']))if i not in skip]
    output_dir=manifest.parent/manifest.stem.removesuffix('_manifest');jobs=[]
    for j,start in enumerate(range(0,len(indices),32)):
        chunk=indices[start:start+32]
        jobs.append(dict(name=f'full_teacher_root_batch{j}',threads=1,args=['scripts/synthesize_affine_teacher_root.py',
            '--source',source.as_posix(),'--case-indices',','.join(map(str,chunk)),'--output-directory',output_dir.as_posix(),
            '--output',(output_dir/f'batch{j}.json').as_posix(),'--seconds','12','--batch-seconds','90']))
    atomic_json(manifest,dict(output_directory=output_dir.as_posix(),jobs=jobs))
    report=dict(source_sha256=digest,total_teachers=len(data['variants']),exactly_replayed_skips=sorted(skip),
        remaining_scoped_teachers=len(indices),batch_jobs=len(jobs),new_leaf_proved=False,
        scope='Remaining single-input-XOR corrections of one actual8-output teacher,one last-output separating integer adjacent root;not all7-output cells')
    atomic_json(manifest.with_suffix('.preparation.json'),report);print({k:report[k]for k in('total_teachers','remaining_scoped_teachers','batch_jobs')},flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--directory',type=Path,default=Path('research_results/compact_campaign_20261001'))
    p.add_argument('--manifest',type=Path,default=Path('research_results/compact_campaign_20261001/round880_manifest.json'))
    a=p.parse_args();run(a.directory,a.manifest)
