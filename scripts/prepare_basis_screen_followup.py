"""Follow promising coefficient screens and unresolved retiring teachers.

Screened coefficient values are numeric selection heuristics only. The next
jobs use unrestricted feasibility followed by complete-cube checks and exact
integer recovery. No screen or generated manifest changes the public catalog.
"""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,screens,manifest,*,maximum_numeric_floor=6,seconds=55):
    if not 10<=seconds<=150 or not 1<=maximum_numeric_floor<=64:raise ValueError('finite followup budget required')
    data=json.loads(source.read_text())
    if not data['all_matching_geometries_materialized']:raise ValueError('complete finite decoder census required')
    by_id={r['id']:(i,r)for i,r in enumerate(data['cases'])};chosen={};status_counts={}
    for directory in screens:
        for path in sorted(directory.glob('case*.json')):
            result=json.loads(path.read_text());status=result['status'];status_counts[status]=status_counts.get(status,0)+1
            if result['case_id']not in by_id:raise ValueError('screen belongs to another census')
            i,record=by_id[result['case_id']]
            if result['case']!=record['case']or result['source_face_sha256']!=data['source_face_sha256']:
                raise ValueError('screen required teacher or parent changed')
            if status=='exact_fixed_teacher_infeasible':continue
            if status!='sampled_numeric_coefficient_floor_above_target_NOT_exact':raise ValueError('unexpected screen status:review before selecting')
            retiring=any(d['retired_axes']for d in record['derivations'])
            if retiring or result['sampled_numeric_coefficient_floor']<=maximum_numeric_floor+1e-7:
                chosen[i]=dict(record=record,screen=path.as_posix(),screen_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                    reason='native_state_retirement_feasibility'if retiring else 'potential_coefficient_improvement',retiring=retiring)
    output=manifest.parent/manifest.stem.removesuffix('_manifest');jobs=[]
    for i,info in sorted(chosen.items()):
        args=['scripts/probe_reduced_phase_one_rechart.py','--source',source.as_posix(),'--case-index',str(i),
            '--seconds',str(seconds),'--full-cube','--lp-method','1','--output',(output/f'case{i}.json').as_posix()]
        if not info['retiring']:args+=['--coefficient-screen',str(maximum_numeric_floor)]
        jobs.append(dict(name=f'full_basis_case{i}',threads=1,args=args))
    report=dict(output_directory=output.as_posix(),jobs=jobs,selected={str(i):{k:v for k,v in r.items()if k!='record'}for i,r in chosen.items()},
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),input_status_counts=status_counts,
        public_catalog_mutated=False,all_selection_floors_numeric_NOT_exact=True)
    atomic_json(manifest,report);print(dict(jobs=len(jobs),retiring=sum(r['retiring']for r in chosen.values()),
        input_status_counts=status_counts),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--screen-directory',type=Path,action='append',required=True)
    p.add_argument('--manifest',type=Path,required=True);p.add_argument('--maximum-numeric-floor',type=int,default=6)
    p.add_argument('--seconds',type=int,default=55);a=p.parse_args()
    run(a.source,a.screen_directory,a.manifest,maximum_numeric_floor=a.maximum_numeric_floor,seconds=a.seconds)
