"""Prepare bounded feasibility-first LP jobs for an untruncated finite census.

Previously screened cases are excluded by their full decoder/teacher identity,
not by their indices or scores. Small source shards avoid reparsing the whole
census for every solve. Each shard is bound to the immutable full census.
Numeric coefficient floors are screening data,never exact infeasibility.
"""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def unfinished_cases(source,prior,*,retirement='nonretiring'):
    if retirement not in ('nonretiring','retiring'):raise ValueError('explicit retirement grammar required')
    if (source.get('status')!='complete_finite_decoder_census_NOT_QUBO_feasibility'
            or not source.get('all_matching_geometries_materialized')
            or len(source['cases'])!=source['total_unique_matching_geometries']):
        raise ValueError('untruncated complete finite geometry census required')
    old={}
    for report in prior:
        if report['source_face_sha256']!=source['source_face_sha256']:raise ValueError('different parent care charts')
        for record in report['cases']:
            if record['id'] in old and old[record['id']]!=record['case']:raise ValueError('conflicting same-ID cases')
            old[record['id']]=record['case']
    seen=set();todo=[];excluded=0;retiring=0;nonretiring=0;outside=0
    for i,record in enumerate(source['cases']):
        if record['id'] in seen:raise ValueError('duplicate geometry in complete source')
        seen.add(record['id'])
        is_retiring=any(d['retired_axes']for d in record['derivations'])
        retiring+=int(is_retiring);nonretiring+=int(not is_retiring)
        if is_retiring!=(retirement=='retiring'):outside+=1;continue
        if record['id'] in old:
            if old[record['id']]!=record['case']:raise ValueError('same-ID case changed since previous screen')
            excluded+=1;continue
        todo.append((i,record))
    if set(old)-seen:raise ValueError('prior geometry missing from claimed complete source')
    return todo,dict(retirement_mode=retirement,previous_selected_cases_excluded=excluded,
        total_retiring_geometries=retiring,total_nonretiring_geometries=nonretiring,
        geometries_outside_requested_retirement_mode=outside,new_selected_cases=len(todo),
        full_decoder_ID_and_teacher_deduplication=True)


def run(source_path,priors,manifest,*,seconds=30,coefficient_screen=2,shard_size=32,retirement='nonretiring'):
    if not 10<=seconds<=150 or not 1<=coefficient_screen<=64 or not 1<=shard_size<=64:
        raise ValueError('finite LP screen budget required')
    source=json.loads(source_path.read_text());prior=[json.loads(p.read_text())for p in priors]
    todo,audit=unfinished_cases(source,prior,retirement=retirement)
    if len(todo)>20000:raise ValueError('finite20000geometry guard reached')
    output=manifest.parent/manifest.stem.removesuffix('_manifest');jobs=[]
    for start in range(0,len(todo),shard_size):
        selected=todo[start:start+shard_size];shard=output/'sources'/f'batch{start//shard_size}.json'
        atomic_json(shard,dict(source,cases=[r for _,r in selected],
            origin_full_census=source_path.as_posix(),origin_full_census_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),
            origin_full_census_indices=[i for i,_ in selected],all_matching_geometries_materialized=False,
            complete_source_is_in_origin_file_NOT_this_shard=True))
        for j,(i,record)in enumerate(selected):
            jobs.append(dict(name=f'{retirement}_basis_case{i}',threads=1,args=[
                'scripts/probe_reduced_phase_one_rechart.py','--source',shard.as_posix(),'--case-index',str(j),
                '--seconds',str(seconds),'--full-cube','--numeric-only','--coefficient-screen',str(coefficient_screen),
                '--lp-method','1','--output',(output/f'case{i}.json').as_posix()]))
    report=dict(output_directory=output.as_posix(),jobs=jobs,preparation_audit=audit,
        full_census_sha256=hashlib.sha256(source_path.read_bytes()).hexdigest(),
        numeric_screen_is_NOT_exact_coefficient_infeasibility=True,public_catalog_mutated=False)
    atomic_json(manifest,report);print(dict(jobs=len(jobs),**audit),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--prior',type=Path,action='append',default=[]);p.add_argument('--manifest',type=Path,required=True)
    p.add_argument('--seconds',type=int,default=30);p.add_argument('--coefficient-screen',type=int,default=2)
    p.add_argument('--retirement',choices=('nonretiring','retiring'),default='nonretiring')
    a=p.parse_args();run(a.source,a.prior,a.manifest,seconds=a.seconds,
        coefficient_screen=a.coefficient_screen,retirement=a.retirement)
