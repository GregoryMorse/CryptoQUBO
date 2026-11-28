"""Price measured missing interactions, then test their exact Boolean basis moves.

New roots are independently replayed and added to the nonnegative cell cone.
Only single/pair changes involving a genuinely new root receive decoder scans;
all old states must remain counted or be explicitly retired. The output is a
finite arithmetic candidate set, not QUBO feasibility or a width recurrence.
"""
from pathlib import Path
import argparse,hashlib,json,math,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.decompose_verified_root_cells import root_penalty,solve_prepared
from scripts.rechart_collective_release_states import rechart_cases
from scripts.rechart_pair_port_cells import port_hits,port_descriptor
from scripts.rechart_pair_zero_cells import chart_columns,descriptor_record
from scripts.verify_collective_release_rechart import verify_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(library,root_reports,output,*,maximum_counted=40,maximum_cases=256):
    started=time.monotonic();data=json.loads(library.read_text());case=data['case'];n=case['width']
    old_count=len(data['cells']);seen={tuple(c['coefficients']) for c in data['cells']};added=[]
    for path in root_reports:
        report=json.loads(path.read_text())
        if report['status']!='exact_new_integer_root_cell':continue
        if report['case']!=case:raise ValueError('root belongs to another chart')
        c,row=report['root']
        if (len(row)!=n or type(c) is not int or any(type(v) is not int for v in row) or
                any(c+sum(v*(w>>i&1) for i,v in enumerate(row)) not in (0,1) for w in case['selected'])):
            raise ValueError('new root failed exact source replay')
        polynomial=root_penalty(c,row);divisor=math.gcd(*polynomial)
        if not divisor:continue
        q=tuple(v//divisor for v in polynomial)
        if q in seen:continue
        seen.add(q);added.append(len(data['cells']))
        data['cells'].append(dict(root=(c,row),coefficients=q,positive_divisor=divisor,
            origins=[dict(kind='targeted_missing_interaction',source=path.as_posix(),sha256=hashlib.sha256(path.read_bytes()).hexdigest())]))
    data['parent_library_sha256']=hashlib.sha256(library.read_bytes()).hexdigest();data['added_root_indices']=added
    cone_path=output.with_name(output.stem+'_cone.json');solve_prepared(data,cone_path,seconds=40)
    forms=tuple((c['root'][0],tuple(c['root'][1])) for c in data['cells']);columns=chart_columns(case,forms)
    candidates={};raw=0
    for index in added:
        records,_=rechart_cases(case,(forms[index],),require_retirement=False)
        for record in records:
            if record['target_counted_variables']>maximum_counted:continue
            for d in record['derivations']:d.update(forms=(forms[index],),new_root_indices=(index,))
            candidates[record['id']]=record
    for pair,pivots,count in port_hits(case,forms,maximum_counted=maximum_counted,
            allow_retirement=True,required_indices=tuple(added)) if added else ():
        raw+=1;key,score,d=port_descriptor(case,forms,columns,pair,pivots,allow_retirement=True)
        record=descriptor_record(case,key,score,d)
        if record['id'] in candidates:candidates[record['id']]['derivations'].append(d)
        else:candidates[record['id']]=record
    ranked=sorted(candidates.values(),key=lambda r:(r['target_counted_variables'],
        bool(r['derivations'][0]['retired_axes']),len({i for _,row in r['derivations'][0]['forms'] for i,v in enumerate(row) if v}),r['id']))
    checks=[]
    for record in ranked[:maximum_cases]:checks.append(verify_record(case,record['derivations'][0]['forms'],record))
    result=dict(format='cryptoqubo.targeted-root-basis-extension.v1',status='finite_arithmetic_basis_scan_NOT_QUBO_feasibility',
        source_face_sha256=data['source_face_sha256'],source_case=case,old_root_cells=old_count,
        new_root_cells=len(added),total_root_cells=len(forms),new_root_indices=added,
        new_root_supports=[[i for i,v in enumerate(forms[k][1]) if v]for k in added],
        raw_pair_derivations=raw,total_unique_candidate_geometries=len(candidates),
        maximum_counted=maximum_counted,cases=ranked[:maximum_cases],decoder_replays=checks,
        cell_cone_report=cone_path.as_posix(),cell_cone_status=data['status'],
        native_retirement_does_NOT_prove_QUBO_feasibility=True,public_catalog_mutated=False,
        uniform_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(status=result['status'],added=len(added),geometries=len(candidates),cone=data['status'],seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--library',type=Path,required=True)
    p.add_argument('--root-reports',type=Path,nargs='+',required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--maximum-counted',type=int,default=40);p.add_argument('--maximum-cases',type=int,default=256)
    a=p.parse_args();run(a.library,a.root_reports,a.output,maximum_counted=a.maximum_counted,maximum_cases=a.maximum_cases)
