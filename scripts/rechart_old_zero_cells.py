"""Existing nonnegative zero cells as Boolean coordinates, no new gadget hunt.

Enumerate every unimodular SINGLE pivot of the 296 canonical old root cells,
retire all decoder-zero states, and retain only fewer counted-port candidates.
All512 old witnesses are mapped; zero equations need resynthesis afterward.
No global minimum or general compiler follows from this finite grammar.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.rechart_collective_release_states import root_form,rechart_cases
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction,replay_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(face_proof,cells,weighted_directory,output,*,maximum_cases=64,maximum_triples=500000):
    started=time.monotonic();face=json.loads(face_proof.read_text());library=json.loads(cells.read_text())
    digest=hashlib.sha256(face_proof.read_bytes()).hexdigest()
    if digest!=library['source_face_sha256']:raise ValueError('different frozen cell source')
    base=dict(face['core_decoder'],selected=tuple(face['zero_face']['selected_zero_words']));n=base['width'];m=base['modulus']
    old=[c for c in library['old_chart_zero_cells'] if c['kind']!='signed_MAJ3_output']
    for axis in range(n):
        d=json.loads((weighted_directory/f'anchor{axis}.json').read_text())
        if d['source_face_sha256']!=digest or d['status']!='complete_anchor':raise ValueError('different or incomplete weighted cell census')
        old.extend(d['old_chart_zero_cells'])
    original=8+sum(bool(v) for v in base['left_weights'])+sum(bool(v) for v in base['right_weights'])
    unique={};totals=dict(root_cells=len(old),unimodular_pivots=0,retiring_derivations=0,rejected_not_fewer_counted_variables=0)
    for index,cell in enumerate(old):
        form=root_form(cell,n)
        for word in base['selected']:
            if form[0]+sum(v*(word>>i&1) for i,v in enumerate(form[1])) not in (0,1):raise ValueError('old zero-cell root is not Boolean on full teacher')
        candidates,stats=rechart_cases(base,(form,));totals['unimodular_pivots']+=stats['unimodular_pairs'];totals['retiring_derivations']+=stats['retiring_derivations']
        for record in candidates:
            if record['target_counted_variables']>=original:
                totals['rejected_not_fewer_counted_variables']+=1;continue
            for derivation in record['derivations']:derivation.update(forms=(form,),old_cell_index=index)
            if record['id'] in unique:unique[record['id']]['derivations'].extend(record['derivations'])
            else:unique[record['id']]=record
    candidates=sorted(unique.values(),key=lambda d:(d['target_counted_variables'],d['id']))
    if not 1<=maximum_cases<=128:raise ValueError('bounded fixed-teacher screening batch required')
    report=dict(format='cryptoqubo.old-root-cell-retiring-recharts.v1',status='screening',source_face_sha256=digest,
        cases=candidates,statistics=totals,original_counted_variables=original,screened_limit=maximum_cases,
        all_single_pivots_enumerated_for_this_known_cell_library=True,public_catalog_mutated=False,
        complete_leaf_or_uniform_compiler_NOT_claimed=True)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    for record in candidates[:maximum_cases]:
        case=record['case']
        if len(case['selected'])!=512:raise ValueError('complete source semantics collided under coordinate projection')
        for word in case['selected']:
            x=(case['left_offset']+sum(v*(word>>i&1) for i,v in enumerate(case['left_weights'])))%m
            y=(case['right_offset']+sum(v*(word>>i&1) for i,v in enumerate(case['right_weights'])))%m
            if x*y%m!=1:raise ValueError('recharted zero became invalid')
        proof=find_parity_cube_obstruction(case,maximum_triples=maximum_triples,maximum_width=25,require_all_invalid=False)
        record.update(exact_proof=proof,status='exact_fixed_teacher_excluded' if proof else 'native_cube_survivor_NOT_LP_feasible')
        if proof:record['independent_scalar_replay']=replay_farkas(case,proof)
        save()
    report['status']='bounded_old_cell_rechart_census_complete';save()
    print(dict(statistics=totals,unique_candidates=len(candidates),screened=min(maximum_cases,len(candidates)),
        survivors=sum(c.get('status')=='native_cube_survivor_NOT_LP_feasible' for c in candidates),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('face-proof','cells','weighted-directory','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum-cases',type=int,default=64);a=p.parse_args()
    run(a.face_proof,a.cells,a.weighted_directory,a.output,maximum_cases=a.maximum_cases)
