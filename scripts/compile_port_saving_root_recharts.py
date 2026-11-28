"""Construct COPY-port savings using existing zero cells, without coefficient solves.

Do NOT project out a native state: its QUBO interactions are retained. Only
duplicate operand ports disappear. Integer-affine domain repair proves the
transferred polynomial sound; full integer cube, inverse-prefix and actual
COPY/offset export audits remain mandatory. No uniform-width theorem follows.
"""
from pathlib import Path
import argparse, hashlib, json, sys, time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.rechart_collective_release_states import root_form,rechart_cases
from scripts.verify_collective_release_rechart import verify_record
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.audit_joint_collective_incumbent import prefix_coverage
from scripts.polish_projected_six_star_core import export_audited_core
from sat_qubo.integer_qubo_rechart import boolean_root_coordinate_pullback,permute_qubo_coordinates


def port_saving_candidates(base,cells):
    original=8+sum(map(bool,base['left_weights']))+sum(map(bool,base['right_weights']))
    unique={};stats=dict(root_cells=len(cells),unimodular_pivots=0,port_saving_derivations=0)
    for index,cell in enumerate(cells):
        form=root_form(cell,base['width'])
        for word in base['selected']:
            if form[0]+sum(v*(word>>i&1) for i,v in enumerate(form[1])) not in (0,1):
                raise ValueError('root cell is not Boolean on every required source zero')
        records,counts=rechart_cases(base,(form,),require_retirement=False)
        stats['unimodular_pivots']+=counts['unimodular_pairs']
        for record in records:
            if record['case']['width']!=base['width'] or record['target_counted_variables']>=original:continue
            for d in record['derivations']:d.update(forms=(form,),old_cell_index=index)
            stats['port_saving_derivations']+=len(record['derivations'])
            if record['id'] in unique:unique[record['id']]['derivations'].extend(record['derivations'])
            else:unique[record['id']]=record
    return sorted(unique.values(),key=lambda r:(r['target_counted_variables'],r['id'])),stats


def compile_record(base,source_q,record):
    """Pure algebraic candidate compiler; caller must independently audit it."""
    d=record['derivations'][0]
    if d['retired_axes'] or len(d['pivots'])!=1 or sorted(d['kept_old_axes'])!=list(range(base['width'])):
        raise ValueError('one-root invertible rechart with NO native projection required')
    offset,row=d['forms'][0]
    q,proof=boolean_root_coordinate_pullback(source_q,d['pivots'][0],row,offset)
    return permute_qubo_coordinates(q,d['kept_old_axes']),proof


def run(reference,face_proof,cells,weighted_directory,output):
    started=time.monotonic();source=json.loads(reference.read_text());face=json.loads(face_proof.read_text())
    library=json.loads(cells.read_text());digest=hashlib.sha256(face_proof.read_bytes()).hexdigest()
    if (face['source_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
            or library['source_face_sha256']!=digest):raise ValueError('different frozen source')
    base=dict(face['core_decoder'],selected=tuple(face['zero_face']['selected_zero_words']))
    if base['width']!=25 or base['modulus']!=8192:raise ValueError('finite measured25-state source required')
    old=[c for c in library['old_chart_zero_cells'] if c['kind']!='signed_MAJ3_output']
    for axis in range(base['width']):
        data=json.loads((weighted_directory/f'anchor{axis}.json').read_text())
        if data['source_face_sha256']!=digest or data['status']!='complete_anchor':raise ValueError('different weighted census')
        old.extend(data['old_chart_zero_cells'])
    records,stats=port_saving_candidates(base,old)
    report=dict(format='cryptoqubo.root-cell-COPY-port-saving.v1',status='algebraic_candidates',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),source_face_sha256=digest,
        reference=reference.as_posix(),source_case=base,statistics=stats,cases=records,
        coefficient_solver_used=False,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save();q=tuple(source['core_coefficients'])
    bad,source_audit=HalfCubeOracle(base).scan(q,exact=True)
    if bad or source_audit['status']!='verified':raise ValueError('source full integer cube failed')
    if set(source_audit['all_zero_words'])!=set(base['selected']):raise ValueError('source zero chart changed')
    report['independent_source_integer_audit']=source_audit;save()
    for record in records:
        case=record['case'];record['independent_decoder_replay']=verify_record(base,record['derivations'][0]['forms'],record)
        child,proof=compile_record(base,q,record)
        record.update(status='constructed_pending_full_integer_audit',core_coefficients=child,algebraic_transfer=proof);save()
        bad,audit=HalfCubeOracle(case).scan(child,exact=True)
        if bad or audit['status']!='verified':raise ValueError('transferred whole integer cube failed')
        if set(audit['all_zero_words'])!=set(case['selected']):raise ValueError('invertible pullback zero set differs')
        coverage=prefix_coverage(case,audit['all_zero_words'])
        if coverage['missing'] or coverage['covered']!=512:raise ValueError('lost inverse-prefix coverage')
        leaf,physical=export_audited_core(case,child,audit)
        if physical['existing_variables']!=record['target_counted_variables']:raise ValueError('operand port accounting failed')
        record.update(status='verified_integer_finite_port_saving_leaf',integer_audit=audit,prefix_coverage=coverage,
            shared_leaf=leaf,disjoint_leaf=physical,actual_maxQ=physical['max_abs_coefficient'],
            independent_publication_replay_STILL_REQUIRED=True);save()
    report['status']='finite_solver_free_port_savings_verified';save()
    print(dict(status=report['status'],statistics=stats,results=[(r['target_counted_variables'],r.get('actual_maxQ')) for r in records],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','face-proof','cells','weighted-directory','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.reference,a.face_proof,a.cells,a.weighted_directory,a.output)
