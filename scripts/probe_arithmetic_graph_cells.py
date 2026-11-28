"""Directly synthesize the three surviving arithmetic-compatible local graphs."""
from pathlib import Path
import argparse,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.arithmetic_graph_cells import problem,solve,solve_sat,readouts
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from compiler.semantic_cell_replacement import prepare_projection
from compiler.relation_cell_replacement import candidate
from compiler.popcount_relation_cell import absorb_unused_by_free_high_orbit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output,seconds,engine='sat',transfer=None,full_ring=False,redundant_outputs=False,only_modulus=None):
    validate_current_catalog()
    if output.exists()or not 5<=seconds<=75:raise ValueError('fresh bounded three-exception graph campaign required')
    source=ROOT/'research_results/compact_campaign_20261001/round2564/locality.json';old=json.loads(source.read_bytes())
    if(old['source_catalog_sha256']!=EXPECTED or not old['all_selected_blocks_visited']
            or any(not r['all_input_scopes_checked']or r['row_budget_unresolved']for r in old['records'])):
        raise ValueError('complete exact locality census required')
    todo=[(r,s)for r in old['records']for s in r['arithmetic_possible_scopes']]
    if len(todo)!=3:raise ValueError('reviewed three arithmetic exceptions changed')
    if redundant_outputs and (engine!='sat' or not full_ring):
        raise ValueError('redundant-output campaign requires SAT and the full ring')
    catalog=FiniteRelationCellCatalog();report=dict(status='joint_arithmetic_graph_running',source_catalog_sha256=EXPECTED,
        source_locality_sha256=sha(source),records=[],verified_candidates=[],modular_catalog_mutated=False,
        scope='Two new Boolean outputs, all retained affine columns with within-pattern equalities; not all coordinate systems.',
        redundant_outputs_allowed=redundant_outputs,
        uniform_linear_compiler_proved=False,global_infeasibility_NOT_claimed=True)
    started=time.monotonic();rule_bank=[]
    if transfer is not None:
        import numpy as np
        saved=json.loads(transfer.read_bytes())
        for row in saved['records']:
            for rule in row['solve'].get('implication_certificates',[]):
                S=sum(1<<w for w in rule['required_zero_points']);bad=rule['implied_zero_point']
                if np.any(((catalog.Z&np.uint64(S))==np.uint64(S))&((catalog.Z&np.uint64(1<<bad))==0)):
                    raise ValueError('transferred zero implication failed every-facet independent replay')
                rule_bank.append(rule)
        report['transferred_rule_source_sha256']=sha(transfer);report['transferred_rules']=len(rule_bank)
    for oldrow,scope in todo:
        if only_modulus is not None and oldrow['modulus']!=only_modulus:continue
        parent=compile_shared_inverse_leaf(oldrow['modulus']);projection=prepare_projection(parent,oldrow['axes'],joint=True)
        data=problem(projection,scope['inputs'],scope['nonlinear_monomial_coefficients'],scale=1 if full_ring else None)
        row=dict(modulus=parent['modulus'],axes=oldrow['axes'],inputs=scope['inputs'],
            effective_modulus=data['effective_modulus'],scale=data['scale'],local_affine_columns=data['local_affine_columns'],
            individually_local_affine_columns=data['individually_local_affine_columns'])
        report['records'].append(row)
        answer=(solve_sat(data,catalog,seconds=seconds,rule_bank=rule_bank,redundant_outputs=redundant_outputs)
                if engine=='sat' else solve(data,catalog,seconds=seconds,rule_bank=rule_bank));row['solve']=answer
        if answer['status']=='independently_integer_verified_joint_arithmetic_graph':
            C,extra=readouts(projection,data,answer)
            entry=dict(id='direct_arithmetic_'+str(answer['graph_code']),graph_code=answer['graph_code'],
                coefficients=answer['coefficients'],
                native_graph_kind=('six-native-partial-pair-facet' if redundant_outputs else 'six-native-unrestricted-pair-facet'),
                zero_truth_mask=answer['exact_graph_verification'].get('zero_truth_mask'))
            child=candidate(parent,projection,C,extra,data['inputs'],entry)
            child['verification'],child['independent_scalar_audit']=audit(child)
            if child['auxiliary_bits']:
                child=absorb_unused_by_free_high_orbit(child);child['verification'],child['independent_scalar_audit']=audit(child)
            if shared_leaf_rank(child)<shared_leaf_rank(parent):
                path=output.parent/f'private_joint_graph_{parent["modulus"]}.json';atomic_json(path,child)
                report['verified_candidates'].append(dict(modulus=parent['modulus'],path=path.relative_to(ROOT).as_posix(),
                    variables=child['variables'],auxiliary_bits=child['auxiliary_bits'],metrics=metrics(child),
                    fingerprint=inverse_leaf_fingerprint(child),independent_admission_STILL_required=True))
        atomic_json(output,report);print('JOINT_ARITHMETIC_GRAPH',row['modulus'],row['axes'],
            answer['status'],answer['iterations'],answer['seconds'],flush=True)
    report.update(status='joint_arithmetic_graph_finished',seconds=time.monotonic()-started);validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=55);p.add_argument('--engine',choices=('sat','mip'),default='sat')
    p.add_argument('--transfer-rules',type=Path);p.add_argument('--full-ring',action='store_true')
    p.add_argument('--redundant-outputs',action='store_true');p.add_argument('--modulus',type=int,choices=(512,1024))
    a=p.parse_args();run(a.output.resolve(),a.seconds,a.engine,a.transfer_rules,a.full_ring,a.redundant_outputs,a.modulus)
