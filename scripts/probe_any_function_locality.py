"""Test ALL-function local readout spans before extending the cell library."""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.local_function_scope import function_scope
from compiler.semantic_cell_replacement import prepare_arithmetic_projection
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def run(output,seconds,input_arity=4,anchor_windows=False):
    validate_current_catalog()
    if output.exists()or not 5<=seconds<=280:raise ValueError('fresh bounded exact locality scan required')
    source=ROOT/'research_results/compact_campaign_20261001'/(
        'round2564/locality.json' if anchor_windows else 'round2556/relations.json')
    old=json.loads(source.read_bytes())
    if old['source_catalog_sha256']!=EXPECTED or not old['all_selected_blocks_visited']:raise ValueError('complete same-epoch projection source required')
    parents={m:compile_shared_inverse_leaf(m)for m in(512,1024,2048)}
    queues={m:[dict(modulus=r['modulus'],axes=r['axes'])for r in old['records']if r['modulus']==m
               and (not anchor_windows or r['arithmetic_possible_scopes'])]for m in parents}
    todo=[queues[m][i]for i in range(max(map(len,queues.values())))for m in parents if i<len(queues[m])]
    report=dict(status='all_function_locality_scan_running',source_catalog_sha256=EXPECTED,source_projection_sha256=sha(source),
        selected_blocks=todo,records=[],modular_catalog_mutated=False,gate_alphabet_restriction_used=False,
        coefficient_cap_used=False,global_QUBO_infeasibility_NOT_claimed=True,
        input_arity=input_arity,anchor_windows_only=anchor_windows,
        scope='Any function of the declared literal inputs, with original operand labels retained; not arbitrary nonlocal coordinates.')
    started=time.monotonic();deadline=started+seconds
    for item in todo:
        if deadline-time.monotonic()<2:break
        parent=parents[item['modulus']];projection=prepare_arithmetic_projection(parent,item['axes'])
        if projection['status']!='exact_arithmetic_projection_prepared':raise ValueError('selected arithmetic projection changed')
        bits=projection['bits'];row=dict(item,input_scopes_checked=0,exact_any_function_rejections=0,
            arithmetic_possible_scopes=[],possible_scope_count=0,row_budget_unresolved=0,negative_witness_samples=[],
            negative_witness_digest=None,all_input_scopes_checked=False,max_lazy_iterations=0)
        digest=hashlib.sha256();report['records'].append(row);complete=True
        for inputs in combinations(range(bits.shape[1]),input_arity):
            if time.monotonic()>=deadline-1:complete=False;break
            result=function_scope(projection['prepared'],bits[:,inputs]);row['input_scopes_checked']+=1
            row['max_lazy_iterations']=max(row['max_lazy_iterations'],result['iterations'])
            if result['status']=='exact_module_nonmembership':
                proof=dict(inputs=list(inputs),rows=result['rows'],annihilator=result['annihilator'],
                    target_obstruction=result['target_obstruction'])
                row['exact_any_function_rejections']+=1;digest.update(json.dumps(proof,sort_keys=True,separators=(',',':')).encode())
                if len(row['negative_witness_samples'])<4:row['negative_witness_samples'].append(proof)
            elif result['status']=='exact_module_membership':
                row['possible_scope_count']+=1
                if len(row['arithmetic_possible_scopes'])<64:row['arithmetic_possible_scopes'].append(dict(inputs=list(inputs),
                    nonlinear_monomial_coefficients=result['coefficients'],smith_rank=result['smith_rank'],
                    all_original_arithmetic_equations_verified=True,Boolean_output_realization_STILL_required=True))
            else:row['row_budget_unresolved']+=1
        row['negative_witness_digest']=digest.hexdigest();row['all_input_scopes_checked']=complete
        atomic_json(output,report);print('ANY_FUNCTION_LOCALITY',item['modulus'],item['axes'],row['input_scopes_checked'],
            row['exact_any_function_rejections'],row['possible_scope_count'],row['row_budget_unresolved'],complete,flush=True)
    report.update(status='all_function_locality_scan_finished',seconds=time.monotonic()-started,
        all_selected_blocks_visited=len(report['records'])==len(todo))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=230);p.add_argument('--input-arity',type=int,choices=(4,5),default=4)
    p.add_argument('--anchor-windows',action='store_true')
    a=p.parse_args();run(a.output.resolve(),a.seconds,a.input_arity,a.anchor_windows)
