"""Locality-guided multi-output synthesis on free Boolean-affine ports."""
from pathlib import Path
from itertools import combinations,chain
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_relation_ports import root_bank,candidate
from compiler.local_function_scope import function_scope
from compiler.six_cell_pair_graphs import truth_table,verify_graph
from compiler.zero_field_relation_cells import graph_truths
from compiler.popcount_relation_cell import truths,absorb_unused_by_free_high_orbit
from compiler.popcount_affine_cell_catalog import BITS
from compiler.semantic_cell_replacement import prepare_projection
from compiler.dyadic_coordinate_windows import batch_medium_dyadic_two_column_span
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def technology():
    paths=[ROOT/'sat_qubo/data/qubo_popcount_relation_cells.json',ROOT/'sat_qubo/data/qubo_zero_field_relation_cells.json',
           ROOT/'research_results/compact_campaign_20261001/round2560/pair_graphs.json'];entries={}
    for j,path in enumerate(paths):
        for old in json.loads(path.read_bytes())['entries']:
            if j==0:F=truths(BITS,[0,1,2,3],weights=old['input_weights'],offset=old['offset'],flips=old['flips'])[:,1:]
            elif j==1:F=graph_truths(old['graph_code'])
            else:F=truth_table(old['graph_code'])
            code=sum(int(F[x,0]+2*F[x,1])<<(2*x)for x in range(16))
            e=dict(id=old['id'],graph_code=code,coefficients=old['coefficients']);verify_graph(code,e['coefficients'])
            entries[e['id']]=e
    return list(entries.values()),{p.relative_to(ROOT).as_posix():sha(p)for p in paths}


def run(output,seconds):
    validate_current_catalog()
    if output.exists()or not 5<=seconds<=280:raise ValueError('fresh bounded affine-port multi-output test required')
    source=ROOT/'research_results/compact_campaign_20261001/round2556/relations.json';old=json.loads(source.read_bytes())
    if old['source_catalog_sha256']!=EXPECTED or not old['all_selected_blocks_visited']:raise ValueError('complete same-epoch parent source required')
    entries,hashes=technology();tables=np.asarray([truth_table(e['graph_code'])for e in entries],dtype=np.int64)
    parents={m:compile_shared_inverse_leaf(m)for m in(512,1024,2048)}
    queues={m:[dict(modulus=r['modulus'],axes=r['axes'])for r in old['records']if r['modulus']==m]for m in parents}
    todo=[queues[m][i]for i in range(max(map(len,queues.values())))for m in parents if i<len(queues[m])]
    report=dict(status='affine_port_relation_scan_running',source_catalog_sha256=EXPECTED,source_projection_sha256=sha(source),
        technology_hashes=hashes,technology_classes=len(entries),selected_blocks=todo,records=[],verified_candidates=[],
        modular_catalog_mutated=False,coefficient_cap_used=False,coefficient_optimizer_used=False,
        arbitrary_Boolean_affine_port_completeness_NOT_claimed=True,
        scope='One or two virtual Boolean-affine inputs of support2/3,together with retained literal inputs;integer-domain extension required.',
        uniform_linear_compiler_proved=False,global_QUBO_infeasibility_NOT_claimed=True)
    started=time.monotonic();deadline=started+seconds
    for item in todo:
        if deadline-time.monotonic()<2:break
        parent=parents[item['modulus']];m=parent['modulus'];projection=prepare_projection(parent,item['axes'],joint=True)
        if projection['status']!='exact_energy_and_affine_quotient_prepared':raise ValueError('source exact minimum changed')
        bits=projection['bits'];P=projection['prepared'];roots,native=root_bank(bits);bank=np.column_stack([r['values']for r in roots])
        row=dict(item,roots=len(roots),native_ports=native,virtual_ports=len(roots)-native,input_scopes_checked=0,
            exact_all_function_rejections=0,arithmetic_possible_scopes=0,unresolved_locality=0,cells_checked=0,
            full_arithmetic_fits=0,all_declared_scopes_tested=False)
        report['records'].append(row);local_deadline=min(deadline-1,time.monotonic()+25)
        one=(tuple((*a,v))for v in range(native,len(roots))for a in combinations(range(native),3))
        two=(tuple((*a,*v))for v in combinations(range(native,len(roots)),2)for a in combinations(range(native),2))
        iterator=chain(one,two);complete=True
        for inputs in iterator:
            if time.monotonic()>=local_deadline:complete=False;break
            values=bank[:,inputs];screen=function_scope(P,values);row['input_scopes_checked']+=1
            if screen['status']=='exact_module_nonmembership':row['exact_all_function_rejections']+=1;continue
            if screen['status']!='exact_module_membership':row['unresolved_locality']+=1;continue
            row['arithmetic_possible_scopes']+=1
            words=(values*(1<<np.arange(4))).sum(axis=1);F=tables[:,words,:].transpose(1,0,2)
            R=(F.reshape(len(bits),-1)-P['K']@F[P['pivots']].reshape(len(P['pivots']),-1))%m
            R=R.reshape(len(bits),len(entries),2)
            good,_=batch_medium_dyadic_two_column_span(R[:,:,0].T,R[:,:,1].T,P['residual_targets'],m)
            row['cells_checked']+=len(entries)
            for index in map(int,np.flatnonzero(good)):
                row['full_arithmetic_fits']+=1;H=R[:,index,:]
                sols=[solve_power_of_two_modular_linear_system(H.tolist(),P['residual_targets'][:,j].tolist(),m)for j in range(2)]
                if any(s is None for s in sols):raise ValueError('affine-port batch disagrees with independent Howell solve')
                extra=np.column_stack([s.particular for s in sols]);C=P['inverse']@(P['T'][P['pivots']]-F[P['pivots'],index,:]@extra)%m
                forms=[(roots[i]['offset'],roots[i]['weights'])for i in inputs]
                child=candidate(parent,projection,C,extra,forms,entries[index]);child['verification'],child['independent_scalar_audit']=audit(child)
                if child['auxiliary_bits']:
                    child=absorb_unused_by_free_high_orbit(child);child['verification'],child['independent_scalar_audit']=audit(child)
                if shared_leaf_rank(child)<shared_leaf_rank(parent):
                    path=output.parent/f'private_affine_relation_{m}.json';atomic_json(path,child)
                    report['verified_candidates'].append(dict(modulus=m,path=path.relative_to(ROOT).as_posix(),
                        variables=child['variables'],auxiliary_bits=child['auxiliary_bits'],metrics=metrics(child),
                        fingerprint=inverse_leaf_fingerprint(child),independent_admission_STILL_required=True))
                    row['winning_inputs']=list(inputs);break
            if report['verified_candidates']:complete=False;break
        row['all_declared_scopes_tested']=complete
        atomic_json(output,report);print('AFFINE_RELATION_PORTS',item['modulus'],item['axes'],row,flush=True)
        if report['verified_candidates']:break
    report.update(status='affine_port_relation_scan_finished',seconds=time.monotonic()-started,
        all_selected_blocks_visited=len(report['records'])==len(todo))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=230);a=p.parse_args();run(a.output.resolve(),a.seconds)
