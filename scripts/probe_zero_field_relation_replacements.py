"""Test the complete zero-field two-output graph alphabet on current windows."""
from pathlib import Path
from itertools import combinations,islice
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.zero_field_relation_cells import verify,graph_truths
from compiler.relation_cell_replacement import candidate
from compiler.semantic_cell_replacement import prepare_projection
from compiler.popcount_relation_cell import absorb_unused_by_free_high_orbit
from compiler.dyadic_coordinate_windows import batch_dyadic_two_column_span,batch_medium_dyadic_two_column_span
from compiler.dyadic_readout_witness import negative_rows
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.admit_witness_orbit_gains import successful
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def run(output,seconds=250):
    validate_current_catalog()
    if output.exists()or not 5<=seconds<=280:raise ValueError('fresh bounded multi-output graph scan required')
    base=ROOT/'research_results/compact_campaign_20261001';old_path=base/'round2540/popcount.json';successful(old_path.parent,1406)
    old=json.loads(old_path.read_bytes())
    if old['source_catalog_sha256']!=EXPECTED or not old['all_selected_blocks_tested']:raise ValueError('same-epoch complete predecessor required')
    path=ROOT/'sat_qubo/data/qubo_zero_field_relation_cells.json';library=json.loads(path.read_bytes());checked=verify(library)
    pop_path=ROOT/'sat_qubo/data/qubo_popcount_relation_cells.json';pop=json.loads(pop_path.read_bytes())
    old_classes={r['id']for r in pop['entries']};entries=[r for r in library['entries']if r['id']not in old_classes]
    parents={m:compile_shared_inverse_leaf(m)for m in(2048,1024,512,256)}
    todo=[dict(modulus=r['modulus'],axes=r['axes'])for r in old['records']if r['status']=='no_population_readout_fit_in_tested_cells']
    queues={m:[r for r in todo if r['modulus']==m]for m in parents}
    todo=[queues[m][i]for i in range(max(map(len,queues.values())))for m in parents if i<len(queues[m])]
    report=dict(status='zero_field_relation_replacement_running',source_catalog_sha256=EXPECTED,
        source_predecessor_sha256=sha(old_path),technology_catalog_sha256=sha(path),predecessor_technology_sha256=sha(pop_path),
        technology_verification=checked,new_integer_affine_classes=len(entries),already_searched_classes_skipped=len(library['entries'])-len(entries),
        selected_blocks=todo,records=[],verified_candidates=[],catalog_mutated=False,
        coefficient_optimizer_used=False,uniform_linear_compiler_proved=False,global_infeasibility_proved=False)
    started=time.monotonic();deadline=started+seconds
    for item in todo:
        if deadline-time.monotonic()<2:break
        parent=parents[item['modulus']];m=parent['modulus'];projection=prepare_projection(parent,item['axes'],joint=True)
        if projection['status']!='exact_energy_and_affine_quotient_prepared':raise ValueError('old projection changed')
        P=projection['prepared'];bits=projection['bits'];n=bits.shape[1];pivots=P['pivots'];K=P['K'];T=P['residual_targets']
        row=dict(item,cells_tested=0,fingerprint_survivors=0,full_fits=0,learned_witnesses=0,all_declared_cells_tested=False)
        report['records'].append(row)
        available=[i for i in range(len(bits))if i not in pivots];spaced=[available[int(j)]for j in np.linspace(0,len(available)-1,12,dtype=np.int64)]
        fingerprints=[list(dict.fromkeys(spaced[:6])),list(dict.fromkeys(spaced[6:]))]
        grounded=((tuple([None,*inputs]),e)for inputs in combinations(range(n),3)for e in library['entries'])
        four=((inputs,e)for inputs in combinations(range(n),4)for e in entries)
        from itertools import chain
        iterator=chain(grounded,four);finished=False
        row['grounded_three_input_classes']=len(library['entries']);row['new_four_input_classes']=len(entries)
        while deadline-time.monotonic()>1:
            chunk=list(islice(iterator,128))
            if not chunk:finished=True;break
            indices=np.asarray([[0 if i is None else i for i in inputs]for inputs,e in chunk],dtype=np.int64)
            present=np.asarray([[int(i is not None)for i in inputs]for inputs,e in chunk],dtype=np.int64)
            tables=np.asarray([graph_truths(e['graph_code'])for inputs,e in chunk],dtype=np.int64)
            small=sorted(set(pivots+fingerprints[0]+fingerprints[1]));pos={r:i for i,r in enumerate(small)};pi=[pos[r]for r in pivots]
            words=(bits[small][:,indices]*present[None,:,:]*(1<<np.arange(4))).sum(axis=2)
            F1=tables[np.arange(len(chunk))[None,:],words,0];F2=tables[np.arange(len(chunk))[None,:],words,1]
            survivors=np.arange(len(chunk));row['cells_tested']+=len(chunk)
            for fp in fingerprints:
                at=[pos[r]for r in fp];A=(F1[at]-K[fp]@F1[pi])%m;B=(F2[at]-K[fp]@F2[pi])%m
                good,_=batch_dyadic_two_column_span(A[:,survivors].T,B[:,survivors].T,T[fp],m)
                survivors=survivors[good]
                if not len(survivors):break
            row['fingerprint_survivors']+=len(survivors)
            if not len(survivors):continue
            native=(bits[:,indices[survivors]]*present[None,survivors,:]*(1<<np.arange(4))).sum(axis=2)
            G=tables[survivors[None,:],native,:];A=(G[:,:,0]-K@G[pivots,:,0])%m;B=(G[:,:,1]-K@G[pivots,:,1])%m
            passed,_=batch_medium_dyadic_two_column_span(A.T,B.T,T,m);row['full_fits']+=len(survivors)
            for at in map(int,np.flatnonzero(passed)):
                index=int(survivors[at]);inputs,e=chunk[index];R=np.column_stack((A[:,at],B[:,at]));F=G[:,at,:]
                solutions=[solve_power_of_two_modular_linear_system(R.tolist(),T[:,j].tolist(),m)for j in range(2)]
                if any(s is None for s in solutions):raise ValueError('cell batch and Howell solver disagree')
                extra=np.column_stack([s.particular for s in solutions]);C=P['inverse']@(P['T'][pivots]-F[pivots]@extra)%m
                point=candidate(parent,projection,C,extra,list(inputs),e)
                point['verification'],point['independent_scalar_audit']=audit(point)
                if point['auxiliary_bits']:
                    point=absorb_unused_by_free_high_orbit(point);point['verification'],point['independent_scalar_audit']=audit(point)
                if shared_leaf_rank(point)<shared_leaf_rank(parent):
                    path=output.parent/f'private_relation_{m}.json';atomic_json(path,point)
                    report['verified_candidates'].append(dict(modulus=m,path=path.relative_to(ROOT).as_posix(),
                        variables=point['variables'],auxiliary_bits=point['auxiliary_bits'],metrics=metrics(point),
                        fingerprint=inverse_leaf_fingerprint(point),independent_admission_STILL_required=True))
                    row.update(status='integer_verified_zero_field_multi_output_gain',metrics=metrics(point));break
            if report['verified_candidates']:break
            bad=np.flatnonzero(~passed)
            if len(bad):
                at=int(bad[0]);rows=negative_rows(A[:,at],B[:,at],T,m)
                if rows is None:raise ValueError('lost exact arithmetic rejection witness')
                fingerprints[0]=list(dict.fromkeys([*rows,*fingerprints[0],*fingerprints[1],*available]))[:6];row['learned_witnesses']+=1
        row['all_declared_cells_tested']=finished;row.setdefault('status','no_new_zero_field_relation_fit_in_tested_cells')
        atomic_json(output,report)
        print('RELATION_CELL',m,item['axes'],row['status'],row['cells_tested'],row['full_fits'],finished,flush=True)
        if report['verified_candidates']:break
    report.update(status='zero_field_relation_replacement_finished',seconds=time.monotonic()-started,
        all_selected_blocks_visited=len(report['records'])==len(todo));validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=250)
    a=p.parse_args();run(a.output.resolve(),a.seconds)
