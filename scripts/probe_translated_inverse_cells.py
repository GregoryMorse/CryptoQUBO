"""Joint state retirement with NON-original inverse labels, no QUBO solver.

The right operand is translated by an even constant; its new inverse is
fitted using a two-output count cell. Old labels are NOT preserved. Only
completed predecessor failures with the same original cyclic target module
are skipped. Exact source-energy projection supplies a separator; whole
native cubes and arithmetic unit coverage are audited before any gain.
"""
from pathlib import Path
from itertools import combinations,islice
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.semantic_cell_replacement import prepare_projection,candidate as affine_candidate
from compiler.translated_inverse_cells import targets,many_target_span
from compiler.popcount_relation_cell import quotient_candidate,absorb_unused_by_free_high_orbit
from compiler.popcount_affine_cell_catalog import verify as verify_library
from compiler.dyadic_readout_witness import negative_rows
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.admit_witness_orbit_gains import successful
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def readouts(projection,newX,newY,F,extra,modulus):
    P=projection['prepared'];T=np.column_stack((newX,newY));W=np.column_stack((extra,np.zeros(2,dtype=np.int64)))
    C=P['inverse']@(T[P['pivots']]-F[P['pivots']]@W)%modulus
    if np.any((P['A']@C+F@W-T)%modulus):raise ValueError('translated inverse readouts fail original complete care')
    return C,W


def run(output,*,seconds=250,maximum_classes=24,moduli=(512,1024,2048)):
    validate_current_catalog()
    if output.exists()or not 10<=seconds<=280:raise ValueError('fresh bounded translated-inverse scan required')
    base=ROOT/'research_results/compact_campaign_20261001';source=base/'round2540/popcount.json'
    successful(source.parent,1406);old=json.loads(source.read_bytes())
    if old['source_catalog_sha256']!=EXPECTED or not old['all_selected_blocks_tested']:
        raise ValueError('complete same-epoch predecessor is required for target-module pruning')
    path=ROOT/'sat_qubo/data/qubo_popcount_relation_cells.json';library=json.loads(path.read_bytes());verify_library(library)
    parents={m:compile_shared_inverse_leaf(m)for m in moduli}
    todo=[dict(modulus=r['modulus'],axes=r['axes'])for r in old['records']if r['modulus']in parents
        and r['status']=='no_population_readout_fit_in_tested_cells'and r['all_declared_cells_tested']
        and all(parents[r['modulus']]['right_weights'][i]==0 for i in r['axes'])]
    queues={m:[r for r in todo if r['modulus']==m]for m in moduli}
    todo=[queues[m][i]for i in range(max(map(len,queues.values())))for m in moduli if i<len(queues[m])]
    started=time.monotonic();deadline=started+seconds
    report=dict(status='translated_inverse_state_replacement_running',source_catalog_sha256=EXPECTED,
        source_predecessor_sha256=sha(source),technology_catalog_sha256=sha(path),records=[],verified_candidates=[],
        selected_blocks=todo,maximum_translation_classes=maximum_classes,
        catalog_mutated=False,QUBO_optimizer_used=False,coefficient_optimizer_used=False,
        arithmetic_labels_preserved=False,unit_relation_preserved_by_bijective_even_translation=True,
        uniform_linear_compiler_proved=False,global_infeasibility_proved=False)
    for item in todo:
        if deadline-time.monotonic()<3:break
        m=item['modulus'];parent=parents[m];projection=prepare_projection(parent,item['axes'],joint=True)
        if projection['status']!='exact_energy_and_affine_quotient_prepared':raise ValueError('reviewed predecessor projection changed')
        pool=targets(projection,m,maximum_classes=maximum_classes);chosen=pool['selected']
        row=dict(item,source_fingerprint=inverse_leaf_fingerprint(parent),counter_cells_tested=0,
            fingerprint_surviving_pairs=0,full_candidate_target_pairs=0,arithmetic_witnesses_learned=0,
            original_module_translations=pool['original_module_translations'],
            distinct_new_translation_classes=pool['distinct_new_classes'],selected_translation_classes=len(chosen),
            all_translation_classes_scheduled=pool['all_classes_scheduled'],
            selected_shifts=[r['shift']for r in chosen],selected_residual_valuations=[r['valuation']for r in chosen],
            all_selected_class_cells_tested=False)
        report['records'].append(row);P=projection['prepared'];bits=projection['bits'];n=bits.shape[1];pivots=P['pivots'];K=P['K'];Y=P['T'][:,1]
        if pool['affine_targets']:
            target=pool['affine_targets'][0];C=P['inverse']@np.column_stack((target['X'][pivots],(Y[pivots]+target['shift'])%m))%m
            point=affine_candidate(parent,projection,dict(base_coefficients=C.tolist(),new_column_coefficients=[0,0]))
            row['status']='affine_translated_projection_NEEDS_integer_audit'
            proposed=[(point,target['shift'])]
        else:proposed=[]
        if not chosen and not proposed:
            row['status']='no_new_translation_residual_class';atomic_json(output,report);continue
        T=np.column_stack([r['residual']for r in chosen])if chosen else np.zeros((len(bits),0),dtype=np.int64)
        available=[i for i in range(len(bits))if i not in pivots]
        choices=[available[int(i)]for i in np.linspace(0,len(available)-1,12,dtype=np.int64)]
        fingerprints=[list(dict.fromkeys(choices[:6])),list(dict.fromkeys(choices[6:]))]
        iterator=iter((inputs,e)for inputs in combinations(range(n),4)for e in library['entries']);finished=False
        while chosen and not proposed and deadline-time.monotonic()>1:
            chunk=list(islice(iterator,128))
            if not chunk:finished=True;break
            indices=np.asarray([i for i,e in chunk],dtype=np.int64);weights=np.asarray([e['input_weights']for i,e in chunk],dtype=np.int64)
            flips=np.asarray([[(e['flips']>>j)&1 for j in range(4)]for i,e in chunk],dtype=np.int64);offset=np.asarray([e['offset']for i,e in chunk])
            small=sorted(set(pivots+fingerprints[0]+fingerprints[1]));positions={r:i for i,r in enumerate(small)};pi=[positions[r]for r in pivots]
            S=((bits[small][:,indices]^flips[None,:,:])*weights[None,:,:]).sum(axis=2)+offset[None,:]
            F1=(S>>1)&1;F2=(S>>2)&1;good=np.ones((len(chunk),len(chosen)),dtype=bool)
            row['counter_cells_tested']+=len(chunk)
            for fp in fingerprints:
                at=[positions[r]for r in fp]
                A=(F1[at]-K[fp]@F1[pi])%m;B=(F2[at]-K[fp]@F2[pi])%m
                good&=many_target_span(A.T,B.T,T[fp],m)
                if not np.any(good):break
            row['fingerprint_surviving_pairs']+=int(good.sum())
            if not np.any(good):continue
            survivors=np.flatnonzero(good.any(axis=1))
            fullS=((bits[:,indices[survivors]]^flips[None,survivors,:])*weights[None,survivors,:]).sum(axis=2)+offset[None,survivors]
            carry1=(fullS>>1)&1;carry2=(fullS>>2)&1
            A=(carry1-K@carry1[pivots])%m;B=(carry2-K@carry2[pivots])%m
            learned=False
            for at,index in enumerate(map(int,survivors)):
                selected=np.flatnonzero(good[index]);row['full_candidate_target_pairs']+=len(selected)
                passed=many_target_span(A[:,at][None,:],B[:,at][None,:],T[:,selected],m)[0]
                if np.any(passed):
                    j=int(selected[np.flatnonzero(passed)[0]]);shift=chosen[j]['shift'];inputs,e=chunk[index]
                    solution=solve_power_of_two_modular_linear_system(np.column_stack((A[:,at],B[:,at])).tolist(),T[:,j].tolist(),m)
                    if solution is None:raise ValueError('many-target fit disagrees with independent Howell system')
                    F=np.column_stack((carry1[:,at],carry2[:,at]));C,W=readouts(projection,chosen[j]['X'],(Y+shift)%m,F,solution.particular,m)
                    point=quotient_candidate(parent,projection,C.tolist(),W.tolist(),inputs,
                        weights=e['input_weights'],flips=e['flips'],offset=e['offset'])
                    point['counter_cell']['technology_class_id']=e['id'];proposed=[(point,shift)];break
                if not learned:
                    j=int(selected[0]);rows=negative_rows(A[:,at],B[:,at],T[:,j,None],m)
                    if rows is None:raise ValueError('missing exact translated-label obstruction')
                    fingerprints[0]=list(dict.fromkeys([*rows,*fingerprints[0],*fingerprints[1],*available]))[:6]
                    row['arithmetic_witnesses_learned']+=1;learned=True
        for point,shift in proposed:
            point['arithmetic_label_change']=dict(kind='unit_curve_even_translation',right_translation=shift,
                formula='(x,y)->((y+b)^(-1),y+b) modulo m',original_arithmetic_labels_preserved=False,
                complete_unit_relation_preserved=True,source_fingerprint=inverse_leaf_fingerprint(parent))
            point['verification'],point['independent_scalar_audit']=audit(point)
            if point['auxiliary_bits']:
                point=absorb_unused_by_free_high_orbit(point);point['verification'],point['independent_scalar_audit']=audit(point)
            if shared_leaf_rank(point)<shared_leaf_rank(parent):
                candidate=output.parent/f'private_translated_{m}.json';atomic_json(candidate,point)
                report['verified_candidates'].append(dict(modulus=m,path=candidate.relative_to(ROOT).as_posix(),
                    fingerprint=inverse_leaf_fingerprint(point),variables=point['variables'],auxiliary_bits=point['auxiliary_bits'],
                    metrics=metrics(point),independent_admission_STILL_required=True))
                row.update(status='integer_verified_translated_inverse_gain',shift=shift,metrics=metrics(point))
        row['all_selected_class_cells_tested']=finished
        row.setdefault('status','no_translated_inverse_fit_in_tested_cell_classes')
        print('TRANSLATED_CELL',m,item['axes'],row['status'],len(chosen),row['counter_cells_tested'],finished,flush=True)
        atomic_json(output,report)
        if report['verified_candidates']:break
    report.update(status='translated_inverse_state_replacement_finished',seconds=time.monotonic()-started,
        all_selected_blocks_visited=len(report['records'])==len(todo))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=250);p.add_argument('--maximum-classes',type=int,default=24)
    p.add_argument('--moduli',type=int,nargs='+',default=[512,1024,2048]);a=p.parse_args()
    run(a.output.resolve(),seconds=a.seconds,maximum_classes=a.maximum_classes,moduli=a.moduli)
