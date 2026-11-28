"""Jointly remove three/four states and fit one two-output count quotient.

Exact local block minima bypass nonquadratic sequential intermediates.
Six-row exact modular fingerprints reject candidates before whole-section
ring membership; failed full fits supply <=3-row portable obstructions.
No QUBO/coefficient optimizer. Every positive receives whole-cube audits.
"""
from pathlib import Path
import argparse
from itertools import combinations,islice
from math import comb
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.semantic_cell_replacement import prepare_projection,prepare_arithmetic_projection,candidate as affine_candidate
from compiler.popcount_relation_cell import quotient_candidate as counter_candidate,absorb_unused_by_free_high_orbit,truths
from compiler.dyadic_coordinate_windows import batch_dyadic_two_column_span,batch_medium_dyadic_two_column_span
from compiler.dyadic_readout_witness import negative_rows
from compiler.popcount_affine_cell_catalog import verify as verify_cell_catalog
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def cells(variables,weighted):
    for size in range(4,min(7,variables)+1):
        for inputs in combinations(range(variables),size):
            for count in range((min(size,7-size)if weighted else 0)+1):
                for doubled in combinations(range(size),count):
                    weights=[1+int(j in doubled)for j in range(size)]
                    yield inputs,weights


def declared_cells(variables,weighted):
    return sum(comb(variables,size)*sum(comb(size,j)for j in range((min(size,7-size)if weighted else 0)+1))
               for size in range(4,min(7,variables)+1))


def arithmetic_chart(parent,projection,C,extra,inputs=None,*,weights=None,flips=0,offset=0):
    base=projection['bits'].shape[1];m=parent['modulus']
    F=truths(projection['bits'],inputs,weights=weights,flips=flips,offset=offset)[:,1:]if inputs is not None else np.zeros((len(projection['words']),0),dtype=np.int64)
    extras=np.asarray(extra,dtype=np.int64).reshape(-1,2);C=np.asarray(C,dtype=np.int64)
    labels=(np.column_stack((np.ones(len(F),dtype=np.int64),projection['bits']))@C+F@extras)%m
    if np.any(labels!=projection['prepared']['T']):raise ValueError('new chart changed original arithmetic labels')
    words=[int(w)|sum(int(F[k,j])<<(base+j)for j in range(F.shape[1]))for k,w in enumerate(projection['words'])]
    L=[*map(int,C[1:,0]),*map(int,extras[:,0])];R=[*map(int,C[1:,1]),*map(int,extras[:,1])]
    return dict(modulus=m,target=1,variables=base+F.shape[1],auxiliary_bits=sum(not a and not b for a,b in zip(L,R)),
        left_offset=int(C[0,0]),right_offset=int(C[0,1]),left_weights=L,right_weights=R,
        mapped_source_zero_words=sorted(words),arithmetic_only_NOT_a_QUBO=True,coefficient_separator_STILL_required=True,
        source_parent_fingerprint=inverse_leaf_fingerprint(parent),original_retained_coordinates=projection['kept'],
        original_arithmetic_labels_preserved=True,source_energy_minimum_NOT_required=True,
        counter_cell=None if inputs is None else dict(inputs=list(inputs),input_weights=list(weights),flips=flips,offset=offset))


def run(output,weighted=False,library_path=None,states=3,arithmetic_only=False):
    validate_current_catalog()
    if output.exists()or states not in(3,4)or weighted and library_path is not None:raise ValueError('fresh unambiguous joint population resynthesis required')
    base=ROOT/'research_results/compact_campaign_20261001';source=base/'round2522/elimination.json'
    successful(source.parent,1376);saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED:raise ValueError('reviewed same-epoch source states required')
    library=None
    if library_path is not None:
        library=json.loads(library_path.read_bytes());verify_cell_catalog(library)
    started=time.monotonic();deadline=started+260;parents={};queues={}
    for m in(2048,1024,512,256):
        p=compile_shared_inverse_leaf(m);p['verification'],p['independent_scalar_audit']=audit(p);parents[m]=p
        if any(r['parent_fingerprint']!=inverse_leaf_fingerprint(p)for r in saved['records']if r['modulus']==m):
            raise ValueError('archived state coordinates do not belong to the current verified parent')
        nodes=[r['axis']for r in saved['records']if r['modulus']==m and(r.get('status')==
            'original_semantic_labels_have_no_affine_readout_on_THIS_projection'or
            r['local_projection']['status']=='local_minimum_is_NOT_quadratic')]
        queues[m]=[dict(modulus=m,axes=list(axes))for axes in combinations(nodes,states)]
    todo=[queues[m][i]for i in range(max(map(len,queues.values())))for m in queues if i<len(queues[m])]
    if arithmetic_only:
        old_path=base/'round2540/popcount.json';old=json.loads(old_path.read_bytes())
        if states!=3 or old['source_catalog_sha256']!=EXPECTED or not old['all_selected_blocks_tested']:
            raise ValueError('complete same-source three-state projection census required')
        todo=[r for r in todo if any(s['modulus']==r['modulus']and s['axes']==r['axes']and
            s['status']=='exact_JOINT_energy_minimum_NOT_quadratic'for s in old['records'])]
    report=dict(status='joint_population_replacement_running',source_catalog_sha256=EXPECTED,
        sources={source.relative_to(ROOT).as_posix():sha(source)},records=[],selected_blocks=todo,verified_candidates=[],arithmetic_charts=[],
        coefficient_optimizer_used=False,QUBO_optimizer_used=False,catalog_mutated=False,
        weighted=weighted,input_weight_alphabet=[1,2,3,4]if library is not None else[1,2]if weighted else[1],
        input_NOTs_searched=library is not None,affine_counter_offsets_searched=library is not None,
        removed_states=states,new_physical_counter_outputs=2,implicit_parity_not_physical=True,
        arithmetic_only_requires_NEW_separator=arithmetic_only,
        scope='OnlyTHESEselected-current-state joint minima and one2-output4..7-input population quotient. '
              'Both original operand labels preserved; unrestricted modular decoder weights. '
              'Other cells, native witnesses, state coordinate systems and coefficient bounds remain open.')
    if library is not None:
        report.update(technology_catalog=library_path.relative_to(ROOT).as_posix(),technology_catalog_sha256=sha(library_path),
            raw_technology_cells=library['raw_specifications'],technology_affine_classes=library['affine_classes'])
    for item in todo:
        if deadline-time.monotonic()<3:break
        m=item['modulus'];parent=parents[m];row=dict(item,counter_cells_tested=0,fingerprint_survivors=0,
            full_section_fits=0,learned_arithmetic_witnesses=[],learned_witness_count=0,all_declared_cells_tested=False)
        report['records'].append(row)
        try:projection=prepare_arithmetic_projection(parent,item['axes'])if arithmetic_only else prepare_projection(parent,item['axes'],joint=True)
        except ValueError as exc:
            row.update(status='joint_minimum_boundary_profile_guard',reason=str(exc));continue
        if projection['status']!=('exact_arithmetic_projection_prepared'if arithmetic_only else'exact_energy_and_affine_quotient_prepared'):
            row.update(status=projection['status']);continue
        prepared=projection['prepared'];bits=projection['bits'];n=bits.shape[1];pivots=prepared['pivots']
        T=prepared['residual_targets'];K=prepared['K']
        row['declared_counter_cells']=comb(n,4)*len(library['entries'])if library is not None else declared_cells(n,weighted)
        if not np.any(T):
            C=prepared['inverse']@prepared['T'][pivots]%m
            if arithmetic_only:
                chart=arithmetic_chart(parent,projection,C,[])
                report['arithmetic_charts'].append(chart);row.update(status='arithmetic_affine_projection_NEEDS_separator')
                atomic_json(output,report);continue
            point=affine_candidate(parent,projection,dict(base_coefficients=C.tolist(),new_column_coefficients=[0,0]))
            point['source_parent_fingerprint']=inverse_leaf_fingerprint(parent)
            point['verification'],point['independent_scalar_audit']=audit(point)
            path=output.parent/f'private_joint_affine_{m}.json';atomic_json(path,point)
            report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                parent_fingerprint=inverse_leaf_fingerprint(parent),independent_admission_STILL_required=True))
            row.update(status='integer_verified_joint_affine_gain',metrics=metrics(point));break
        available=[i for i in range(len(bits))if i not in pivots]
        # Two disjoint deterministic fingerprints. A small verified failure
        # later adapts the first; only exact necessary tests are ever used.
        choices=[available[int(j)]for j in np.linspace(0,len(available)-1,12,dtype=np.int64)]
        fingerprints=[list(dict.fromkeys(choices[:6])),list(dict.fromkeys(choices[6:]))]
        row['initial_fingerprints']=[list(v)for v in fingerprints]
        if library is None:iterator=iter((inputs,w,0,0,None)for inputs,w in cells(n,weighted))
        else:iterator=iter((inputs,e['input_weights'],e['flips'],e['offset'],e['id'])
                          for inputs in combinations(range(n),4)for e in library['entries'])
        finished=False
        while deadline-time.monotonic()>1:
            chunk=list(islice(iterator,128))
            if not chunk:finished=True;break
            # Batches may cross fan-in sizes: pad absent weights with zero.
            width=max(len(c[0])for c in chunk)
            indices=np.asarray([list(inputs)+[0]*(width-len(inputs))for inputs,_w,_flips,_offset,_key in chunk],dtype=np.int64)
            weights=np.asarray([w+[0]*(width-len(w))for _inputs,w,_flips,_offset,_key in chunk],dtype=np.int64)
            negations=np.asarray([[(flips>>j)&1 for j in range(width)]for _i,_w,flips,_o,_k in chunk],dtype=np.int64)
            offsets=np.asarray([c[3]for c in chunk],dtype=np.int64)
            small=sorted(set(pivots+fingerprints[0]+fingerprints[1]));positions={r:i for i,r in enumerate(small)}
            count=((bits[small][:,indices]^negations[None,:,:])*weights[None,:,:]).sum(axis=2)+offsets[None,:]
            f1=(count>>1)&1;f2=(count>>2)&1;pi=[positions[r]for r in pivots]
            survivors=np.arange(len(chunk));row['counter_cells_tested']+=len(chunk)
            for rows in fingerprints:
                at=[positions[r]for r in rows]
                A=(f1[at]-K[rows]@f1[pi])%m;B=(f2[at]-K[rows]@f2[pi])%m
                passed,_=batch_dyadic_two_column_span(A[:,survivors].T,B[:,survivors].T,T[rows],m)
                survivors=survivors[passed]
                if not len(survivors):break
            row['fingerprint_survivors']+=len(survivors)
            if not len(survivors):continue
            counts=((bits[:,indices[survivors]]^negations[None,survivors,:])*weights[None,survivors,:]).sum(axis=2)+offsets[None,survivors]
            carry1=(counts>>1)&1;carry2=(counts>>2)&1
            A=(carry1-K@carry1[pivots])%m;B=(carry2-K@carry2[pivots])%m
            passed,_=batch_medium_dyadic_two_column_span(A.T,B.T,T,m);row['full_section_fits']+=len(survivors)
            for at in map(int,np.flatnonzero(passed)):
                original=int(survivors[at]);inputs,w,flips,offset,technology_id=chunk[original];local=np.column_stack((A[:,at],B[:,at]))
                solutions=[solve_power_of_two_modular_linear_system(local.tolist(),T[:,j].tolist(),m)for j in range(2)]
                if any(s is None for s in solutions):raise ValueError('population batch and independent Howell solver disagree')
                extra=np.column_stack([s.particular for s in solutions])
                fullF=np.column_stack((carry1[:,at],carry2[:,at]));C=prepared['inverse']@(prepared['T'][pivots]-fullF[pivots]@extra)%m
                if np.any((prepared['A']@C+fullF@extra-prepared['T'])%m):raise ValueError('population readout fails original unit labels')
                if arithmetic_only:
                    chart=arithmetic_chart(parent,projection,C,extra,inputs,weights=w,flips=flips,offset=offset)
                    report['arithmetic_charts'].append(chart);row.update(status='arithmetic_counter_projection_NEEDS_separator')
                    break
                point=counter_candidate(parent,projection,C.tolist(),extra.tolist(),inputs,weights=w,flips=flips,offset=offset)
                point['source_parent_fingerprint']=inverse_leaf_fingerprint(parent)
                if technology_id is not None:point['counter_cell']['technology_class_id']=technology_id
                point['verification'],point['independent_scalar_audit']=audit(point)
                if point['auxiliary_bits']:
                    point=absorb_unused_by_free_high_orbit(point)
                    point['verification'],point['independent_scalar_audit']=audit(point)
                if not point['auxiliary_bits']and shared_leaf_rank(point)<shared_leaf_rank(parent):
                    path=output.parent/f'private_counter_{m}.json';atomic_json(path,point)
                    report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                        variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                        parent_fingerprint=inverse_leaf_fingerprint(parent),independent_admission_STILL_required=True))
                    row.update(status='integer_verified_joint_population_gain',metrics=metrics(point),inputs=list(inputs),input_weights=w,
                               input_flips=flips,counter_offset=offset,technology_class_id=technology_id)
                break
            if report['verified_candidates']or row.get('status')=='arithmetic_counter_projection_NEEDS_separator':break
            bad=np.flatnonzero(~passed)
            if len(bad):
                at=int(bad[0]);rows=negative_rows(A[:,at],B[:,at],T,m)
                if rows is None:raise ValueError('full arithmetic rejection lost its exact small-row witness')
                fingerprints[0]=list(dict.fromkeys([*rows,*fingerprints[0],*fingerprints[1],*available]))[:6]
                row['learned_witness_count']+=1
                if len(row['learned_arithmetic_witnesses'])<8:
                    original=int(survivors[at]);inputs,w,flips,offset,technology_id=chunk[original]
                    row['learned_arithmetic_witnesses'].append(dict(inputs=list(inputs),input_weights=w,
                        flips=flips,offset=offset,technology_class_id=technology_id,
                        rows=rows,original_native_words=[projection['words'][i]for i in rows]))
        row['all_declared_cells_tested']=finished;row['final_fingerprints']=fingerprints
        row.setdefault('status','no_population_readout_fit_in_tested_cells')
        print('JOINT_POPULATION',m,item['axes'],row['status'],row['counter_cells_tested'],row['full_section_fits'],finished,flush=True)
        atomic_json(output,report)
        if report['verified_candidates']:break
    report.update(status='joint_population_replacement_finished',seconds=time.monotonic()-started,
        all_selected_blocks_tested=len(report['records'])==len(todo)and all(r['all_declared_cells_tested']or
            r['status']not in('no_population_readout_fit_in_tested_cells','integer_verified_joint_population_gain')for r in report['records']))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--weighted',action='store_true');p.add_argument('--library',type=Path)
    p.add_argument('--states',type=int,choices=(3,4),default=3)
    p.add_argument('--arithmetic-only',action='store_true');a=p.parse_args()
    run(a.output.resolve(),a.weighted,a.library.resolve()if a.library else None,a.states,a.arithmetic_only)
