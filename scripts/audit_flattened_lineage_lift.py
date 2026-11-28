"""Correct the successful prefix scope and test the corresponding forced column.

The winning continuation does not use its prefix output. It is therefore a
direct8-cell lift. Moving the prefix half-weight from R to L is an exact
CNOT into the energy-free high bit, not a new arithmetic assumption.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.affine_port_dyadic_lift import wires,make_bank,construct
from compiler.affine_port_lift_certificate import attach
from compiler.zero_chart_dyadic_lift import chart
from compiler.syndrome_exchange import improve
from compiler.sparse_xor_cell_selection import coordinates
from compiler.affine_count_circuit import value,literal
from compiler.boolean_readout_module import packed
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.select_sparse_virtual_lift_cells import select
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate,metrics,residues


def run(output):
    if output.exists():raise ValueError('fresh immutable flattening receipt required')
    base=ROOT/'research_results/compact_campaign_20261001'
    source=json.loads((base/'round1956/cascade32768.json').read_bytes())
    row=next(r for r in source['records'] if r.get('candidate'));parent=row['parent'];cascade=row['candidate']
    old=parent['variables'];n=cascade['variables'];m=parent['modulus']
    prefix=cascade['prefix_cells'];active=cascade['active_lift_cells'];phase=cascade['cascaded_affine_phase']
    if len(prefix)!=1 or phase[-1]!=1 or any(i>=old for cell in active for p in cell['inputs'] for i,_ in p['terms']):
        raise ValueError('reviewed successful prefix is not actually flattenable in this form')
    cells=[*prefix,*active];flat=attach(parent,construct(parent,cells,phase[:old+1]))
    flat['verification']=verify_shared_leaf_certificate(flat);flat['metrics']=metrics(flat)
    if flat['coefficients']!=cascade['coefficients']:
        raise ValueError('flattening unexpectedly changed the energy')
    _,linear,pairs=_zero_auxiliary_terms(flat['coefficients'],n);control=old;target=n-1
    if linear[target] or any(v for ij,v in pairs.items() if target in ij):
        raise ValueError('CNOT target is not energy-free')
    for side in ('left','right'):
        a=flat[side+'_weights'];b=cascade[side+'_weights']
        if (flat[side+'_offset']!=cascade[side+'_offset'] or a[target]!=m or b[target]!=m
                or (a[control]-b[control])%(2*m)!=m
                or any(a[i]!=b[i] for i in range(n) if i!=control)):
            raise ValueError('exact free-high CNOT readout identity failed')
    for word in flat['verification']['all_zero_words']:
        moved=word^((word>>control&1)<<target)
        if residues(flat,[(word>>i)&1 for i in range(n)])!=residues(cascade,[(moved>>i)&1 for i in range(n)]):
            raise ValueError('flattened complete witness has a different CNOT-transported readout')
    report=dict(status='flattened8_cell_lift_and_free_high_CNOT_verified',candidate=flat,
        real_success_did_NOT_require_dependent_cascade=True,
        actual_discovery='lineage-guided conditioning; enriched representation selected a direct solution',
        all8_outputs_and_free_input_counted=True,global_CNOT_identity_proved_by_free_energy_axis_and_half_weights=True,
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report)
    zeros,columns,carry=chart(parent);mask=(1<<len(zeros))-1;span=BinarySpan((mask,*columns))
    wanted=span.reduce(carry)[0];available=wires(parent,zeros);bank=make_bank(available,span,mask,time.monotonic()+20)
    keys=list(bank);indices={key:i for i,key in enumerate(keys)};chosen=[]
    for cell in cells:
        inputs=[packed(np.asarray([value(literal(p,cell['phase']>>k&1),w) for w in zeros],dtype=np.int64))
                for k,p in enumerate(cell['inputs'])]
        truth=inputs[0]&inputs[1]
        if len(inputs)==3:truth|=(inputs[0]&inputs[2])|(inputs[1]&inputs[2])
        signature=span.reduce(truth)[0]
        if signature not in indices:raise ValueError('a supposedly direct cell is absent from original alphabet')
        chosen.append(indices[signature])
    actual=0
    for i in chosen:actual^=keys[i]
    if actual!=wanted or len(set(chosen))!=8:raise ValueError('flattened8-cell original syndrome changed')
    priority=[(len(bank[k][0]['inputs'])!=2,sum(len(p['terms']) for p in bank[k][0]['inputs'])) for k in keys]
    data=coordinates(keys,wanted,priorities=priority)
    reduction=improve(data,seconds=10,restarts=12,maximum_queries=20000000,initial_selection=chosen)
    report.update(original_cell_indices=chosen,exact_reduction=reduction)
    if reduction['cells']<8:
        selected=reduction['selected'];method='solver_free_small_window_exchange'
    else:
        control_result=select(data,'gurobi',12,maximum_cells=8,minimum_cells=0,forced_indices=[chosen[0]])
        report['original_model_forced_seed_cell_control']=control_result
        refine=select(data,'gurobi',20,maximum_cells=7,minimum_cells=0,hints=chosen,forced_indices=[chosen[0]])
        report['forced_seed_cell_seven_refinement']=refine;selected=refine['selected'];method='forced_lineage_cell_Gurobi'
    if selected is not None and len(selected)<8:
        residual=carry;actual=0
        for i in selected:residual^=bank[keys[i]][1];actual^=keys[i]
        rem,phase=span.reduce(residual)
        if actual!=wanted or rem:raise ValueError('further compact point lost exact carry identity')
        point=attach(parent,construct(parent,[bank[keys[i]][0] for i in selected],[(phase>>i)&1 for i in range(old+1)]))
        point['verification']=verify_shared_leaf_certificate(point);point['metrics']=metrics(point)
        report.update(compacted_candidate=point,compaction_method=method)
    atomic_json(output,report)
    print('FLATTENED_LINEAGE',flat['variables'],flat['metrics'],'direct_repair',reduction,
        'further',report.get('compacted_candidate',{}).get('metrics'),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
