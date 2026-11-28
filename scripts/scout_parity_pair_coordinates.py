"""Search all64 parity-preserving encoders on small three-state cuts.

Unlike a natural-counter seed, these labels may distinguish old states of
the SAME popcount. A shared control may condition both output polarities.
Every positive is composed into the whole leaf and independently audited.
"""
from pathlib import Path
import argparse
import copy
import itertools
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.parity_pair_coordinates import representatives,encode
from compiler.promised_counter_cell import synthesize
from compiler.promised_terminal_relation import terminal_groups
from compiler.certified_cell_program import FORMAT,from_count_leaf,restrict_atom,coefficients
from compiler.affine_count_circuit import expression
from compiler.butterfly_rewriter import contract
from sat_qubo.shared_inverse_leaf import (verify_shared_leaf_certificate,inverse_leaf_fingerprint,
    binary_unit_decoder_ports,restrict_coefficients,metrics)
from scripts.polish_streaming_fixed_leaf import atomic_json


def compose(parent,group,axes,cell):
    old=parent['variables'];m=parent['modulus'];keep=[i for i in range(old) if i not in group]
    mapping={i:j for j,i in enumerate(keep)};n=len(keep)+2
    ir=from_count_leaf(parent)
    removed={a['id'] for a in ir['atoms'] if a.get('majority',{}).get('output') in group}
    if len(removed)!=3:
        raise ValueError('three distinct terminal majority definitions required')
    remainder=dict(ir,atoms=[a for a in ir['atoms'] if a['id'] not in removed])
    aliases=[expression(0,[(mapping[i],1)]) if i in mapping else expression(0) for i in range(old)]
    atoms=[restrict_atom(a,aliases) for a in remainder['atoms']]
    prefix=coefficients(dict(format=FORMAT,variables=n,atoms=atoms))
    ports=[mapping[i] for i in axes]+[n-2,n-1]
    q=restrict_coefficients(cell['coefficients'],[(i,0,1) for i in ports],n)
    point=dict(modulus=m,target=1,variables=n,auxiliary_bits=0,coefficients=[a+b for a,b in zip(prefix,q)],
        construction='three_terminal_states_to_two_parity_preserving_coordinates',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        source_parent_fingerprint=inverse_leaf_fingerprint(parent),source_terminal_group=list(group),
        cell_axes=axes,promised_counter_cell=cell,uniform_linear_recurrence_proved=False,global_minimality_proved=False)
    for side in ('left','right'):
        weight=parent[side+'_weights'][group[0]]
        if any(parent[side+'_weights'][i]!=weight for i in group) or 2*weight%m:
            raise ValueError('equal half-weight observable required')
        point[side+'_offset']=parent[side+'_offset']
        point[side+'_weights']=[parent[side+'_weights'][i] for i in keep]+[weight,weight]
    point['auxiliary_bits']=sum(not a and not b for a,b in zip(point['left_weights'],point['right_weights']))
    point['free_high_orbit']=dict(format='cryptoqubo.free-high-binary-orbit.v1',
        free_axes=[mapping[i] for j,i,_ in binary_unit_decoder_ports(parent,'right') if j>=m.bit_length()-4])
    if len(ports)<=10:
        atoms.append(dict(id='parity_pair:'+point['source_parent_fingerprint'][:20]+':'+','.join(map(str,group)),
            kind='Boolean_cell',ports=[expression(0,[(i,1)]) for i in ports],coefficients=cell['coefficients']))
        point['certified_cell_program']=dict(format=FORMAT,variables=n,atoms=atoms)
        if coefficients(point['certified_cell_program'])!=point['coefficients']:
            raise ValueError('local-cell atom sum differs from independent composition')
    point['verification']=verify_shared_leaf_certificate(point);point['metrics']=metrics(point)
    return point


def run(output):
    if output.exists():
        raise ValueError('fresh immutable parity-coordinate report required')
    base=ROOT/'research_results/compact_campaign_20261001'
    parent=json.loads((base/'round1898/independent8192.json').read_bytes())['records'][0]['candidate']
    proof=verify_shared_leaf_certificate(parent);raw=np.asarray(proof['all_zero_words'],dtype=np.uint64)
    gates=parent['affine_count_dag']['gates'];groups=terminal_groups(parent,3)
    report=dict(status='parity_coordinate_scout_in_progress',source_fingerprint=inverse_leaf_fingerprint(parent),
        records=[],attempts=0,LP_screens_NOT_exact_UNSAT=0,cuts=[],public_catalog_mutated=False,
        tables=64,output_classes='all functions of old3 states modulo output swap and joint complement',
        uniform_linear_recurrence_proved=False)
    start=time.monotonic();deadline=start+95;completed=set()
    for extra_count in (0,1,2):
        queues=[]
        for group in groups:
            base_axes={i for g in gates if set(g['carry_axes'])&set(group) for p in g['inputs'] for i,_ in p['terms']}
            if len(base_axes)+extra_count>9:
                continue
            extras=[i for g in gates for i in g['carry_axes'] if i not in group and i not in base_axes]
            queues.append((group,base_axes,list(itertools.combinations(extras,extra_count))))
        for round_no in range(max((len(q[2]) for q in queues),default=0)):
            for group,base_axes,extras in queues:
                if round_no>=len(extras):
                    continue
                axes=sorted([*base_axes,*extras[round_no]])
                key=(tuple(group),tuple(axes))
                if key in completed:
                    continue
                completed.add(key);patterns=np.zeros(len(raw),dtype=np.uint64);old_states=np.zeros(len(raw),dtype=np.uint64)
                for j,i in enumerate(axes):
                    patterns|=((raw>>i)&1)<<j
                for j,i in enumerate(group):
                    old_states|=((raw>>i)&1)<<j
                relation={}
                for pattern,state in zip(patterns,old_states):
                    pattern=int(pattern);state=int(state)
                    if pattern in relation and relation[pattern]!=state:
                        raise ValueError('physical input cut does not determine old state triple')
                    relation[pattern]=state
                common=set.intersection(*[{i for p in g['inputs'] for i,_ in p['terms']}
                    for g in gates if set(g['carry_axes'])&set(group)])
                phases=[0,*[1<<axes.index(i) for i in sorted(common)]]
                for gauge in phases:
                    for table in representatives():
                        if time.monotonic()>=deadline or report['attempts']>=8000:
                            break
                        care={w:encode(table,state,(w&gauge).bit_count()%2) for w,state in relation.items()}
                        result=synthesize(len(axes),care,seconds=.2);report['attempts']+=1
                        if result['candidate'] is None:
                            report['LP_screens_NOT_exact_UNSAT']+=1;continue
                        point=compose(parent,group,axes,result['candidate'])
                        point.update(two_bit_encoder_table=table,joint_output_phase=gauge)
                        record=dict(candidate=point,source=parent,states=list(group),axes=axes,table=table,joint_phase=gauge)
                        if 'certified_cell_program' in point:
                            further=contract(point,seconds=5,maximum_steps=4)
                            if further['records']:
                                child=further['final_candidate'];child['verification']=verify_shared_leaf_certificate(child)
                                record['further_contraction']=further
                                print('FURTHER_CONTRACTION',child['variables'],child['metrics'],flush=True)
                        report['records'].append(record);atomic_json(output,report)
                        print('PARITY_PAIR_POSITIVE',group,table,gauge,point['metrics'],flush=True)
                        if len(report['records'])>=8:
                            report.update(status='verified_parity_coordinate_positives',seconds=time.monotonic()-start)
                            atomic_json(output,report);return
                report['cuts'].append(dict(states=list(group),axes=axes,joint_phases=phases))
                if time.monotonic()>=deadline or report['attempts']>=8000:
                    break
            if time.monotonic()>=deadline or report['attempts']>=8000:
                break
        if time.monotonic()>=deadline or report['attempts']>=8000:
            break
    report.update(status='finite_parity_coordinate_scout_finished',seconds=time.monotonic()-start)
    atomic_json(output,report)
    print('PARITY_COORDINATES',{k:v for k,v in report.items() if k not in ('records','cuts')},flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
