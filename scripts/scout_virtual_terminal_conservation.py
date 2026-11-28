"""Seek collective state savings by exact integer conservation, before LP.

For terminal states U_i, search Boolean Z=sum(U_i)-sum(existing signed
physical/parity/mux wires). Corrections may repeat and be complemented.
Only tiny physical-port quadratic cells are synthesized after that exact
filter, with nonnegativity on their WHOLE local cube and independent
arithmetic audit of every emitted leaf. No catalog mutation.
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
from compiler.affine_count_circuit import CountBuilder, add, scale, expression, literal
from compiler.boolean_readout_module import BooleanReadoutModule, packed
from compiler.collective_count_replacement import wire_bank
from compiler.promised_terminal_relation import terminal_groups, local_cell
from compiler.zero_chart_dyadic_lift import chart
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (inverse_leaf_fingerprint, restrict_coefficients,
    verify_shared_leaf_certificate, binary_unit_decoder_ports, metrics)
from scripts.polish_streaming_fixed_leaf import atomic_json


def counts(columns,mask):
    parts=[mask]
    for col in columns:
        new=[0]*(len(parts)+1)
        for j,part in enumerate(parts):
            new[j]|=part&(mask^col);new[j+1]|=part&col
        parts=new
    return parts


def compose(parent,group,corrections,axes,cell):
    n=parent['variables'];m=parent['modulus'];keep=[i for i in range(n) if i not in group]
    mapping={i:j for j,i in enumerate(keep)};new=len(keep)+1
    program=parent['affine_count_dag'];remaining=[g for g in program['gates'] if not set(g['carry_axes'])&set(group)]
    builder=CountBuilder(program['free_inputs']);builder.gates=remaining;builder.width=n
    aliases=[(mapping.get(i),0,1 if i in mapping else 0) for i in range(n)]
    q=restrict_coefficients(builder.coefficients(),aliases,new)
    local=restrict_coefficients(cell['coefficients'],[(mapping[i],0,1) for i in axes]+[(new-1,0,1)],new)
    point=dict(modulus=m,target=1,variables=new,coefficients=[a+b for a,b in zip(q,local)],
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction='exact_terminal_sum_signed_virtual_conservation',source_parent_fingerprint=inverse_leaf_fingerprint(parent),
        removed_terminal_states=list(group),correction_forms=corrections,local_cell_axes=axes,
        promised_relation_cell=cell,uniform_linear_recurrence_proved=False,global_minimality_proved=False)
    for side in ('left','right'):
        old_weights=parent[side+'_weights'];weight=old_weights[group[0]]
        if any(old_weights[i]!=weight for i in group):
            raise ValueError('equal readout weights required for exact sum replacement')
        form=add(expression(parent[side+'_offset']),
            *(scale(expression(0,[(i,1)]),old_weights[i]) for i in keep),
            *(scale(f,weight) for f in corrections))
        weights=[0]*new
        for i,v in form['terms']:
            weights[mapping[i]]+=v
        weights[-1]=weight
        point[side+'_offset']=form['constant']%m;point[side+'_weights']=[v%m for v in weights]
    point['auxiliary_bits']=sum(not a and not b for a,b in zip(point['left_weights'],point['right_weights']))
    high=[mapping[i] for j,i,_ in binary_unit_decoder_ports(parent,'right') if j>=m.bit_length()-4]
    point['free_high_orbit']=dict(format='cryptoqubo.free-high-binary-orbit.v1',free_axes=high)
    point['verification']=verify_shared_leaf_certificate(point);point['metrics']=metrics(point)
    return point


def run(output,seconds=65):
    if output.exists():
        raise ValueError('fresh immutable virtual-conservation report required')
    base=ROOT/'research_results/compact_campaign_20261001'
    parent=json.loads((base/'round1898/independent8192.json').read_bytes())['records'][0]['candidate']
    parent['verification']=verify_shared_leaf_certificate(parent)
    zeros,_,_=chart(parent);n=parent['variables'];raw=np.asarray(zeros,dtype=np.uint64)
    mask=(1<<len(zeros))-1;columns=[packed((raw>>i)&1) for i in range(n)]
    builder=CountBuilder(parent['affine_count_dag']['free_inputs']);builder.width=n
    builder.gates=parent['affine_count_dag']['gates']
    module=BooleanReadoutModule(zeros,n,parent['modulus']);available=wire_bank(module,builder)
    report=dict(status='virtual_sum_conservation_in_progress',source_fingerprint=inverse_leaf_fingerprint(parent),
        wires=len(available),trials=0,Boolean_coordinates=0,groups=[],records=[],lp_attempts=0,
        LP_screens_NOT_exact_UNSAT=0,public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    start=time.monotonic();deadline=start+seconds;seen=set();pending=[]
    for size in (2,3,4):
        for group in terminal_groups(parent,size):
            original=counts([columns[i] for i in group],mask)
            pool=[]
            for port in available:
                if any(i in group for i,_ in port['expression']['terms']):
                    continue
                for phase in (0,1):
                    pool.append(dict(form=literal(port['expression'],phase),
                        column=port['column']^(mask if phase else 0),origin=port['origin']))
            # Constants make this include fewer corrections and integer shifts.
            pool.extend([dict(form=expression(k),column=mask if k else 0,origin='constant') for k in (0,1)])
            group_info=dict(states=list(group),correction_ports=len(pool),trials=0,Boolean_coordinates=0,complete=True)
            for picked in itertools.combinations_with_replacement(range(len(pool)),size-1):
                if report['trials']>=1000000 or time.monotonic()>=deadline-25:
                    group_info['complete']=False;break
                correction=counts([pool[i]['column'] for i in picked],mask)
                valid=0;truth=0
                for j,part in enumerate(correction):
                    valid|=part&original[j]
                    truth|=part&original[j+1]
                if valid|truth!=mask:
                    group_info['trials']+=1;report['trials']+=1;continue
                report['trials']+=1;group_info['trials']+=1
                key=(tuple(group),truth)
                if key in seen:
                    continue
                seen.add(key);report['Boolean_coordinates']+=1;group_info['Boolean_coordinates']+=1
                forms=[pool[i]['form'] for i in picked]
                base_axes={i for g in builder.gates if set(g['carry_axes'])&set(group)
                           for part in g['inputs'] for i,_ in part['terms']}
                base_axes.update(i for f in forms for i,_ in f['terms'])
                if len(base_axes)>10:
                    continue
                pending.append(dict(group=list(group),corrections=forms,axes=sorted(base_axes),truth=truth))
            report['groups'].append(group_info)
            if not group_info['complete']:
                break
        if report['groups'] and not report['groups'][-1]['complete']:
            break
    # Prefer genuine larger savings and smaller physical cuts. Context
    # enrichment is bounded to2 retained majority outputs, as in the known
    # exact butterfly control, rather than replacing global feasibility.
    pending.sort(key=lambda p:(-len(p['group']),len(p['axes'])))
    report['eligible_small_cut_coordinates']=len(pending);atomic_json(output,report)
    for case in pending:
        if time.monotonic()>=deadline or report['lp_attempts']>=256:
            break
        group=case['group'];base_axes=case['axes']
        extras=[i for g in builder.gates for i in g['carry_axes'] if i not in group and i not in base_axes]
        for count in (0,1,2):
            if len(base_axes)+count>10:
                break
            for extra in itertools.combinations(extras,count):
                if time.monotonic()>=deadline or report['lp_attempts']>=256:
                    break
                axes=sorted([*base_axes,*extra]);patterns=np.zeros(len(raw),dtype=np.uint64)
                for j,i in enumerate(axes):
                    patterns|=((raw>>i)&1)<<j
                care={}
                for j,word in enumerate(patterns):
                    bit=case['truth']>>j&1;word=int(word)
                    if word in care and care[word]!=bit:
                        raise ValueError('conservation context does not determine its exact output')
                    care[word]=bit
                result=local_cell(len(axes),care,seconds=.25);report['lp_attempts']+=1
                if result['candidate'] is None:
                    if result['status']=='LP_screen_no_positive_NOT_exact_UNSAT':
                        report['LP_screens_NOT_exact_UNSAT']+=1
                    continue
                cell=result['candidate']
                point=compose(parent,group,case['corrections'],axes,cell)
                report['records'].append(dict(candidate=point,source=parent,conservation=case|{'truth':None}))
                print('VIRTUAL_SUM_POSITIVE',len(group),point['metrics'],flush=True)
                atomic_json(output,report);break
            else:
                continue
            if report['records']:
                break
    report.update(status='finite_virtual_sum_conservation_complete',seconds=time.monotonic()-start)
    atomic_json(output,report)
    print('VIRTUAL_SUM_CENSUS',{k:v for k,v in report.items() if k not in ('groups','records')},flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
