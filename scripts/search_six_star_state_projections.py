"""Compress the successful six-output carry by explicit parity partitions.

For four outputs there are65 set partitions of six teacher states, and for
five there are15. Each block is replaced by its parity. The arithmetic
survives identically, but quadratic separability is tested, NOT assumed.
First run the small output-field LP; only survivors see the quadratic LP.
Exact Farkas dependencies are replayed. Integer positive cells receive a
bounded full26-bit local minimum and the complete counted constructor proof.
No general four-/five-state infeasibility or uniform recurrence is claimed.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.search_relation_code_field_benders import oracle,replay_code_cut
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.polish_streaming_fixed_leaf import atomic_json


def partitions(size,blocks):
    if not 1<=blocks<=size<=8:raise ValueError('small literal set partition required')
    def extend(labels):
        if len(labels)==size:
            if max(labels)+1==blocks:
                yield tuple(tuple(i for i,j in enumerate(labels) if j==b) for b in range(blocks))
            return
        for label in range(min(blocks-1,max(labels)+1)+1):
            yield from extend((*labels,label))
    yield from extend((0,))


def project_codes(columns,partition,rows):
    if sorted(i for block in partition for i in block)!=list(range(len(columns))):
        raise ValueError('every teacher output must occur exactly once')
    result=np.zeros(rows,dtype=np.int8)
    for j,block in enumerate(partition):
        value=0
        for i in block:value^=columns[i]
        result|=np.asarray([value>>i&1 for i in range(rows)],dtype=np.int8)<<j
    return result


def teacher_geometry(record):
    base=audited_active_core(record['source']);g=promoted_geometry(base);columns=[];mask=(1<<len(g['words']))-1
    for gate in record['nonnegative_gate_sum']:
        literals=[g['columns'][a]^(mask if p else 0) for a,p in zip(gate['inputs'],gate.get('phases',(0,0,0)))]
        a,b,c=literals;columns.append((a&b)|(a&c)|(b&c))
    if len(columns)!=6:raise ValueError('exact six-majority teacher required')
    parity=0
    for c in columns:parity^=c
    if g['span'].reduce(g['carry']^parity)[0]:raise ValueError('teacher does not match actual carry modulo affine phase')
    return base,g,tuple(columns)


def run(source,output,*,outputs=4,seconds=60,all_successes=False):
    import gurobipy as gp
    if outputs not in (2,3,4,5) or not 1<=seconds<=120:raise ValueError('bounded two-to-five-output projection experiment')
    start=time.monotonic();data=json.loads(source.read_text());record=data['cell'];base,g,columns=teacher_geometry(record)
    inputs=base['width']+1;X=np.asarray([[w>>j&1 for j in range(inputs)] for w in g['words']],dtype=np.int8)
    grammar=tuple(partitions(6,outputs));cases=[];deadline=start+seconds
    report=dict(format='cryptoqubo.six-star-parity-projections.v1',source=source.as_posix(),
        teacher_cell=record,outputs=outputs,grammar_size=len(grammar),cases=cases,
        status='running',enumerate_all_feasible_partitions=bool(all_successes),verified_candidates=[],
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        global_or_other_codebook_infeasibility_NOT_claimed=True)
    def save():
        report.update(seconds=time.monotonic()-start,cases_tested=len(cases),
            exact_field_rejections=sum(c.get('field',{}).get('status')=='exact_obstruction' for c in cases),
            quadratic_LPs=sum('quadratic' in c for c in cases))
        atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for partition in grammar:
            if time.monotonic()+.05>=deadline:report['status']='deadline_partial_partition_grammar';save();return report
            codes=project_codes(columns,partition,len(X));case=dict(partition=partition)
            field=oracle(env,X,codes,'field',min(.7,max(.01,deadline-time.monotonic())),outputs=outputs);case['field']=field
            if field['status']=='exact_obstruction':replay_code_cut(X,field)
            elif field['status']=='field_feasible':
                quad=oracle(env,X,codes,'quadratic',min(3,max(.01,deadline-time.monotonic())),outputs=outputs);case['quadratic']=quad
                if quad['status']=='exact_obstruction':replay_code_cut(X,quad)
                elif quad['status']=='integer_quadratic_care_graph':
                    cell=dict(source=record['source'],input_axes=list(range(inputs)),outputs=outputs,
                        integer_cell=quad['integer_cell'],parity_by_live_pattern=quad['parity_by_live_pattern'])
                    built=compile_record(cell,exact_local_minimum=True)
                    case.update(cell=cell,compiled=built)
                    if all_successes:
                        path=output.with_name(output.stem+f'_candidate{len(cases):03d}.json')
                        atomic_json(path,dict(format='cryptoqubo.six-star-partition-candidate.v1',teacher_cell=record,best_case=case))
                        f=built['disjoint_leaf']
                        report['verified_candidates'].append(dict(path=path.as_posix(),partition=partition,
                            variables=f['existing_variables'],maxQ=f['max_abs_coefficient'],nnz=f['nonzero_coefficients'],L1=f['coefficient_l1']))
                        case.pop('cell');case.pop('compiled');case['verified_candidate']=path.as_posix()
                        cases.append(case);save();continue
                    report.update(status='verified_compressed_six_star_lift',best_case=case)
                    cases.append(case);save()
                    print(dict(status=report['status'],outputs=outputs,variables=built['disjoint_leaf']['existing_variables'],
                        maxQ=built['disjoint_leaf']['max_abs_coefficient']),flush=True)
                    return report
            cases.append(case)
            if len(cases)%5==0:save()
    report['status']='complete_finite_partition_grammar';save()
    print({k:report[k] for k in ('status','outputs','cases_tested','exact_field_rejections','quadratic_LPs','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--outputs',type=int,default=4)
    p.add_argument('--seconds',type=float,default=60);p.add_argument('--all-successes',action='store_true');a=p.parse_args()
    run(a.source,a.output,outputs=a.outputs,seconds=a.seconds,all_successes=a.all_successes)
