"""Fast complete-care count-label combinations for non-dyadic two-output roots."""
from pathlib import Path
from itertools import combinations_with_replacement, product
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.non_dyadic_count_packets import packet, zero_codes
from compiler.binary_count_packets import coordinates_if_in_span
from compiler.zero_chart_dyadic_lift import chart, energy
from compiler.affine_count_circuit import expression
from compiler.certified_cell_program import coefficients, verify_leaf_program
from compiler.certified_cell_gauge import zero_word_gauge_choice, transform_program
from compiler.majority_polarity_ports import orbit_wires
from compiler.affine_port_lift_certificate import MATERIAL, KINDS
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint, metrics, residues)


def propose(parent, payload, selected, form, weights, delta, words):
    n, m = parent['variables'], parent['modulus']
    blocks = [dict(form=f, weights=[2]) for i, f in enumerate(payload['forms']) if i not in selected]
    blocks.append(dict(form=form, weights=list(weights)))
    width = n+sum(len(b['weights']) for b in blocks)+1
    program = copy.deepcopy(parent['certified_cell_program'])
    program['variables'] = width
    axis = n
    for j, block in enumerate(blocks):
        block['axes'] = list(range(axis, axis+len(block['weights'])))
        terms = [(i, v) for i, v in enumerate(block['form'][1:]) if v]
        terms += [(i, -weight) for i, weight in zip(block['axes'], block['weights'])]
        program['atoms'].append(dict(id='non_dyadic_packet:'+str(j), kind='integer_root',
            form=expression(block['form'][0], terms)))
        axis += len(block['weights'])
    phase = [a ^ b for a, b in zip(payload['phase'], delta)]
    point = dict(modulus=2*m, target=1, variables=width, auxiliary_bits=0,
        coefficients=coefficients(program), certified_cell_program=program,
        left_offset=(parent['left_offset']+m*phase[0]) % (2*m),
        left_weights=[*(v+m*p for v, p in zip(parent['left_weights'], phase[1:])), *([m]*(width-n))],
        right_offset=parent['right_offset'], right_weights=[*parent['right_weights'], *([0]*(width-n-1)), m])
    verify_leaf_program(point)
    all_zeros, representatives, ambiguity_rows = [], {}, 0
    for old_word in map(int, words):
        extensions = [old_word]
        for block in blocks:
            value = block['form'][0]+sum(v*(old_word >> i & 1) for i, v in enumerate(block['form'][1:]))
            if len(block['weights']) == 1:
                if not 0 <= value <= 3:
                    raise ValueError('ordinary block left its exact complete-parent range')
                codes = (value//2,)
            elif block['weights'] == [2, 4, 8]:
                if not 0 <= value <= 15:
                    raise ValueError('three-output binary counter left its exact range')
                codes = (value//2,)
            else:
                codes = zero_codes(value, tuple(block['weights']))
                if not codes or len({c.bit_count() & 1 for c in codes}) != 1:
                    raise ValueError('weighted packet has no zero or conflicting arithmetic parities')
                ambiguity_rows += len(codes) > 1
            extensions = [w | sum((code >> j & 1) << index for j, index in enumerate(block['axes']))
                          for w, code in product(extensions, codes)]
        for extension, orbit in product(extensions, (0, 1)):
            full = extension | (orbit << (width-1))
            x, y = residues(point, [full >> i & 1 for i in range(width)])
            if energy(point['coefficients'], width, full) or x*y % (2*m) != 1:
                raise ValueError('a weighted-packet zero violates energy or arithmetic')
            all_zeros.append(full)
            representatives.setdefault((x, y), full)
    if (len(set(all_zeros)) != len(all_zeros) or len(all_zeros) > 2*m
            or set(representatives) != {(x, pow(x, -1, 2*m)) for x in range(1, 2*m, 2)}):
        raise ValueError('weighted packet misses a unit or repeats an enumerated code')
    # Gauge helper retains its16384-word allocation guard. One representative
    # per unit is a legitimate tested subset,NOT all possible zero gauges.
    gauge, score = zero_word_gauge_choice(point, list(representatives.values()))
    point = transform_program(point, gauge)
    point['metrics'] = metrics(point)
    return dict(point=point, blocks=blocks, phase=phase, gauge=gauge,
        parent={k: copy.deepcopy(parent[k]) for k in (*MATERIAL, *KINDS, 'certified_cell_program') if k in parent},
        complete_zero_words_before_gauge=sorted(all_zeros), complete_unit_pairs=len(representatives),
        physical_zero_count=len(all_zeros), ambiguous_parent_rows=ambiguity_rows,
        globally_nonnegative_program_replayed=True,
        completeness_reason='Nonnegative parent and root sum;allzero output codes enumerated at EVERYcompleteparentzero.',
        gauge_scope='One representative per unit;NOTallzero gauges when packet is ambiguous.',
        portable_ambiguous_weighted_count_certificate_NOT_yet_implemented=True,
        MUST_NOT_publish_under_stale_unique_binary_digit_proof=True)


def run(output, modulus):
    if (output.exists() or modulus not in (16384, 32768)
            or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh current source-bound non-dyadic packet query required')
    started = time.monotonic()
    leaf = compile_shared_inverse_leaf(modulus)
    payload = leaf['affine_port_lift']
    parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, columns, _ = chart(parent)
    words = np.asarray(zeros, dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    old_values = [A@np.asarray(f, dtype=np.int64) for f in payload['forms']]
    full_mask = (1 << len(B))-1
    affine = BinarySpan((full_mask, *columns))
    span = BinarySpan((full_mask, *columns, *(bit_column(v//2) for v in old_values)))
    if len(span.basis) != n+1+len(old_values):
        raise ValueError('reviewed affine/old-state truth columns must remain independent')
    base = ROOT/'research_results/compact_campaign_20261001'
    counts, source_hashes = {}, {}
    def add_count(form, origin):
        if len(form) != n+1 or any(type(v) is not int for v in form) or sum(map(abs, form)) >= 2**20:
            raise ValueError('exact aligned count form required')
        value = A@np.asarray(form, dtype=np.int64)
        if np.any((value < 0) | (value > 3)):
            raise ValueError('count label failed independent actual full-care range')
        high = bit_column(value//2)
        counts.setdefault(tuple(form), dict(form=list(form), low=bit_column(value & 1), high=high,
            code=affine.reduce(high)[0], origin=origin))
    for i, form in enumerate(payload['forms']):
        add_count(form, 'actual_current:'+str(i))
    if modulus == 32768:
        source = base/'round2074/bank.json'
        if sha(source) != 'aa1ccbba47d9dd7db6086155ee65f094b6b85646daf582ecd6d9ec21b3bc611a':
            raise ValueError('reviewed full count-label bank changed')
        saved = json.loads(source.read_bytes())
        if saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
            raise ValueError('pooled count labels have a different parent')
        source_hashes[source.relative_to(ROOT).as_posix()] = sha(source)
        for group in saved['class_pools']:
            for form in group['forms']:
                add_count(form, 'all_recovered_labels')
    else:
        for name, expected in (('round2080/labels16384.json','f7fbdf343e206ea8f66cf110bec7b9aa87e4c664aac6c6a878c1a70f2d73ae4c'),
                               ('round2014/ranges.json','9c31c71f2d75513b8a492cb01b58b251fc4e8a9dde625166cae1286ea4bb89a7')):
            source = base/name
            if sha(source) != expected:
                raise ValueError('reviewed ancestor count-label source changed')
            source_hashes[name] = sha(source)
            for row in json.loads(source.read_bytes())['records']:
                if row['result']['form'] is not None:
                    add_count(row['result']['form'], name)
    for value in range(4):
        add_count([value]+[0]*n, 'constant')
    groups = {}
    for value in counts.values():
        groups.setdefault(value['code'], []).append(value)
    key = lambda v: (max(map(abs,v['form'])),sum(map(abs,v['form'])),v['form'])
    small_forms = [min(group,key=key)['form'] for group in groups.values()]+payload['forms']
    def oriented(forms):
        result = {}
        for form in forms:
            for f in (list(form), [3-form[0], *[-v for v in form[1:]]]):
                value = A@np.asarray(f,dtype=np.int64)
                result.setdefault(tuple(f),dict(form=f,low=bit_column(value & 1),high=bit_column(value//2)))
        return list(result.values())
    all_counts = oriented([v['form'] for v in counts.values()])
    small_counts = oriented(small_forms)
    if len(all_counts)>320 or len(small_counts)>96:
        raise ValueError('reviewed finite count-label bank limit exceeded')
    wires = {}
    def add_wire(form):
        if len(form)!=n+1 or any(type(v)is not int for v in form) or sum(map(abs,form))>=2**20:
            raise ValueError('aligned exact Boolean readout required')
        values=A@np.asarray(form,dtype=np.int64)
        if np.any((values!=0)&(values!=1)):
            raise ValueError('readout is not Boolean on the actual complete parent')
        wires.setdefault(tuple(form),dict(form=form,truth=bit_column(values)))
    if modulus==32768:
        source=base/'round2086/cosets.json'
        if sha(source)!='1a5ccb42e79b6cb46f07cb8cac9bf00d3f2e2aa2493a0a8a3bcd9a7e700193ac':
            raise ValueError('reviewed readout bank changed')
        saved=json.loads(source.read_bytes())
        if saved['parent_fingerprint']!=inverse_leaf_fingerprint(parent):
            raise ValueError('readout bank has a different parent')
        source_hashes[source.relative_to(ROOT).as_posix()]=sha(source)
        forms=[row['form']for row in saved['wires']]
    else:
        available,added,audit=orbit_wires(parent,list(map(int,words)))
        forms=[]
        for port in (*available,*added):
            form=[port['form']['constant']]+[0]*n
            for i,value in port['form']['terms']:
                form[i+1]+=value
            forms.append(form)
    for form in forms:
        add_wire(list(form))
        add_wire([1-form[0],*[-v for v in form[1:]]])
    constant_wires=[dict(form=[c]+[0]*n,truth=full_mask if c else 0)for c in(0,1)]
    if len(wires)>320:
        raise ValueError('reviewed finite readout bank limit exceeded')
    report=dict(status='non_dyadic_packet_scan_running',modulus=modulus,source_catalog_sha256=sha(SHARED_CATALOG),
        source_fingerprint=inverse_leaf_fingerprint(leaf),parent_fingerprint=inverse_leaf_fingerprint(parent),
        source_files_sha256=source_hashes,complete_parent_rows=len(B),all_oriented_count_labels=len(all_counts),
        small_oriented_counts=len(small_counts),oriented_Boolean_wires=len(wires),stages=[],
        best=None,proposal=None,catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,report)
    best_score=None
    search_start=time.monotonic()
    for name,count_bank,wire_bank in(('all_labels_plus_constant',all_counts,constant_wires),
                                     ('class_representatives_plus_readout',small_counts,list(wires.values()))):
        stage=dict(name=name,declared_checks=len(count_bank)*(len(count_bank)+1)//2*len(wire_bank)*2,
            checks=0,range_valid=0,span_matches=0,productive=0,complete=False)
        stopped=False
        for i,j in combinations_with_replacement(range(len(count_bank)),2):
            a,b=count_bank[i],count_bank[j]
            for wire_index,wire in enumerate(wire_bank):
                for weights in((2,3),(3,3)):
                    if time.monotonic()-search_start>70 or sum(s['checks']for s in report['stages'])+stage['checks']>=2500000:
                        stopped=True
                        break
                    stage['checks']+=1
                    parity,bad=packet(a['low'],a['high'],b['low'],b['high'],wire['truth'],weights,full_mask)
                    if bad:
                        continue
                    stage['range_valid']+=1
                    word=coordinates_if_in_span(span.basis,parity)
                    if word is None:
                        continue
                    stage['span_matches']+=1
                    selected=[k for k in range(len(old_values))if word>>(n+1+k)&1]
                    if len(selected)<3:
                        continue
                    stage['productive']+=1
                    form=[x+y+z for x,y,z in zip(a['form'],b['form'],wire['form'])]
                    score=(-len(selected),max(map(abs,form)),sum(map(abs,form)),weights,form)
                    if best_score is None or score<best_score:
                        best_score=score
                        report['best']=dict(stage=name,count_indices=[i,j],wire_index=wire_index,weights=list(weights),
                            form=form,selected=selected,affine_delta=[word>>t&1 for t in range(n+1)])
                if stopped:break
            if stopped:break
        stage['complete']=not stopped
        report['stages'].append(stage)
        atomic_json(output,report)
        print('NON_DYADIC_STAGE',modulus,stage,flush=True)
        if stopped:break
    if report['best'] is not None:
        best=report['best']
        report['proposal']=propose(parent,payload,best['selected'],best['form'],tuple(best['weights']),best['affine_delta'],words)
    report.update(status='finite_non_dyadic_count_packet_scan_finished',seconds=time.monotonic()-started)
    atomic_json(output,report)
    print('NON_DYADIC_FINAL',modulus,'best',report['best'],'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    run(a.output,a.modulus)
