"""Rebuild counted formulas and live parity domains without solver trust flags."""
from pathlib import Path
import argparse
import json
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_promoted_carry_core import load_source,copy_objective_shift,assembled_score
from scripts.polish_streaming_fixed_leaf import atomic_json,features,score
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf
from scripts.certify_counted_core_coefficient_bound import replay
from scripts.synthesize_promoted_carry_relation_cell import project_live_parity_family
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.search_counted_half_state_merges import contracted_case
from scripts.recognize_promoted_carry_windows import pattern_columns,solve_pattern_parities
from sat_qubo.shared_inverse_leaf import restrict_coefficients,metrics

DIRECTORY=ROOT/'research_results/compact_campaign_20261001'


def producer(round_number):
    data=json.loads((DIRECTORY/f'round{round_number}/campaign_summary.json').read_text())
    if data['status']!='complete' or data['unstarted_jobs'] or any(j['returncode'] for j in data['jobs']):
        raise ValueError('terminal successful producer required')
    return data


def audit_polish(round_number):
    producer(round_number);data=json.loads((DIRECTORY/f'round{round_number}/polish4096.json').read_text())
    case,established=load_source(json.loads((ROOT/data['source_report']).read_text()))
    q=tuple(data['best_core_coefficients'])
    if any(type(v) is not int for v in q):raise ValueError('integer coefficient vector required')
    bad,core=HalfCubeOracle(case,batch=16).scan(q,exact=True)
    _,Z=features(case['selected'],case['width'])
    if bad or np.any(Z.astype(np.int64)@np.asarray(q,dtype=np.int64)):
        raise ValueError('core semantic audit or old zero preservation failed')
    leaf=dict(established['shared_leaf']);leaf.pop('verification',None);leaf.pop('metrics',None)
    leaf['coefficients']=restrict_coefficients(q,tuple((i,0,1) for i in range(case['width'])),leaf['variables'])
    actual=compile_copy_compositional_leaf(leaf);stored=data['disjoint_leaf']
    for field in ('left_basis','right_basis','coefficients','existing_variables','auxiliary_bits',
                  'max_abs_coefficient','nonzero_coefficients','coefficient_l1'):
        if json.dumps(actual[field])!=json.dumps(stored[field]):raise ValueError('independent counted formula differs')
    if actual['verification']['all_zero_words']!=stored['verification']['all_zero_words']:
        raise ValueError('complete independently generated counted zero set differs')
    if assembled_score(q,copy_objective_shift(case))[0]!=actual['max_abs_coefficient']:
        raise ValueError('COPY objective differs from actual coefficient norm')
    old_zeros=set(established['shared_leaf']['verification']['all_zero_words'])
    if not old_zeros<=set(actual['verification']['source_shared_cube']['all_zero_words']):
        raise ValueError('an original complete semantic witness disappeared')
    return dict(round=round_number,status='independently_rebuilt_integer_counted_polish',
        actual_variables=actual['existing_variables'],auxiliary_bits=actual['auxiliary_bits'],
        actual_score=score(actual['coefficients']),core_assignments=core['assignments'],
        source_assignments=actual['verification']['source_shared_cube']['complete_cube_assignments'],
        disjoint_assignments_proved=actual['verification']['assignments'],unit_pairs=2048,
        all_original_unit_witnesses_preserved=True,public_catalog_mutated=False)


def audit_contexts():
    summary=producer(490)
    if len(summary['jobs'])!=12:raise ValueError('all12physical nonlinear contexts required')
    saved=json.loads((DIRECTORY/'round480/support8192.json').read_text());base=contracted_case(source=saved['source'])
    g=promoted_geometry(base);raw=tuple(i for i,w in enumerate(base['right_weights']) if w)+(base['width'],)
    target=g['span'].reduce(g['carry'])[0];records=[]
    for context in range(7,19):
        d=json.loads((DIRECTORY/f'round490/context{context}.json').read_text());axes=(*raw,context)
        if tuple(d['input_axes'])!=axes or d['inputs']!=10 or d['outputs']!=2:
            raise ValueError('context model does not use the recorded actual physical ports')
        patterns=pattern_columns(g['columns'],axes,len(g['words']));mask=sum(int(bool(p))<<i for i,p in enumerate(patterns))
        family=solve_pattern_parities(target,patterns,g['span'])
        p,k=project_live_parity_family(family['parity_particular'],family['parity_kernel'],mask)
        if (d['live_pattern_mask']!=mask or d['parity_particular']!=p or tuple(d['parity_kernel'])!=k or
            d['parity_family_parameters']!=len(k) or d['live_parity_variables']!=mask.bit_count()):
            raise ValueError('projected live family differs from independently reconstructed arithmetic')
        if d['integer_cell'] is not None:raise ValueError('positive cell requires complete multi-zero composition before closing this audit')
        records.append(dict(context=context,live_patterns=mask.bit_count(),projected_dimension=len(k),
            absent_directions_removed=len(family['parity_kernel'])-len(k),status=d['status'],
            numeric_stages=d['stages'],infeasibility_claimed=False))
    return records


def run(output):
    result=dict(format='cryptoqubo.counted-polish-context-independent-audit.v1',
        polishes=[audit_polish(rd) for rd in (492,494)],contexts=audit_contexts(),
        exact_restricted_bounds=[],public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    for rd in (499,500):
        producer(rd);report=json.loads((DIRECTORY/f'round{rd}/bound4096.json').read_text())
        result['exact_restricted_bounds'].append(dict(round=rd,**replay(report)))
    atomic_json(output,result);print({k:result[k] for k in ('polishes','exact_restricted_bounds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output)
