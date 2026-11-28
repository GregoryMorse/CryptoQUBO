"""Try the irreducible five-input supersets of the certified arithmetic anchors."""
from pathlib import Path
import argparse,json,sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.arithmetic_graph_cells import problem
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from compiler.five_input_arithmetic_cells import extend_anchor,solve_five
from compiler.popcount_relation_cell import absorb_unused_by_free_high_orbit
from compiler.relation_cell_replacement import candidate
from compiler.semantic_cell_replacement import prepare_projection
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,shared_leaf_rank,metrics
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output,slices,seconds,reduced_ring=False,care_signed=False,rule_source=None,unresolved_from=None,
        signed_rule_source=None,signed_orbits=True):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh output required')
    census=json.loads(slices.read_bytes());catalog=FiniteRelationCellCatalog()
    root=ROOT/'research_results/compact_campaign_20261001'
    old=json.loads((root/'round2564/locality.json').read_bytes())
    saved=json.loads((root/'round2572/joint.json').read_bytes())
    if census['source_catalog_sha256']!=EXPECTED or old['source_catalog_sha256']!=EXPECTED or saved['source_catalog_sha256']!=EXPECTED:
        raise ValueError('shared source catalog changed')
    rules=[];seen=set()
    def store(rule):
        s=tuple(rule['required_zero_points']);w=rule['implied_zero_point']
        if (s,w) in seen:return
        mask=np.uint64(sum(1<<i for i in s))
        if np.any(((catalog.Z&mask)==mask)&((catalog.Z&np.uint64(1<<w))==0)):
            raise ValueError('old sliced implication failed replay')
        rules.append(rule);seen.add((s,w))
    for r in saved['records']:
        for rule in r['solve'].get('all_applied_zero_implications',[]):store(rule)
    if rule_source is not None:
        source=json.loads(rule_source.read_bytes())
        if source['source_catalog_sha256']!=EXPECTED or source['status']!='complete':
            raise ValueError('terminal current-epoch rule source required')
        for r in source['records']:
            for rule in r['solve'].get('slice_implication_certificates',[]):store(rule)
    signed_rules=[]
    if signed_rule_source is not None:
        source=json.loads(signed_rule_source.read_bytes())
        if (not care_signed or source['source_catalog_sha256']!=EXPECTED or source['status']!='complete'
                or not source['care_signed']):
            raise ValueError('terminal current-epoch signed rule source required')
        signed_rules=[rule for r in source['records'] for rule in r['solve']['seven_native_certificates']]
    def key(r):return r['modulus'],tuple(r['axes']),tuple(r['anchor']),r['extra_input']
    todo=None
    if unresolved_from is not None:
        source=json.loads(unresolved_from.read_bytes())
        if source['source_catalog_sha256']!=EXPECTED or source['status']!='complete':
            raise ValueError('terminal current-epoch scope source required')
        todo={key(r) for r in source['records'] if r['solve']['status'] in (
            'deadline_or_unknown_NOT_infeasibility','local_separator_unresolved_NOT_infeasibility')}
    report=dict(status='running',source_catalog_sha256=EXPECTED,verified_candidates=[],records=[],
                modular_catalog_mutated=False,transferred_slice_rules=len(rules) if not care_signed else 0,
                signed_source_certificates=len(signed_rules),signed_orbits=signed_orbits,
                reduced_ring=reduced_ring,care_signed=care_signed,
                scope='Only five-input extensions of the three old anchors that did not reduce by a constant slice.')
    for r in census['records']:
        if r['reduces_to_anchor'] or (todo is not None and key(r) not in todo):continue
        match=[scope for case in old['records'] if (case['modulus'],case['axes'])==(r['modulus'],r['axes'])
               for scope in case['arithmetic_possible_scopes'] if scope['inputs']==r['anchor']]
        if len(match)!=1:raise ValueError('anchor census differs')
        parent=compile_shared_inverse_leaf(r['modulus']);p=prepare_projection(parent,r['axes'],joint=True)
        data=extend_anchor(p,problem(p,r['anchor'],match[0]['nonlinear_monomial_coefficients'],
                                     scale=None if reduced_ring else 1),r['extra_input'])
        if care_signed and len(data['present'])==32:continue
        a=solve_five(data,catalog,seconds=seconds,stepped_cuts=rules,care_signed=care_signed,
                     signed_cuts=signed_rules,signed_orbits=signed_orbits)
        for rule in a['slice_implication_certificates']:store(rule)
        report['records'].append(dict(r,solve=a,scale=data['scale'],effective_modulus=data['effective_modulus']))
        if a['status']=='integer_verified_five_input_relation':
            C=data['base_coefficients'].copy();m=parent['modulus']
            C[:,0]=(C[:,0]+data['scale']*np.asarray(a['local_affine_coefficients'],dtype=np.int64))%m
            extra=np.zeros((2,2),dtype=np.int64);extra[:,0]=data['scale']*np.asarray(a['output_weights'],dtype=np.int64)
            child=candidate(parent,p,C,extra,data['inputs'],dict(id='native_five_input_arithmetic',graph_code=a['graph_code'],
                coefficients=a['relation']['coefficients'],zero_truth_mask=a['relation']['zero_truth_mask'],
                native_graph_kind='seven-native-care-signed-LP' if care_signed else 'seven-native-partial-pair-LP'))
            child['verification'],child['independent_scalar_audit']=audit(child)
            if child['auxiliary_bits']:
                child=absorb_unused_by_free_high_orbit(child);child['verification'],child['independent_scalar_audit']=audit(child)
            if shared_leaf_rank(child)<shared_leaf_rank(parent):
                path=output.parent/f'm{m}_axis{"_".join(map(str,r["axes"]))}_extra{r["extra_input"]}.json'
                atomic_json(path,child)
                report['verified_candidates'].append(dict(path=path.name,modulus=m,metrics=metrics(child)))
        atomic_json(output,report)
        print('FIVE_INPUT',r['modulus'],r['axes'],r['extra_input'],a['care_patterns'],a['status'],a['iterations'],flush=True)
    validate_current_catalog();report['status']='complete';atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--slices',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=12);p.add_argument('--reduced-ring',action='store_true')
    p.add_argument('--care-signed',action='store_true')
    p.add_argument('--rule-source',type=Path);p.add_argument('--unresolved-from',type=Path)
    p.add_argument('--signed-rule-source',type=Path);p.add_argument('--no-signed-orbits',action='store_true')
    a=p.parse_args();run(a.output.resolve(),a.slices.resolve(),a.seconds,a.reduced_ring,a.care_signed,
                         a.rule_source,a.unresolved_from,a.signed_rule_source,not a.no_signed_orbits)
