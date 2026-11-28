"""Scalar independent audit of the finite centered-base arithmetic portfolio."""
from pathlib import Path
import argparse
import copy
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.joint_decoder_group_coordinates import project
from compiler.affine_decoder_equivalence import medium_decoder_geometry_key
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.audit_mandatory_ANY_exclusions import scalar_groups
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha


def run(source,output):
    validate_current_catalog();successful(source.parent,1365)
    if output.exists():raise ValueError('fresh independent centered-base audit required')
    data=json.loads(source.read_bytes())
    if data['source_catalog_sha256']!=EXPECTED or data['verified_candidates']:
        raise ValueError('same-epoch negative portfolio expected; positives need separate admission')
    for name,digest in data['sources'].items():
        if sha(ROOT/name)!=digest:raise ValueError('source group grammar changed')
    base=ROOT/'research_results/compact_campaign_20261001'
    old=json.loads((base/'round2494/groups.json').read_bytes())
    prior=json.loads((base/'round2496/groups.json').read_bytes())
    parents={row['modulus']:row['parent']for row in old['parents']}
    proposals={row['chart_id']:row for row in data['new_geometries']}
    old_geometries={medium_decoder_geometry_key(r['chart'])for r in prior['records']}
    records=[];new_geometry_keys=set()
    for row in data['records']:
        item=proposals[row['chart_id']];p=item['proposal'];parent=parents[p['modulus']]
        seed={k:copy.deepcopy(parent[k])for k in('modulus','target','variables','auxiliary_bits',
            'left_offset','right_offset','left_weights','right_weights')}
        seed.update(arithmetic_only_NOT_a_QUBO=True,mapped_source_zero_words=parent['verification']['all_zero_words'])
        replayed=project(seed,p['axes'],p['generators'],p['local_radices'],base=p['group_base'])
        if replayed!=p:raise ValueError('literal arithmetic recoding did not replay')
        chart=canonical_medium_chart(replayed);geometry=medium_decoder_geometry_key(chart)
        if (chart_key(chart)!=row['chart_id']or geometry!=item['geometry']or geometry!=row['geometry']
                or geometry in old_geometries or geometry in new_geometry_keys):
            raise ValueError('new decoder geometry is duplicated or unbound')
        new_geometry_keys.add(geometry);m=chart['modulus']
        if any((2*chart[s+'_offset']+sum(chart[s+'_weights']))%m for s in('left','right')):
            raise ValueError('decoder is not exactly complement-negating')
        complete=scalar_groups(chart);forced=set(complete['forced_zero_words'])
        if complete['exact_partition_key']!=row['group_counts']['exact_partition_key']:
            raise ValueError('scalar complete-native unit groups disagree')
        sections=[]
        for section in row['sections']:
            result=section['result'];proof=result['exact_farkas']
            if proof is None:raise ValueError('claimed finite negative has no exact native proof')
            if not set(proof['zero_rows'])<=set(result['care_words']):raise ValueError('proof uses an unselected zero')
            covered=set()
            for w in result['care_words']:
                a,b=[(chart[s+'_offset']+sum(v*(w>>i&1)for i,v in enumerate(chart[s+'_weights'])))%m
                     for s in('left','right')]
                if a*b%m!=1:raise ValueError('section contains an invalid representative')
                covered.add(a)
            if len(covered)!=len(complete['groups']):raise ValueError('selected section lacks complete unit coverage')
            identity=scalar_conflict(dict(chart=chart,care_words=result['care_words'],exact_farkas=proof))
            sections.append(dict(rule=section['rule'],exact_native_conflict=identity,
                                 ALL_transversals_excluded=set(proof['zero_rows'])<=forced))
        records.append(dict(chart_id=row['chart_id'],geometry=geometry,modulus=m,variables=chart['variables'],
            scalar_native_assignments=complete['assignments'],native_unit_groups=len(complete['groups']),
            singleton_unit_groups=len(forced),sections=sections,
            ALL_transversals_excluded=any(s['ALL_transversals_excluded']for s in sections)))
    if data['all_declared_new_geometries_tested']and len(records)!=data['declared_new_geometries']:
        raise ValueError('claimed finite new-geometry coverage incomplete')
    report=dict(status='centered_group_portfolio_independently_replayed',source_sha256=sha(source),
        source_catalog_sha256=EXPECTED,records=records,prior_unique_geometries=len(old_geometries),
        tested_new_unique_geometries=len(new_geometry_keys),
        exact_ANY_excluded_decoders=sum(r['ALL_transversals_excluded']for r in records),
        fixed_section_only_decoders=sum(not r['ALL_transversals_excluded']for r in records),
        catalog_mutated=False,new_catalog_entries=0,global_encoding_lower_bound_claimed=False,
        scope='Only these finite new affine decoder geometries. Fixed-section negatives do not exclude alternate representatives.')
    validate_current_catalog();atomic_json(output,report)
    print('CENTERED_GROUP_INDEPENDENT_AUDIT',len(records),report['exact_ANY_excluded_decoders'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source.resolve(),a.output.resolve())
