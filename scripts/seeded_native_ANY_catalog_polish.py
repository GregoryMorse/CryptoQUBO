"""Seeded all-representative maxQ refinement of verified compact leaves.

Integer coefficient bounds are supplied ONLY by independently verified
feasible seeds. The selector model may change the zero-witness section.
Archive the exact pre-polish catalog; audit the final literal frame, unit
coverage and polynomial independently. Numerical bounds are not global
radix-optimality proofs. A timeout retains the verified seed.
"""
from pathlib import Path
import argparse, copy, hashlib, json, shutil, sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, verify_shared_leaf, complement_shared_leaf, shared_leaf_rank, metrics)
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.probe_small_NAE_merge_charts import chart_for_new_separator
from scripts.probe_small_chart_ANY_sections import solve_ANY
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.search_threshold_native_frontier import same_decoder
from scripts.polish_streaming_fixed_leaf import atomic_json


def current_seed(parent):
    point=chart_for_new_separator(parent);audit=verify_shared_leaf(point)
    if audit['all_zero_words']!=gray_audit(point)['all_zero_words']:
        raise ValueError('seed integer oracles disagree')
    inherited={key:point.pop(key)for key in
        ('selected_complement_gauge_word','cell_chart_is_before_complement','coordinate_canonicalization')if key in point}
    if inherited:point['ancestral_literal_frame_metadata_NOT_current']=inherited
    if 'source_coordinate_proposal'in point:
        point['ancestral_source_coordinate_proposal']=copy.deepcopy(point['source_coordinate_proposal'])
    point.update(mapped_source_zero_words=audit['all_zero_words'],
        separator_required_zero_words_before_final_complement=audit['all_zero_words'],
        source_polynomial_restriction_claimed=False,
        source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(parent),
            construction_type='seeded_native_ANY_all_representative_coefficient_polish'))
    return point


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('seeded ANY catalog snapshot changed')
    catalog={p['modulus']:p for p in json.loads(raw)['entries']};seen=set();improved=[]
    for row in report['records']:
        parent=row['verified_seed'];m=parent['modulus'];point=row['candidate']
        if m in seen or inverse_leaf_fingerprint(parent)!=inverse_leaf_fingerprint(catalog[m]):
            raise ValueError('seeded ANY parent rebound or repeated')
        seen.add(m);seed=current_seed(parent)
        if inverse_leaf_fingerprint(seed)!=inverse_leaf_fingerprint(row['normalized_search_seed']):
            raise ValueError('normalized seed polynomial changed')
        if row['normalized_search_seed']['mapped_source_zero_words']!=seed['mapped_source_zero_words']:
            raise ValueError('normalized seed zero frame changed')
        vector=verify_shared_leaf(point);scalar=gray_audit(point)
        if vector['all_zero_words']!=scalar['all_zero_words']:raise ValueError('polished integer oracles disagree')
        care,_=teacher_words_in_current_frame(point,vector['all_zero_words'])
        if not care:raise ValueError('polished witness section empty')
        mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
        actual=complement_shared_leaf(point,mask)if mask else point
        if not same_decoder(actual,seed):raise ValueError('ANY polish changed decoder beyond saved NOT gauge')
        if point.get('source_coordinate_proposal',{}).get('source_fingerprint')!=inverse_leaf_fingerprint(parent):
            raise ValueError('ANY polish lineage changed')
        if shared_leaf_rank(point)>shared_leaf_rank(parent):raise ValueError('polish discarded a better verified seed')
        changed=shared_leaf_rank(point)<shared_leaf_rank(parent)
        if changed!=row['strict_improvement']:raise ValueError('polish improvement overclaimed')
        if changed:improved.append(m)
    if sorted(seen)!=sorted(report['requested_moduli']):raise ValueError('terminal ANY polish omitted requested modulus')
    return dict(verified_seeded_ANY_results=len(seen),strictly_improved_moduli=sorted(improved),
                no_new_physical_variables=True,global_radix_or_coefficient_optimality_NOT_claimed=True)


def run(output,moduli,*,seconds=30):
    import gurobipy as gp
    if output.exists()or not 1<=len(moduli)<=6 or len(set(moduli))!=len(moduli)or not 1<=seconds<=90:
        raise ValueError('fresh bounded seeded ANY polish required')
    raw=SHARED_CATALOG.read_bytes();catalog={p['modulus']:p for p in json.loads(raw)['entries']}
    if any(m not in catalog or not 1<=catalog[m]['variables']<=16 for m in moduli):
        raise ValueError('known dense-small verified seeds required')
    output.parent.mkdir(parents=True,exist_ok=True);snapshot=output.with_suffix('.source_catalog.json')
    if snapshot.exists():raise ValueError('immutable catalog snapshot already exists')
    shutil.copy2(SHARED_CATALOG,snapshot);records=[]
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for m in moduli:
            parent=catalog[m];seed=current_seed(parent);result=solve_ANY(seed,env,seconds=seconds,seed=seed)
            result.update(verified_seed=parent,normalized_search_seed=seed,
                          strict_improvement=shared_leaf_rank(result['candidate'])<shared_leaf_rank(parent))
            records.append(result);atomic_json(output,dict(status='running',records=records))
            print('SEEDED_ANY',m,result['strict_improvement'],metrics(parent),metrics(result['candidate']),flush=True)
    report=dict(format='cryptoqubo.seeded-native-ANY-catalog-polish.v1',
        status='finite_seeded_native_ANY_catalog_polish_complete',
        source=dict(path=snapshot.resolve().relative_to(ROOT).as_posix(),sha256=hashlib.sha256(raw).hexdigest()),
        requested_moduli=moduli,records=records,verified_candidate_parent_portfolio=[catalog[m]for m in moduli],
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    report['independent_replay']=replay(report);atomic_json(output,report);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',required=True);p.add_argument('--seconds',type=float,default=30)
    a=p.parse_args();run(a.output,a.moduli,seconds=a.seconds)
