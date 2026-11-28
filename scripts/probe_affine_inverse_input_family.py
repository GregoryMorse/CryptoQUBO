"""Source-bound joint synthesis from a finite low-level inverse-radix grammar."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_inverse_radix_family import census,lift_template
from compiler.decoder_spectator_quotient import lift_candidate
from scripts.synthesize_joint_cyclic_inverse_cell import problem,selected_chart,solve
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,inverse_leaf_fingerprint,metrics


def build_family(output):
    if output.exists():raise ValueError('fresh finite radix grammar required')
    result=dict(format='cryptoqubo.affine-inverse-input-radix-census.v1',
        status='finite_low_modulus_affine_inverse_census_complete',census=census(64),
        higher_modulus_QUBO_constructed=False,public_catalog_mutated=False)
    atomic_json(output,result);print('AFFINE_INVERSE_GRAMMAR',result['census']['affine_inverse_bases'],len(result['census']['NOT_unit_classes']),flush=True)
    return result


def replay(report,source_loader=None):
    read=lambda ref:source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    source=read(report['source']);family=read(report['family'])
    if hashlib.sha256(source).hexdigest()!=report['source']['sha256']or hashlib.sha256(family).hexdigest()!=report['family']['sha256']:
        raise ValueError('affine input-family source changed')
    parent=json.loads(source)['source_parent'];verify_shared_leaf(parent)
    grammar=json.loads(family)['census']
    if grammar!=census(64):raise ValueError('base affine-inverse census changed')
    weights=grammar['NOT_unit_classes'][report['family_index']]['right_weights']
    template=lift_template(parent['modulus'],weights);row=report['records'][0]
    expected=problem(template,row['problem']['target_state_digits'])
    if expected!=row['problem']or template!=report['arithmetic_template']:raise ValueError('arithmetic template rebound')
    if row.get('engine')in('geometry_benders','geometry_sat'):
        from scripts.synthesize_cyclic_cell_geometry_benders import replay_geometry
        replay_geometry(row,source_loader)
    candidate=row['candidate']
    if candidate is not None:
        chosen=row['chosen_readout'];chart=selected_chart(template,expected,chosen['weights'],chosen['shears'],chosen['base'])
        axes=[expected['kept'].index(i)for i in expected['spectators']]
        fresh=lift_candidate(chart,candidate['spectator_cell_coefficients'],axes)
        if inverse_leaf_fingerprint(fresh)!=inverse_leaf_fingerprint(candidate):raise ValueError('affine family candidate changed')
        if candidate['source_coordinate_proposal']['source_fingerprint']!=inverse_leaf_fingerprint(parent):
            raise ValueError('candidate reference parent changed')
    return dict(exact_small_identity_grammar_replayed=True,source_bound_integer_positive=candidate is not None,
        higher_width_exhaustion_or_minimality_NOT_claimed=True)


def run(source,family,output,index,digits,seconds=15,method='indicator',geometry_bank=None,cube_limit=512):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable affine-radix case required')
    raw=source.read_bytes();data=json.loads(raw);parent=data['source_parent'];verify_shared_leaf(parent)
    family_raw=family.read_bytes();grammar=json.loads(family_raw)['census']
    if grammar!=census(64)or type(index)is not int or not 0<=index<len(grammar['NOT_unit_classes']):
        raise ValueError('exact finite grammar and literal class index required')
    template=lift_template(parent['modulus'],grammar['NOT_unit_classes'][index]['right_weights'])
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        result=solve(template,digits,env,seconds=seconds,method=method,geometry_bank=geometry_bank,cube_limit=cube_limit)
    if result['candidate']is not None:
        proposal=result['candidate']['source_coordinate_proposal']
        proposal.update(source_fingerprint=inverse_leaf_fingerprint(parent),
            arithmetic_template_NOT_a_verified_energy_source=True,
            low_modulus_radix_class=index,reference_parent_arithmetic_map_NOT_claimed=True)
    report=dict(format='cryptoqubo.affine-inverse-input-family-probe.v1',status='finite_affine_input_radix_case_complete',
        source=dict(path=source.as_posix(),sha256=hashlib.sha256(raw).hexdigest()),
        family=dict(path=family.as_posix(),sha256=hashlib.sha256(family_raw).hexdigest()),family_index=index,
        arithmetic_template=template,records=[result],verified_candidate_parent_portfolio=[parent],
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    report['independent_replay']=replay(report);atomic_json(output,report)
    print('AFFINE_INPUT_CASE',parent['modulus'],index,digits,result['status'],None if result['candidate']is None else metrics(result['candidate']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--build-family',action='store_true');p.add_argument('--source',type=Path);p.add_argument('--family',type=Path)
    p.add_argument('--index',type=int);p.add_argument('--digits',type=int);p.add_argument('--seconds',type=float,default=15)
    p.add_argument('--method',choices=('indicator','geometry_benders','geometry_sat'),default='indicator')
    p.add_argument('--geometry-bank',type=Path);p.add_argument('--cube-limit',type=int,default=512)
    a=p.parse_args()
    if a.build_family:build_family(a.output)
    else:run(a.source,a.family,a.output,a.index,a.digits,a.seconds,a.method,a.geometry_bank,a.cube_limit)
