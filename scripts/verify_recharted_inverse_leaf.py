"""Independent semantic proof of a newly recharted finite inverse leaf.

Validate exact decoder identities/witness mapping, recheck the source cube,
then check the changed integer QUBO on its full cube in both coordinate
orders. Actual COPY/offset export and all unit pairs/residues are recomputed.
Native retirement requires this fresh polynomial proof, not just a chart.
"""
from pathlib import Path
import argparse,hashlib,json,sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_port_root_master import load_case
from scripts.verify_collective_release_rechart import verify_record
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.audit_joint_collective_incumbent import prefix_coverage
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.publish_contextual_dyadic_lifts import legacy_entry
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates
from sat_qubo.shared_inverse_leaf import metrics
from sat_qubo.dyadic_decoder_gauge import verify_common_half
from sat_qubo.modular_qubo import _covered_residues


def run(reference,geometry,candidate,output,*,case_index=0):
    frozen=json.loads(reference.read_text())
    if frozen.get('format')=='cryptoqubo.audited-dyadic-root-source.v1':
        old=frozen['case'];oldq=tuple(frozen['core_coefficients']);m=old['modulus'];n=old['width']
        if (not 128<=m<=8192 or m&(m-1) or not 1<=n<=25 or len(oldq)!=n*(n+1)//2+1
                or any(type(v) is not int for v in oldq)):raise ValueError('bounded explicit dyadic integer source required')
    else:old,oldq=load_case(reference)
    data=json.loads(geometry.read_text());saved=json.loads(candidate.read_text());record=data['cases'][case_index]
    if data['source_case']!=old or saved['source_sha256']!=hashlib.sha256(geometry.read_bytes()).hexdigest():raise ValueError('source/chart/candidate binding differs')
    if saved.get('format')=='cryptoqubo.joint-root-port-audit.v1':
        from scripts.compile_joint_port_root_candidates import gauge_case,gauged_derivation
        if (saved['status']!='complete_integer_joint_root_leaf_REQUIRES_independent_replay'
                or saved['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
                or saved['source_index']!=case_index):raise ValueError('matching constructive integer pullback required')
        mask=saved['gauge_mask']
        if len(mask)!=old['width'] or any(type(v) is not int or v not in (0,1) for v in mask):raise ValueError('exact Boolean coordinate gauge required')
        expected=dict(record,case=gauge_case(record['case'],mask),derivations=[gauged_derivation(record,mask)])
        if json.loads(json.dumps(expected))!=saved['record']:raise ValueError('constructive gauge/derivation binding differs')
        record=saved['record'];q=tuple(saved['core_coefficients'])
    else:
        if saved['status']!='verified_finite_reduced_phase_I_QUBO' or saved['case']!=record['case']:raise ValueError('exact positive phase-I candidate required')
        q=tuple(saved['best_core_coefficients'])
    case=record['case']
    if data.get('format')=='cryptoqubo.common-half-root-basis-census.v1':
        raw=record['pre_gauge_record'];affine=verify_record(old,raw['derivations'][0]['forms'],raw)
        gauge=verify_common_half(raw['case'],case,record['common_half_gauge_phase']);m=case['modulus']
        if raw['target_counted_variables']-gauge['saved_COPY_ports']!=record['target_counted_variables']:
            raise ValueError('gauged actual COPY port accounting differs')
        for side in ('left','right'):
            high=(m//8,m//4,m//2)
            if side=='left':high=tuple(-v%m for v in high)
            if _covered_residues(m,(case[side+'_offset'],*case[side+'_weights'],*high))!=frozenset(range(m)):
                raise ValueError('independent gauged residue DP failed')
        checked=dict(raw_pre_gauge_affine_identity_replay=affine,product_half_gauge=gauge,
            target_counted_variables=record['target_counted_variables'],both_full_residue_interfaces_DP_verified=True,
            individual_operand_affine_identity_after_gauge_NOT_claimed=True)
    else:checked=verify_record(old,record['derivations'][0]['forms'],record)
    bad,source_audit=HalfCubeOracle(old).scan(oldq,exact=True)
    if bad or source_audit['status']!='verified':raise ValueError('source full cube failed')
    n=case['width']
    if any(type(v) is not int for v in q):raise ValueError('integer coefficients required')
    bad,audit=HalfCubeOracle(case).scan(q,exact=True)
    if bad or audit['status']!='verified' or not set(case['selected'])<=set(audit['all_zero_words']):raise ValueError('new full cube or retained witness set failed')
    order=tuple(reversed(range(n)));reverse=dict(case,left_weights=tuple(reversed(case['left_weights'])),right_weights=tuple(reversed(case['right_weights'])))
    bad,reverse_audit=HalfCubeOracle(reverse).scan(permute_qubo_coordinates(q,order),exact=True)
    flip=lambda w:sum((w>>i&1)<<(n-1-i) for i in range(n))
    if bad or reverse_audit['status']!='verified' or set(map(flip,audit['all_zero_words']))!=set(reverse_audit['all_zero_words']):raise ValueError('second-order integer cube replay differs')
    coverage=prefix_coverage(case,audit['all_zero_words'])
    if coverage['missing'] or coverage['covered']!=case['modulus']//16:raise ValueError('not every inverse prefix is represented')
    leaf,physical=export_audited_core(case,q,audit)
    if (physical['existing_variables']!=record['target_counted_variables'] or physical['auxiliary_bits'] or
            physical['verification']['covered_semantics']!=case['modulus']//2 or tuple(physical['coefficients'])!=tuple(saved['disjoint_leaf']['coefficients'])):
        raise ValueError('actual counted interface or polynomial differs')
    L,R=physical['left_basis'],physical['right_basis'];N=physical['existing_variables']
    quality=metrics(dict(variables=N,coefficients=physical['coefficients'],left_weights=(*L,*([0]*len(R))),right_weights=(*([0]*len(L)),*R)))
    result=dict(format='cryptoqubo.independent-port-only-leaf.v1',status='complete_integer_leaf_independently_verified',
        source_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        geometry_sha256=hashlib.sha256(geometry.read_bytes()).hexdigest(),source_face_sha256=data['source_face_sha256'],
        decoder_replay=checked,source_integer_audit=source_audit,native_audit=audit,reversed_audit=reverse_audit,
        core_coefficients=q,case=case,shared_leaf=leaf,disjoint_leaf=physical,legacy_entry=legacy_entry(physical),metrics=quality,
        all4096unit_pairs_and_full_residue_interfaces_verified=case['modulus']==8192,
        all_unit_pairs_and_full_residue_interfaces_verified=True,unit_pairs_covered=case['modulus']//2,
        all_COPY_and_offset_ports_counted=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,global_minimality_proved=False)
    atomic_json(output,result);print(dict(status=result['status'],variables=N,**quality),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','geometry','candidate','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--case-index',type=int,default=0);a=p.parse_args();run(a.reference,a.geometry,a.candidate,a.output,case_index=a.case_index)
