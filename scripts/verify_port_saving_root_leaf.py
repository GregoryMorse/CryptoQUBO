"""Independent two-order cube and actual-interface replay of a port-only leaf.

Keep the native state; count both operands' radix ports, COPY and offsets.
No catalog writes. A polished candidate may replace coefficients only, never
decoder geometry. All source hashes and full inverse-prefix coverage replay.
"""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.verify_collective_release_rechart import verify_record
from scripts.compile_port_saving_root_recharts import compile_record
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.audit_joint_collective_incumbent import prefix_coverage
from scripts.publish_contextual_dyadic_lifts import legacy_entry
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates,unimodular_pair_pullback_parts
from sat_qubo.shared_inverse_leaf import metrics


def run(source,reference,face_proof,output,*,polished=None):
    data=json.loads(source.read_text());frozen=json.loads(reference.read_text());face=json.loads(face_proof.read_text())
    source_hash=hashlib.sha256(reference.read_bytes()).hexdigest();face_hash=hashlib.sha256(face_proof.read_bytes()).hexdigest()
    joint=data['format']=='cryptoqubo.joint-root-port-audit.v1'
    if (data['format'] not in ('cryptoqubo.root-cell-COPY-port-saving.v1','cryptoqubo.joint-root-port-audit.v1') or data['reference_sha256']!=source_hash
            or data['source_face_sha256']!=face_hash or face['source_sha256']!=source_hash):
        raise ValueError('different frozen decoder or source certificate')
    if joint:
        if data['status']!='complete_integer_joint_root_leaf_REQUIRES_independent_replay' or polished is not None:
            raise ValueError('complete explicit joint-root integer candidate required')
        record=data['record']
    else:
        if data['status']!='finite_solver_free_port_savings_verified' or len(data['cases'])!=1:
            raise ValueError('current fully constructed single port-saving candidate required')
        record=data['cases'][0]
    base=dict(face['core_decoder'],selected=face['zero_face']['selected_zero_words'])
    case=record['case'];n=case['width'];d=record['derivations'][0]
    decoder=verify_record(base,d['forms'],record)
    if n!=base['width'] or d['retired_axes']:raise ValueError('port-only invertible chart required')
    if joint:
        bare,domains,algebra=unimodular_pair_pullback_parts(tuple(frozen['core_coefficients']),d['pivots'],d['forms'])
        weight=data['chosen_domain_weight']
        if type(weight) is not int or weight<1:raise ValueError('exact positive domain weight required')
        constructed=permute_qubo_coordinates(tuple(a+weight*(b+c) for a,b,c in zip(bare,*domains)),d['kept_old_axes'])
        if constructed!=tuple(data['core_coefficients']):raise ValueError('joint substitution/domain polynomial differs')
        algebra['chosen_common_domain_weight']=weight
    else:
        constructed,algebra=compile_record(base,tuple(frozen['core_coefficients']),record)
        if constructed!=tuple(record['core_coefficients']):raise ValueError('algebraic integer transfer differs')
    bad,old_audit=HalfCubeOracle(base).scan(tuple(frozen['core_coefficients']),exact=True)
    if bad or old_audit['status']!='verified' or set(old_audit['all_zero_words'])!=set(base['selected']):
        raise ValueError('independent source cube failed')
    candidate=data if joint else record;q=constructed
    if polished is not None:
        candidate=json.loads(polished.read_text())
        if (candidate['status'] not in ('verified_finite_reduced_phase_I_QUBO','verified_finite_port_domain_polish') or candidate['case']!=case
                or candidate['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()):
            raise ValueError('different or uncertified polished candidate')
        q=tuple(candidate['best_core_coefficients'])
    if any(type(v) is not int for v in q):raise ValueError('exact integer coefficients required')
    bad,audit=HalfCubeOracle(case).scan(q,exact=True)
    if bad or audit['status']!='verified':raise ValueError('full new native integer cube failed')
    if not set(case['selected'])<=set(audit['all_zero_words']):raise ValueError('source teacher lost')
    order=tuple(reversed(range(n)))
    reverse=dict(case,left_weights=tuple(reversed(case['left_weights'])),right_weights=tuple(reversed(case['right_weights'])))
    bad,reverse_audit=HalfCubeOracle(reverse).scan(permute_qubo_coordinates(q,order),exact=True)
    if bad or reverse_audit['status']!='verified':raise ValueError('second integer coordinate order failed')
    flip=lambda w:sum((w>>i&1)<<(n-1-i) for i in range(n))
    if set(map(flip,audit['all_zero_words']))!=set(reverse_audit['all_zero_words']):raise ValueError('two zero sets differ')
    coverage=prefix_coverage(case,audit['all_zero_words'])
    if coverage['missing'] or coverage['covered']!=512:raise ValueError('inverse-prefix coverage failed')
    leaf,physical=export_audited_core(case,q,audit)
    if (physical['existing_variables']!=record['target_counted_variables'] or physical['auxiliary_bits']
            or physical['verification']['covered_semantics']!=4096):raise ValueError('actual complete counted interface failed')
    if physical['coefficients']!=candidate['disjoint_leaf']['coefficients']:
        # JSON sequences are lists while a fresh compiler emits tuples.
        if tuple(physical['coefficients'])!=tuple(candidate['disjoint_leaf']['coefficients']):
            raise ValueError('counted polynomial reconstruction differs')
    L=physical['left_basis'];R=physical['right_basis'];N=physical['existing_variables']
    quality=metrics(dict(variables=N,coefficients=physical['coefficients'],
        left_weights=(*L,*([0]*len(R))),right_weights=(*([0]*len(L)),*R)))
    report=dict(format='cryptoqubo.independent-port-only-leaf.v1',status='complete_integer_leaf_independently_verified',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),reference_sha256=source_hash,source_face_sha256=face_hash,
        decoder_replay=decoder,algebraic_transfer=algebra,source_integer_audit=old_audit,
        native_audit=audit,reversed_audit=reverse_audit,core_coefficients=q,case=case,
        shared_leaf=leaf,disjoint_leaf=physical,legacy_entry=legacy_entry(physical),metrics=quality,
        all4096unit_pairs_and_full_residue_interfaces_verified=True,all_COPY_and_offset_ports_counted=True,
        polished_source_sha256=None if polished is None else hashlib.sha256(polished.read_bytes()).hexdigest(),
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,global_minimality_proved=False)
    atomic_json(output,report);print(dict(status=report['status'],**quality),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','reference','face-proof','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--polished',type=Path);a=p.parse_args();run(a.source,a.reference,a.face_proof,a.output,polished=a.polished)
