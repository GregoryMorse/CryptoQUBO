"""Independent two-split full-core and counted-interface proof;NO cache writes.

Allows research-only large coefficients without calling them catalog gains.
Decoder geometry is fixed by the archived source and its hash-matched proof.
Every coefficient,all source zeros,all4096units,COPY and four offset faces
are reconstructed; producer verification flags are not admission evidence.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import restrict_coefficients,metrics
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.publish_contextual_dyadic_lifts import legacy_entry
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_joint_collective_incumbent import prefix_coverage
from scripts.verify_scalar_zero_face_exclusion import integer_energy


def run(source,reference,face_proof,output):
    data=json.loads(source.read_text());frozen=json.loads(reference.read_text());face=json.loads(face_proof.read_text())
    if (data['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest()
            or face['source_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()):raise ValueError('different frozen decoder source')
    if data['status'] not in ('exact_research_feasible_chart_NOT_catalog_quality','verified_finite_cell_rewrite_QUBO','verified_finite_all_alias_descent_QUBO'):
        raise ValueError('an explicit complete integer candidate is required')
    given=data['shared_leaf'];old=frozen['shared_leaf'];q=tuple(data['best_core_coefficients']);case=dict(face['core_decoder']);n=case['width']
    if n!=25 or len(q)!=326 or any(type(v) is not int for v in q):raise ValueError('finite exact25state core required')
    for key in ('modulus','target','variables','auxiliary_bits','left_offset','right_offset','left_weights','right_weights'):
        if json.loads(json.dumps(given[key]))!=json.loads(json.dumps(old[key])):raise ValueError('changed decoder geometry or hidden auxiliary')
    if tuple(given['coefficients'])!=restrict_coefficients(q,tuple((i,0,1) for i in range(n)),28):raise ValueError('shared polynomial differs from exact core')
    bad,audit=HalfCubeOracle(case).scan(q,exact=True)
    if bad or audit['status']!='verified':raise ValueError('complete exact native cube failed')
    permuted=dict(case,left_weights=tuple(reversed(case['left_weights'])),right_weights=tuple(reversed(case['right_weights'])))
    reverse_q=restrict_coefficients(q,tuple((n-1-i,0,1) for i in range(n)),n)
    bad,reverse_audit=HalfCubeOracle(permuted).scan(reverse_q,exact=True)
    if bad or reverse_audit['status']!='verified':raise ValueError('complete exact reversed cube failed')
    reverse_word=lambda w:sum((w>>i&1)<<(n-1-i) for i in range(n))
    if set(map(reverse_word,audit['all_zero_words']))!=set(reverse_audit['all_zero_words']):raise ValueError('two exact cube zero sets disagree')
    coverage=prefix_coverage(case,audit['all_zero_words'])
    if coverage['missing'] or coverage['covered']!=512:raise ValueError('actual zero set omits inverse prefixes')
    if any(integer_energy(q,w,n) for w in data['selected_zero_words']):raise ValueError('reported target zero was lost')
    case['selected']=tuple(coverage['selected']);leaf,physical=export_audited_core(case,q,audit)
    if tuple(physical['coefficients'])!=tuple(data['disjoint_leaf']['coefficients']):raise ValueError('reconstructed counted polynomial differs')
    if physical['existing_variables']!=42 or physical['auxiliary_bits'] or physical['verification']['covered_semantics']!=4096:
        raise ValueError('counted42port/zeroaux/fullunit proof failed')
    L=physical['left_basis'];R=physical['right_basis'];quality=metrics(dict(variables=42,coefficients=physical['coefficients'],
        left_weights=(*L,*([0]*len(R))),right_weights=(*([0]*len(L)),*R)))
    report=dict(format='cryptoqubo.independent-collective-frontier-leaf.v1',status='complete_integer_leaf_verified_NOT_automatically_promoted',
        source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        source_face_sha256=data['source_face_sha256'],core_coefficients=q,native_audit=audit,reversed_audit=reverse_audit,
        actual_prefix_coverage=512,all4096unit_pairs_and_full_interfaces_verified=True,
        COPY_and_four_offset_faces_coefficientwise_verified=True,shared_leaf=leaf,disjoint_leaf=physical,
        legacy_entry=legacy_entry(physical),metrics=quality,public_catalog_mutated=False,
        uniform_linear_compiler_and_global_minimum_NOT_claimed=True)
    atomic_json(output,report);print(dict(status=report['status'],**quality),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','reference','face-proof','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.reference,a.face_proof,a.output)
