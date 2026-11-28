"""Independent full-cube and COPY replay of new core coefficients.

Recheck both the reference and changed integer polynomial, including a
second coordinate order. Restore the complete high orbit, reconstruct actual
COPY/offset ports and verify both full residue interfaces. No solver, trusted
candidate audit flags, catalog writes, or uniform-width claim.
"""
from pathlib import Path
import argparse,hashlib,json,sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.search_port_root_master import load_case
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.audit_joint_collective_incumbent import prefix_coverage
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.publish_contextual_dyadic_lifts import legacy_entry
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates
from sat_qubo.shared_inverse_leaf import metrics


def candidate_coefficients(candidate,case,reference_hash):
    if (candidate['status']!='verified_integer_counted_coefficient_improvement_REQUIRES_independent_replay'
            or candidate['case']!=case or candidate['reference_sha256']!=reference_hash):
        raise ValueError('matching integer coefficient candidate required')
    q=tuple(candidate['best_core_coefficients'])
    if len(q)!=case['width']*(case['width']+1)//2+1 or any(type(v) is not int for v in q):
        raise ValueError('exact aligned integer coefficients required')
    if sum(map(abs,q))>=1<<55:raise ValueError('exact finite audit height guard exceeded')
    return q


def run(reference,candidate,output,*,coefficient_bound=None):
    frozen=json.loads(reference.read_text());saved=json.loads(candidate.read_text());case,old=load_case(reference)
    reference_hash=hashlib.sha256(reference.read_bytes()).hexdigest();q=candidate_coefficients(saved,case,reference_hash)
    oracle=HalfCubeOracle(case);bad,source_audit=oracle.scan(old,exact=True)
    if bad or source_audit['status']!='verified':raise ValueError('reference native cube failed')
    bad,audit=oracle.scan(q,exact=True)
    if bad or audit['status']!='verified' or not set(case['selected'])<=set(audit['all_zero_words']):
        raise ValueError('new full integer native cube or required witnesses failed')
    n=case['width'];order=tuple(reversed(range(n)))
    reversed_case=dict(case,left_weights=tuple(reversed(case['left_weights'])),right_weights=tuple(reversed(case['right_weights'])))
    bad,reverse=HalfCubeOracle(reversed_case).scan(permute_qubo_coordinates(q,order),exact=True)
    reverse_word=lambda w:sum((w>>i&1)<<(n-1-i) for i in range(n))
    if bad or reverse['status']!='verified' or set(map(reverse_word,audit['all_zero_words']))!=set(reverse['all_zero_words']):
        raise ValueError('independent reversed-coordinate native audit differs')
    coverage=prefix_coverage(case,audit['all_zero_words'])
    if coverage['missing'] or coverage['covered']!=512:raise ValueError('all inverse prefixes must have a zero')
    leaf,physical=export_audited_core(case,q,audit)
    expected=8+sum(bool(v) for v in case['left_weights'])+sum(bool(v) for v in case['right_weights'])
    if (physical['existing_variables']!=expected or frozen['disjoint_leaf']['existing_variables']!=expected or
            physical['auxiliary_bits'] or physical['verification']['covered_semantics']!=4096
            or tuple(physical['coefficients'])!=tuple(saved['disjoint_leaf']['coefficients'])):
        raise ValueError('complete actual counted polynomial or unit coverage differs')
    L=physical['left_basis'];R=physical['right_basis'];N=physical['existing_variables']
    quality=metrics(dict(variables=N,coefficients=physical['coefficients'],
        left_weights=(*L,*([0]*len(R))),right_weights=(*([0]*len(L)),*R)))
    result=dict(format='cryptoqubo.independent-port-only-leaf.v1',status='complete_integer_leaf_independently_verified',
        source_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),reference_sha256=reference_hash,
        source_face_sha256=frozen['source_face_sha256'],decoder_replay=dict(geometry_unchanged=True,prefix_coverage=coverage),
        algebraic_transfer=dict(coefficient_polish_only=True,source_decoder_unchanged=True,
            proof='Fresh full native integer cubes and exact high-orbit/COPY/offset composition,not the old root-domain penalty decomposition'),
        source_integer_audit=source_audit,native_audit=audit,reversed_audit=reverse,core_coefficients=q,case=case,
        shared_leaf=leaf,disjoint_leaf=physical,legacy_entry=legacy_entry(physical),metrics=quality,
        all4096unit_pairs_and_full_residue_interfaces_verified=True,all_COPY_and_offset_ports_counted=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,global_minimality_proved=False)
    if coefficient_bound is not None:
        from scripts.certify_counted_core_coefficient_bound import replay
        from scripts.polish_promoted_carry_core import load_source
        bound=json.loads(coefficient_bound.read_text());lower=replay(bound)
        bound_case,_=load_source(json.loads(Path(bound['source_report']).read_text()));bound_case.pop('seed',None)
        if bound_case!=case or lower['integer_maxQ_lower_bound']!=quality['maxQ']:
            raise ValueError('exact lower bound does not match this chart and achieved coefficient norm')
        result['fixed_chart_COPY_maxQ_optimality']=dict(
            lower_bound=lower['integer_maxQ_lower_bound'],upper_bound=quality['maxQ'],
            exact_dual_replay=lower,bound_sha256=hashlib.sha256(coefficient_bound.read_bytes()).hexdigest(),
            scope='This required native zero chart and canonical COPY/offset coefficient distribution only;not other transversals,full-port interactions,radices,variable counts,NNZ or L1')
    atomic_json(output,result);print(dict(status=result['status'],**quality),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','candidate','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--coefficient-bound',type=Path)
    a=p.parse_args();run(a.reference,a.candidate,a.output,coefficient_bound=a.coefficient_bound)
