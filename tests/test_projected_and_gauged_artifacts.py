from pathlib import Path
import hashlib,json
from scripts.synthesize_projected_rank_carry_cells import replay_negative
from sat_qubo.dyadic_decoder_gauge import verify_common_half,balance_promoted_top_phase

D=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
def read(name):return json.loads((D/name).read_text())


def test_all43_collective_teacher_exclusions_are_exact_and_two_numeric_cases_stay_unresolved():
    path=D/'round792/collective_proposals.json';data=json.loads(path.read_text());digest=hashlib.sha256(path.read_bytes()).hexdigest()
    exact=0;numeric=0
    for p in (D/'round793').glob('case*.json'):
        r=json.loads(p.read_text())
        if r['status']=='exact_fixed_collective_teacher_infeasible':
            assert replay_negative(r,data,digest)['all_quadratic_moments_zero'];exact+=1
        else:
            assert r['status']=='positive_numeric_phase_I_NOT_exact'and not r.get('exact_infeasibility');numeric+=1
    assert (exact,numeric)==(43,2)


def test_symmetric_phase_accounts_for45_not46_but_does_not_assert_a_QUBO():
    proposals=read('round792/collective_proposals.json');audit=read('round800/balanced_interfaces.json')
    assert audit['arithmetic_interfaces_are_NOT_QUBOs']and audit['prospective_child_port_counts']==[45]
    assert len(audit['candidate_checks'])==45
    for v in proposals['variants']:
        result=balance_promoted_top_phase(proposals['parent_case'],v['phase'],4)
        assert result['child_disjoint_ports']==45 and result['increment']==6 and result['saved_phase_activation_COPY_ports']==1
    assert all(g['unit_pairs']==8192 and g['full_residue_DP_verified']for g in audit['phase_groups'])


def test_new_gauge_geometries_preserve_actual_required_orbits_and_do_not_disguise_affine_identities():
    for name,count,ports in (('round794/gauged4096.json',116,35),('round796/gauged8192.json',4,39)):
        r=read(name);assert r['all_matching_geometries_materialized']and len(r['cases'])==count
        for case in r['cases']:
            proof=verify_common_half(case['pre_gauge_record']['case'],case['case'],case['common_half_gauge_phase'])
            assert proof['saved_COPY_ports']==1 and case['target_counted_variables']==ports
            assert proof['not_an_affine_identity_of_individual_operands']
    for i in range(4):
        p=read(f'round798/proofcase{i}.json')
        assert p['status']=='complete_integer_leaf_independently_verified'
        assert p['decoder_replay']['individual_operand_affine_identity_after_gauge_NOT_claimed']
        assert p['disjoint_leaf']['existing_variables']==39 and p['metrics']['maxQ']>26
