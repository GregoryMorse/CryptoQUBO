from copy import deepcopy
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.polish_projected_six_star_core import export_audited_core,checkpoint_integer_audit


def test_semantic_half_cube_proof_exports_all_units_and_counts_every_copy_port():
    base=audited_active_core(compile_shared_inverse_leaf(256))
    bad,audit=HalfCubeOracle(base).scan(base['seed'],exact=True)
    assert not bad
    shared,physical=export_audited_core(base,base['seed'],audit)
    assert physical['existing_variables']==18
    assert physical['verification']['covered_semantics']==128
    assert physical['verification']['independent_semantic_core_audit']['assignments']==1<<base['width']
    assert len(physical['verification']['all_zero_words'])==128
    bad=deepcopy(audit);bad['assignments']-=1
    with pytest.raises(ValueError,match='complete exact'):export_audited_core(base,base['seed'],bad)


def test_integer_incumbent_is_saved_before_audit_timeout_and_global_deadline_is_used():
    report={'pending_integer_points':[]};events=[];candidate=(1,2,3)
    def save():events.append(report['pending_integer_points'][-1]['status'])
    class FakeOracle:
        def scan(self,values,*,exact,deadline):
            assert values==candidate and exact and deadline==12345
            assert events==['pending_exact_cube_audit']
            assert report['pending_integer_points'][0]['coefficients']==candidate
            return None,{'status':'verification_timeout','assignments':128}
    bad,audit=checkpoint_integer_audit(FakeOracle(),candidate,report,'feasible16',0,save,12345)
    assert bad is None and audit['status']=='verification_timeout'
    assert events==['pending_exact_cube_audit','verification_timeout']
    assert report['pending_integer_points'][0]['coefficients']==candidate
