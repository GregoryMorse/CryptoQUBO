import numpy as np
import pytest

from scripts.probe_partial_square_chart_completion import (
    blocking_covered_fibers, covered_witness_alternatives, missing_chart_domains, real_partial_table,
)


def test_covered_alternatives_do_not_preserve_only_old_zeros():
    energy = np.asarray([0,0,0,0,3,2,1,4])
    choices = covered_witness_alternatives(np.arange(8),0,energy,4)
    assert choices == (1,2,6,5)
    assert 0 not in choices


def test_alternatives_fill_budget_when_only_one_class_present():
    assert covered_witness_alternatives([0,1,2,3],0,np.zeros(4),3) == (1,2,3)
    assert covered_witness_alternatives([0,1,2],0,np.asarray([0,5,1]),3) == (2,1)
    with pytest.raises(ValueError):
        covered_witness_alternatives([0],0,np.zeros(1),0)


def test_farkas_blockers_exclude_missing_and_changed_fibers():
    assert blocking_covered_fibers([1,20,-3,0,float('nan'),4],{1,5},2) == (2,0)
    assert blocking_covered_fibers([],set()) == ()


def test_real_zero_tolerance_is_explicit_not_an_integer_certificate():
    assert missing_chart_domains([np.asarray([0]),np.asarray([1])],
        np.asarray([1e-10,2.0]),zero_tolerance=1e-7)[1] == (1,)
    point = dict(auxiliary_bits=1,continuous_coefficients=[1.25,1.25,-2.5,0,0,0,1],
        selected_words=[0,3])
    _bits,_matrix,_margins,_groups,base,energy = real_partial_table(2,[1],[1],point)
    assert base is None and min(energy) == 1


def test_real_partial_seed_still_checks_all_invalid_words():
    point = dict(auxiliary_bits=1,continuous_coefficients=[-1,-1,2,0,0,0,0],selected_words=[0,3])
    with pytest.raises(ValueError,match='complete-cube'):
        real_partial_table(2,[1],[1],point)
def test_domain_census_distinguishes_root_sample_from_complete_missing_space():
    from scripts.probe_partial_square_chart_completion import missing_domain_sampling_summary
    summary = missing_domain_sampling_summary([range(108)],(0,),[tuple(range(108))],64)
    assert summary['full_missing_representative_count'] == 108
    assert summary['sampled_root_chart_count'] == 64
    assert summary['missing_domains_exhaustive'] and not summary['root_chart_sampling_complete']
    summary = missing_domain_sampling_summary([range(108)],(0,),[tuple(range(8))],128)
    assert summary['candidate_chart_count'] == 8
    assert not summary['missing_domains_exhaustive'] and summary['root_chart_sampling_complete']

