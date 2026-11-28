import pytest

from scripts.probe_streaming_integer_recovery import recovery_source,normalize_recovery_source


def control_source():
    return dict(status='sat',mode='product',modulus=2,target=1,left_basis=[1],right_basis=[1],
        auxiliary_bits=0,coefficients=[-1,-1,0,2],selected_words=[3],
        attempts=[dict(integer=False,continuous_coefficients=[-0.5,-0.5,-0.5,1.5])])


def test_streamed_source_revalidates_integer_incumbent_and_continuous_chart():
    width,left,right,selected,rows,values,audit = recovery_source(control_source())
    assert width == 2 and selected == (3,) and rows.shape == (1,4)
    assert audit['covered_semantics'] == 1


def test_streamed_recovery_rejects_missing_semantics_and_invalid_continuous_point():
    source = control_source()
    source['selected_words'] = [0]
    with pytest.raises(ValueError,match='semantic group'):
        recovery_source(source)
    source = control_source()
    source['attempts'][0]['continuous_coefficients'] = [0,0,0,0]
    with pytest.raises(ValueError,match='revalidation'):
        recovery_source(source)


def test_new_complement_chart_report_keeps_the_actual_transversal_cuts_and_offsets():
    old=control_source();lp=old['attempts'][0]['continuous_coefficients']
    data={k:old[k] for k in ('modulus','target','left_basis','right_basis','coefficients','auxiliary_bits')}
    data.update(format='cryptoqubo.regularized-fixed-modular-polish.v1',selected_zero_words=[3],
        valid_constraint_words=[0,1],records=[dict(numeric_coefficients=lp,numeric_audit={'status':'verified'})])
    converted=normalize_recovery_source(data)
    assert converted['selected_words']==[3] and converted['valid_constraint_words']==[0,1]
    assert recovery_source(converted)[3]==(3,)
    with pytest.raises(ValueError,match='offset'):
        recovery_source(dict(data,left_offset=1))


def test_source_incumbent_must_be_zero_at_the_selected_alias_not_just_some_alias():
    from sat_qubo.modular_cache import load_modular_cache
    from scripts.polish_streaming_fixed_leaf import features,side_residues,thresholds
    import numpy as np
    for m in (3,5,7):
        e=load_modular_cache()[m,1,False];n=e[0]+e[1];words=np.arange(1<<n)
        L,R=side_residues(e[2],m),side_residues(e[3],m)
        energy=features(words,n)[1].astype(np.int64)@np.asarray(e[6])
        valid=thresholds(words,L,R,e[0],m,1)==0
        alternatives=words[valid&(energy!=0)]
        if not len(alternatives):continue
        selected={a:min(int(w) for w in words[valid&(energy==0)] if int(L[int(w)&((1<<e[0])-1)])==a) for a in range(1,m)}
        wrong=int(alternatives[0]);selected[int(L[wrong&((1<<e[0])-1)])]=wrong
        source=dict(status='sat',mode='product',modulus=m,target=1,left_basis=e[2],right_basis=e[3],
            auxiliary_bits=0,coefficients=e[6],selected_words=list(selected.values()),
            attempts=[dict(integer=False,continuous_coefficients=e[6])])
        with pytest.raises(ValueError,match='lost a selected'):
            recovery_source(source)
        return
    raise AssertionError('small frozen controls unexpectedly contain no nonzero valid alias')


def test_reference_only_source_revalidates_the_alternate_LP_without_forcing_old_aliases():
    # Both energies encode the same sole inverse pair modulo2, but choose
    # different aliases of the repeated left unit digit.
    source=dict(status='sat',mode='product',modulus=2,target=1,left_basis=[1,1],right_basis=[1],
        auxiliary_bits=0,coefficients=[-2,-1,-1,2,0,0,3],selected_words=[6],
        attempts=[dict(integer=False,continuous_coefficients=[-1,-2,-1,2,0,0,3])])
    with pytest.raises(ValueError,match='lost a selected'):recovery_source(source)
    result=recovery_source(source,require_incumbent_zeros=False)
    assert result[3]==(6,) and result[-1]['covered_semantics']==1
    source['attempts'][0]['continuous_coefficients']=[0]*7
    with pytest.raises(ValueError,match='revalidation'):recovery_source(source,require_incumbent_zeros=False)
