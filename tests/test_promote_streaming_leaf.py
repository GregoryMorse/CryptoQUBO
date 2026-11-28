import pytest

from scripts.promote_streaming_leaf import verified_streaming_entry, certificate_records


def test_envelope_does_not_admit_partial_or_missing_certificates():
  partial = {'status':'unknown'}
  sat = {'status':'sat'}
  envelope = {'format':'cryptoqubo.chart-exchange-probe.v1','certificates':[partial,sat]}
  assert certificate_records(envelope) == [sat]
  with pytest.raises(ValueError,match='no SAT'):
    certificate_records(dict(envelope,certificates=[partial]))


def test_rechart_census_unwraps_but_does_not_bypass_independent_audit():
  row=dict(status='sat',auxiliary_bits=0,modulus=2,target=1,
           left_basis=[1],right_basis=[1],coefficients=[0,0,0,0],
           exact_full_new_cube_audited=True)
  records=certificate_records(dict(format='cryptoqubo.integer-radix-rechart-census.v1',
                                  retained_candidates=[row]))
  assert records==[row]
  with pytest.raises(ValueError,match='failed exhaustive'):
    verified_streaming_entry(records[0])
  with pytest.raises(ValueError,match='no SAT'):
    certificate_records(dict(format='cryptoqubo.integer-radix-rechart-census.v1',retained_candidates=[]))


def test_affine_offsets_and_fractional_coefficients_are_not_silently_removed():
  candidate = {'left_offset':1}
  with pytest.raises(ValueError,match='affine catalog'):
    verified_streaming_entry(candidate)
  candidate = {'status':'sat','modulus':2,'target':1,'left_basis':[1],
               'right_basis':[1],'coefficients':[1,1,-2.5,0]}
  with pytest.raises(ValueError,match='exact integers'):
    verified_streaming_entry(candidate)


def test_verified_streaming_promotion_reconstructs_correct_raw_witness():
  record = dict(status='sat', auxiliary_bits=0, modulus=2, target=1,
                left_basis=[1], right_basis=[1], coefficients=[-1, -1, 0, 2])
  key, entry, audit = verified_streaming_entry(record)
  assert key == (2, 1, False)
  assert tuple(entry[5]) == ((1, 1, 0),)
  assert audit['minimum_invalid_energy'] == 1


def test_streaming_promotion_rejects_false_zero_and_auxiliary_input():
  record = dict(status='sat', auxiliary_bits=0, modulus=2, target=1,
                left_basis=[1], right_basis=[1], coefficients=[0, 0, 0, 0])
  with pytest.raises(ValueError, match='failed exhaustive'):
    verified_streaming_entry(record)
  record['auxiliary_bits'] = 1
  with pytest.raises(ValueError, match='aux=0'):
    verified_streaming_entry(record)


def test_promotion_preserves_every_redundant_raw_zero():
  record = dict(status='sat', auxiliary_bits=0, modulus=2, target=1,
                left_basis=[1,1], right_basis=[1],
                coefficients=[-1,-1,-1,2,0,0,2])
  _, entry, audit = verified_streaming_entry(record)
  assert audit['covered_semantics'] == 1
  assert audit['zero_states'] == 2
  assert set(entry[5]) == {(1,1,0), (2,1,0)}


def test_square_promotion_checks_sparse_output_and_raw_word_order():
  # Modulo two, x^2=y is the copy relation (x-y)^2.
  record = dict(status='sat', auxiliary_bits=0, mode='square', modulus=2,
                target=-1, left_basis=[1], right_basis=[1],
                coefficients=[1,1,-2,0])
  key, entry, audit = verified_streaming_entry(record)
  assert key == (2,-1,True)
  assert set(entry[5]) == {(0,0,0), (1,0,1)}
  assert audit['covered_semantics'] == 2


def test_opt_in_lifted_audit_records_every_auxiliary_zero():
  from scripts.complete_partial_square_certificate import isolate_missing_words
  record = dict(status='sat', auxiliary_bits=2, mode='square', modulus=2,
                target=-1, left_basis=[1], right_basis=[1],
                coefficients=isolate_missing_words((0,0,0,1), 2, [(0,1),(3,1)]))
  key, entry, audit = verified_streaming_entry(record, allow_small_auxiliary=True)
  assert key == (2,-1,True)
  assert audit['covered_semantics'] == 2
  assert len(entry[7]) == 2
  assert audit['zero_states'] == 2
  record['coefficients'] = [0] * len(record['coefficients'])
  with pytest.raises(ValueError, match='failed exhaustive'):
    verified_streaming_entry(record, allow_small_auxiliary=True)


def test_third_state_requires_separate_opt_in_and_a_complete_integer_audit():
  record = dict(status='sat',auxiliary_bits=3,mode='square',modulus=2,target=-1,
                left_basis=[1],right_basis=[1],
                coefficients=[1,1,-2]+[0]*6+[1]*3+[0]*3+[0])
  with pytest.raises(ValueError,match='explicit small-auxiliary'):
    verified_streaming_entry(record,allow_small_auxiliary=True)
  _,entry,audit = verified_streaming_entry(record,allow_small_auxiliary=True,maximum_auxiliary_bits=3)
  assert len(entry[7]) == 3 and audit['covered_semantics'] == audit['zero_states'] == 2
