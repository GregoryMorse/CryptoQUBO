from scripts.audit_transversal_gain import reverse_integer_audit
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import separate,side_residues
import pytest


@pytest.mark.parametrize('modulus',[3,5,7])
def test_independent_reverse_word_and_monomial_audit_matches_full_standard_cube(modulus):
    entry=load_modular_cache()[modulus,1,False]
    record=dict(modulus=modulus,target=1,left_basis=entry[2],right_basis=entry[3],coefficients=entry[6],auxiliary_bits=0)
    independent=reverse_integer_audit(record)
    bad,standard=separate(entry[6],side_residues(entry[2],modulus),side_residues(entry[3],modulus),modulus,1,exact=True)
    assert not bad and independent['covered_semantics']==modulus-1
    assert independent['all_zero_words']==sorted(standard['all_zero_words'])
    wrong=dict(record,coefficients=tuple(-v for v in entry[6]))
    with pytest.raises(ValueError):reverse_integer_audit(wrong)


@pytest.mark.parametrize('envelope',['lattice','paired-pivot','coefficient-box'])
def test_lattice_envelope_is_independently_reverified_and_offsets_are_not_discarded(tmp_path,envelope):
    import json
    from scripts.audit_transversal_gain import replay
    from sat_qubo.modular_cache import save_modular_cache
    e=load_modular_cache()[5,1,False];old=list(e);old[6]=tuple(2*v for v in e[6])
    cache=tmp_path/'baseline.json';save_modular_cache(cache,{(5,1,False):tuple(old)})
    certificate=dict(status='sat',mode='product',modulus=5,target=1,left_basis=e[2],right_basis=e[3],
        coefficients=e[6],auxiliary_bits=0)
    if envelope=='lattice':payload=dict(format='cryptoqubo.chart-exchange-probe.v1',status='sat',certificates=[certificate])
    else:payload=dict(certificate,format='cryptoqubo.modular-transversal-pivots.v1' if envelope=='paired-pivot' else 'cryptoqubo.transversal-expanded-integer-box.v1',
        status='verified_improvement',variables=e[0]+e[1])
    source=tmp_path/'lattice.json';source.write_text(json.dumps(payload))
    proof=replay(source,cache)
    assert proof['after_score'][2]<proof['before_score'][2]
    assert proof['reversed_integer_audit']['covered_semantics']==4
    source.write_text(json.dumps(dict(payload,left_offset=1)))
    with pytest.raises(ValueError,match='offset'):replay(source,cache)
