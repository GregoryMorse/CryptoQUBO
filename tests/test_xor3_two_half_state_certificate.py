import itertools
import json
from pathlib import Path
import numpy as np
import pytest
from scripts.certify_xor3_two_half_states import canonical_choices,xor_slice,verify_farkas,scalar_feature
from scripts.search_functional_two_state_parity import finite_case
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.modular_qubo import qubo_energy


def test_output_complement_and_swap_gauges_cover_every_transversal():
    canonical=set(canonical_choices());labels=[word.bit_count()%2 for word in range(8)]
    for selection in itertools.product((0,1),repeat=8):
        normalized=tuple(bit^selection[0] for bit in selection)
        if normalized[1]:normalized=tuple(bit^label for bit,label in zip(normalized,labels))
        assert normalized in canonical
    assert len(canonical)==64


def test_true_parent_xor_slice_is_quadratically_restrictable_not_a_sidon_proxy():
    proof=xor_slice();aliases=(*proof['parent_aliases'],*proof['output_aliases'])
    case=finite_case()
    words=[]
    for bits in itertools.product((0,1),repeat=5):
        old=tuple(base+(0 if index is None else sign*bits[index]) for index,base,sign in aliases)
        words.append((bits,old))
    for column in range(191):
        q=[0]*191;q[column]=1;restricted=restrict_coefficients(q,aliases,5)
        for bits,old in words:assert qubo_energy(q,old)==qubo_energy(restricted,bits)
    assert proof['labels']==[word.bit_count()%2 for word in range(8)]


def test_ordinary_binary_counter_is_a_positive_control_with_a_zero_modular_weight():
    # This ordinary one-output + auxiliary encoding is NOT the equal-weight
    # two-output radix target. It must remain feasible, distinguishing scopes.
    weights=(1,1,1,-1,-2)
    for bits in itertools.product((0,1),repeat=5):
        energy=sum(w*b for w,b in zip(weights,bits))**2
        if energy==0:assert bits[3]==(sum(bits[:3])%2)
        if bits[3]!=(sum(bits[:3])%2):assert energy>=1
    for raw in itertools.product((0,1),repeat=3):
        total=sum(raw);bits=(*raw,total%2,total//2)
        assert sum(w*b for w,b in zip(weights,bits))==0


def test_independent_saved_primitive_verdict_and_tamper_rejection():
    path=Path('research_results/compact_campaign_20261001/round226/xor3_half_code.json')
    if not path.exists():pytest.skip('primitive certificate must first be generated on the licensed server')
    data=json.loads(path.read_text())
    assert data['status'] in ('exact_unsat','verified_sat')
    for chart in data['charts']:
        if chart['status']!='exact_unsat':continue
        assert verify_farkas(chart['selection'],chart['farkas'])
        bad=dict(chart['farkas']);bad['inequality_weights']=[0]*32
        assert not verify_farkas(chart['selection'],bad)
    if data['status']=='exact_unsat':
        assert {tuple(chart['selection']) for chart in data['charts']}==set(canonical_choices())
    else:
        certificate=next(chart['certificate'] for chart in data['charts'] if chart['status']=='sat')
        q=certificate['coefficients']
        for word in range(8):
            energies=[]
            for code in range(4):
                bits=tuple((word>>i)&1 for i in range(3))+((code&1),(code>>1)&1)
                energy=sum(v*f for v,f in zip(q,scalar_feature(bits)))
                assert energy>=0
                if word.bit_count()%2!=code.bit_count()%2:assert energy>=1
                else:energies.append(energy)
            assert min(energies)==0
