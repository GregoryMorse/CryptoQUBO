from copy import deepcopy
import json
from pathlib import Path
import pytest

from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.audit_promoted_orbit_carry_chain import audit_step

ROOT=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round465'


@pytest.mark.parametrize('modulus,count',((2048,32),(4096,37)))
def test_actual_finite_lifts_have_complete_compositional_proofs(modulus,count):
    saved=json.loads((ROOT/f'vector{modulus}.json').read_text())
    parent=audited_active_core(saved['source'])
    audit=audit_step(parent,saved['tiles'],saved['compiled_core'])
    assert audit['disjoint_variables']==count and audit['unit_pairs']==modulus//2
    assert audit['shared_leaf']['verification']['complete_zero_set_characterized']
    assert not audit['uniform_linear_compiler_proved']


@pytest.mark.parametrize('mutation',('coefficient','phase','zero','truth_column','local_cell','decoder'))
def test_step_audit_does_not_trust_compiler_metadata(mutation):
    saved=json.loads((ROOT/'vector4096.json').read_text());parent=audited_active_core(saved['source'])
    cells=deepcopy(saved['tiles']);child=deepcopy(saved['compiled_core'])
    if mutation=='coefficient':child['seed'][0]+=1
    elif mutation=='phase':child['lift_phase'][0]^=1
    elif mutation=='zero':child['selected'].pop()
    elif mutation=='truth_column':cells[0]['output_columns'][0]^=1
    elif mutation=='local_cell':cells[0]['local_coefficients'][-1]+=1
    else:child['left_weights'][0]=(child['left_weights'][0]+2)%child['modulus']
    with pytest.raises(ValueError):audit_step(parent,cells,child)
