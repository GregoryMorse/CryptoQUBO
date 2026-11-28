import json
from pathlib import Path
from compiler.mux_counter_qubo import CELL_ID,COEFFICIENTS,compile_mux_counter_cell,mux_counter_output_words
from compiler.atom_qubo import evaluate_qubo
from scripts.generate_zero_auxiliary_relation_cell_catalog import definitions


def test_full_integer_cube_and_counter_conservation():
    cell=compile_mux_counter_cell();assert cell.verify()
    assert cell.maximum_absolute_coefficient==8 and cell.nonzero_coefficients==29 and cell.l1_norm==106
    for raw,expected in enumerate(mux_counter_output_words()):
        inputs=tuple((raw>>i)&1 for i in range(5));d,e,f,g,h=inputs
        D,S,C=((expected>>i)&1 for i in range(3))
        assert D==d*e and S+2*C==h+g+D+(1-d)*f
        for alternative in range(8):
            bits=inputs+tuple((alternative>>i)&1 for i in range(3))
            energy=evaluate_qubo(COEFFICIENTS,bits)
            assert energy==0 if alternative==expected else energy>=1


def test_catalog_and_generator_preserve_verified_cell():
    catalog=json.loads((Path(__file__).parents[1]/'sat_qubo/data/qubo_zero_aux_relation_cells.json').read_text())
    record=next(r for r in catalog['records'] if r['id']==CELL_ID)
    assert tuple(record['coefficients'])==COEFFICIENTS
    assert tuple(record['output_words'])==mux_counter_output_words()
    assert record['hidden_auxiliaries']==0
    definition=next(r for r in definitions() if r[0]==CELL_ID)
    assert definition==(CELL_ID,5,3,mux_counter_output_words())


def test_compiler_and_research_coefficient_conventions_agree():
    from scripts.polish_residual_mux_counter import verify_coefficients
    constant_last=(*COEFFICIENTS[1:],COEFFICIENTS[0])
    assert verify_coefficients(constant_last).coefficients==COEFFICIENTS
