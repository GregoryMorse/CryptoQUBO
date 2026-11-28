import numpy as np
import pytest
from compiler.any_section_benders import conflict_clause
from scripts.polish_streaming_fixed_leaf import features
from scripts.search_dyadic_sat_lp_any import selection_cnf,verify_rup_proof


def test_exact_parity_conflict_becomes_sound_witness_clause_and_checked_master_UNSAT():
    _,F=features(range(16),4);even=[i for i in range(16) if i.bit_count()%2==0]
    odd=[i for i in range(16) if i.bit_count()%2];bounds=np.asarray([i in odd for i in range(16)],dtype=np.int8)
    proof=dict(gap_rows=odd,gap_weights=[1]*8,zero_rows=even,zero_weights=[-1]*8)
    variables,base=selection_cnf([[i] for i in even]);clause=conflict_clause(F,bounds,proof,variables)
    assert len(clause)==8 and all(v<0 for v in clause)
    assert verify_rup_proof([*base,clause],['0'])['independent_RUP_replay']
    proof['gap_weights'][0]=2
    with pytest.raises(ValueError):conflict_clause(F,bounds,proof,variables)
