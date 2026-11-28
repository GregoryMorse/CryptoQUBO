import itertools
import numpy as np
import pytest
from scripts.search_dyadic_joint_phase_sat_lp import xor_clauses,transferable_clauses,phase_selection_cnf,complete_seed_hints,balanced_phase_order


def satisfies(clauses,assignment):
    return all(any(assignment[abs(lit)]==(lit>0) for lit in clause) for clause in clauses)


@pytest.mark.parametrize('width',range(5))
@pytest.mark.parametrize('complement',[False,True])
def test_xor_chain_including_constant_and_complemented_output(width,complement):
    inputs=list(range(1,width+1));output=width+1;last=output
    def allocate():
        nonlocal last
        last+=1;return last
    clauses=xor_clauses(inputs,-output if complement else output,allocate)
    for bits in itertools.product((False,True),repeat=width+1):
        fixed={i+1:bits[i] for i in range(width+1)}
        exists=any(satisfies(clauses,fixed|{output+i+1:v for i,v in enumerate(extra)})
            for extra in itertools.product((False,True),repeat=last-output))
        expected=bits[-1]==(bool(sum(bits[:-1])%2)^complement)
        assert exists==expected


def test_static_invalid_rhs_transfers_to_every_phase():
    proof=dict(zero_rows=[2,5],gap_rows=[0,10])
    assert transferable_clauses(proof,{2:3,5:8},{0:11},10)==[[-3,-8]]


def test_variable_rhs_gives_each_correct_conditional_clause():
    proof=dict(zero_rows=[2],gap_rows=[0,1,3])
    assert transferable_clauses(proof,{2:3},{0:11,1:-12,3:11},10)==[[-3,-11],[-3,12]]


def test_master_selected_row_enforces_phase_arithmetic():
    g=dict(phase_matrix=np.asarray([[1,0],[1,1]]),carry=np.asarray([0,1]),
        parent_rows=np.asarray([0,0,1,1]))
    case=dict(g=g,groups={0:np.asarray([0,1]),1:np.asarray([2,3])},transition=np.asarray([0,1,0,1]))
    master=phase_selection_cnf(case)
    for values in itertools.product((False,True),repeat=master['variables']):
        assignment={i+1:value for i,value in enumerate(values)}
        if not satisfies(master['clauses'],assignment):continue
        phase=[int(assignment[v]) for v in master['phase_variables']]
        rhs=((g['carry']+g['phase_matrix'] @ np.asarray(phase))%2)[g['parent_rows']] ^ case['transition']
        for row,var in master['selectors'].items():
            if assignment[var]:assert rhs[row]==0


def test_complete_sat_seed_includes_every_intermediate_xor_coordinate():
    g=dict(phase_matrix=np.asarray([[1,1,1,1]]),carry=np.asarray([1]),
        parent_rows=np.asarray([0,0]))
    case=dict(g=g,groups={0:np.asarray([0,1])},transition=np.asarray([0,1]))
    master=phase_selection_cnf(case)
    for phase in itertools.product((0,1),repeat=4):
        residual=int((1+sum(phase))%2);selected=[residual]
        hints=complete_seed_hints(master,g,phase,selected)
        assignment={abs(lit):lit>0 for lit in hints}
        assert len(assignment)==master['variables'] and satisfies(master['clauses'],assignment)


@pytest.mark.parametrize('width',range(1,9))
def test_balanced_phase_agenda_is_a_complete_bijection_starting_at_seed(width):
    seed=tuple(i%2 for i in range(width));order=list(balanced_phase_order(width,seed))
    assert order[0]==seed and len(set(order))==len(order)==1<<width
    assert all(sum(a!=b for a,b in zip(left,right))==1 for left,right in zip(order,order[1:]))


def test_shared_xor_prefixes_preserve_all_phases_and_selected_rows():
    g=dict(phase_matrix=np.asarray([[1,1,1,1],[1,1,1,0],[1,1,1,1]]),
        carry=np.asarray([0,1,1]),parent_rows=np.repeat(np.arange(3),2))
    case=dict(g=g,groups={i:np.asarray([2*i,2*i+1]) for i in range(3)},transition=np.tile([0,1],3))
    ordinary=phase_selection_cnf(case);shared=phase_selection_cnf(dict(case,shared_XOR_prefixes=True))
    assert shared['variables']<ordinary['variables']
    for phase in itertools.product((0,1),repeat=4):
        residual=(g['carry']+g['phase_matrix'] @ np.asarray(phase))%2
        selected=[2*i+int(v) for i,v in enumerate(residual)]
        hints=complete_seed_hints(shared,g,phase,selected)
        assignment={abs(lit):lit>0 for lit in hints}
        assert satisfies(shared['clauses'],assignment)
        assignment[shared['residual_variables'][0]]=not assignment[shared['residual_variables'][0]]
        assert not satisfies(shared['clauses'],assignment)
