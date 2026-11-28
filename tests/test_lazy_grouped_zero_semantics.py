from scripts.exactify_fixed_modular_candidate import lazy_fixed_codebook_integer_qubo
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem,AffineModularMultiplicationProblem,qubo_energy


def solve(q,groups=None,codebook=None):
    problem=ExistentialModularMultiplicationProblem(2,1,(1,1),(1,))
    return lazy_fixed_codebook_integer_qubo(problem,codebook,coefficient_bound=100,
        timeout=8,seed=0,threads=1,soft_memory_limit_gb=.5,initial_rows=8,
        candidate_groups=groups,fixed_coefficients=dict(enumerate(q)))


def test_zero_plus_large_positive_valid_energy_is_not_falsely_excluded():
    # E=2-x0+100*x1-y: valid witnesses (1,0,1) and (0,1,1)
    # have energies0 and101. The old sum(E)<=1 incorrectly returned UNSAT.
    q=(-1,100,-1,0,0,0,2)
    group={(1,1):[(1,0,1),(0,1,1)]}
    assert qubo_energy(q,(1,0,1))==0
    assert qubo_energy(q,(0,1,1))==101
    result=solve(q,groups=group)
    assert result.status=='sat'and result.coefficients==q


def test_every_positive_group_member_still_rejects_fixed_polynomial():
    q=(0,0,0,0,0,0,1)
    assert solve(q,groups={(1,1):[(1,0,1),(0,1,1)]}).status=='unsat'


def test_duplicate_representatives_do_not_change_existential_semantics():
    q=(-1,100,-1,0,0,0,2)
    assert solve(q,groups={(1,1):[(1,0,1),(0,1,1),(0,1,1)]}).status=='sat'


def test_fixed_codebook_branch_is_unchanged():
    q=(-1,100,-1,0,0,0,2)
    assert solve(q,codebook={(1,1):(1,0,1)}).status=='sat'


def test_physical_coefficient_cap_can_leave_the_energy_offset_unscaled():
    problem=ExistentialModularMultiplicationProblem(2,1,(1,),(1,))
    q=(-1,-1,0,2)
    result=lazy_fixed_codebook_integer_qubo(problem,None,coefficient_bound=1,
        constant_bound=3,timeout=8,seed=0,threads=1,soft_memory_limit_gb=.5,
        candidate_groups={(1,1):[(1,1)]},fixed_coefficients=dict(enumerate(q)))
    assert result.status=='sat'and result.coefficients==q


def test_affine_offsets_are_used_by_the_complete_cube_separator_too():
    problem=AffineModularMultiplicationProblem(2,1,1,(1,),1,(1,))
    q=(1,1,0,0)
    result=lazy_fixed_codebook_integer_qubo(problem,None,coefficient_bound=1,
        constant_bound=3,timeout=8,seed=0,threads=1,soft_memory_limit_gb=.5,
        candidate_groups=problem.semantic_groups(),fixed_coefficients=dict(enumerate(q)))
    assert result.status=='sat'and result.coefficients==q


def test_complete_warm_start_can_be_improved_not_stopped_at_first_solution():
    problem=ExistentialModularMultiplicationProblem(2,1,(1,),(1,))
    result=lazy_fixed_codebook_integer_qubo(problem,None,coefficient_bound=3,
        constant_bound=9,timeout=8,seed=0,threads=1,soft_memory_limit_gb=.5,
        initial_rows=4,candidate_groups=problem.semantic_groups(),
        initial_coefficients=(-3,-3,0,6),minimize_max_coefficient=True)
    assert result.status=='sat'
    assert max(map(abs,result.coefficients[:-1]))==1
