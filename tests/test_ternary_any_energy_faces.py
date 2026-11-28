import numpy as np

from scripts.search_ternary_any_energy_faces import cheapest_aliases,architecture


def test_cheapest_aliases_select_actual_group_minima_not_all_aliases():
    rng=np.random.default_rng(0)
    assert cheapest_aliases([3,1,8,2,0],[[0,1,2],[3,4]],rng)==[1,4]
    selected=cheapest_aliases([0,0,1],[[0,1],[2]],rng)
    assert selected[0] in (0,1) and selected[1]==2


def test_every_architecture_accepts_constant_one_as_LP_control():
    for name in ('243','729-frozen','729-released'):
        labels,decode,_audit,_modulus,_step,_variables=architecture(name)
        _bits,matrix,valid,groups=decode(labels)
        q=np.zeros(matrix.shape[1],dtype=np.int64);q[-1]=1
        assert np.all(matrix@q >= (~valid).astype(int))
        assert all(groups)


def test_known243_has_exact_zero_ANY_objective_in_coefficient_geometry():
    from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL
    labels,decode,_audit,_modulus,_step,_variables=architecture('243')
    _bits,matrix,valid,groups=decode(labels)
    energies=matrix@np.asarray(TERNARY243_MERGED_CORRECTION_CELL)
    selected=cheapest_aliases(energies,groups,np.random.default_rng(3))
    assert not np.any(energies[selected])
    assert np.all(energies>=(~valid).astype(int))
