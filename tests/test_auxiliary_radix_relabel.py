from scripts.probe_auxiliary_radix_relabel import nullspace_mod_prime


def test_exact_modular_nullspace_positive_and_full_rank_controls():
    rank,kernel=nullspace_mod_prime([[1,0,1],[0,1,1],[1,1,2]],23)
    assert rank==2 and kernel==[[22,22,1]]
    # The auxiliary equals the first input, so a nonzero auxiliary radix
    # weight can be compensated by the opposite existing input weight.
    rank,kernel=nullspace_mod_prime([[0,0,1],[1,1,1]],11)
    assert rank==2 and kernel==[[10,1,0]]
    assert nullspace_mod_prime([[1,0],[0,1]],23)==(2,[])
