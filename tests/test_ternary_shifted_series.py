import pytest

from compiler.ternary_shifted_series import construct, key, normal_form
from sat_qubo.block_multiplication_qubo import _PortedArithmeticBuilder
from sat_qubo.shared_crt import (
    _fold_common_decoder, _replay_witness_operations, carry_save_shared_crt_factoring_bqm,
    carry_save_shared_crt_witness,
)
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf, metrics, residues, scaled_target, shared_inverse_portfolio,
    verify_shared_leaf_certificate,
)


@pytest.mark.parametrize("modulus,size,cap,words", [
    (243,13,3,216), (729,20,5,648), (2187,28,4,1944), (6561,38,6,5832),
    (19683,49,11,17496), (59049,62,7,52488),
])
def test_shifted_ternary_live_leaf_and_unit_scaling(modulus,size,cap,words):
    leaf = compile_shared_inverse_leaf(modulus,coefficient_cap=cap)
    assert (leaf["variables"],leaf["auxiliary_bits"]) == (size,0)
    assert (metrics(leaf)["maxQ"],metrics(leaf)["maxh"]) == (cap,0)
    assert metrics(leaf)["shared_decoder_ports"] == size
    assert leaf["ternary_shifted_series"]["version"] == 4
    proof = leaf["verification"]
    assert proof["covered_cube_assignments"] == 1<<size
    assert proof["unit_pairs"] == 2*modulus//3
    assert len(proof["all_zero_words"]) == words
    scaled = scaled_target(leaf,2)
    for w in proof["all_zero_words"]:
        x,y = residues(scaled,tuple(w>>i&1 for i in range(size)))
        assert x*y%modulus == 2
    with pytest.raises(ValueError,match="right_offset"):
        verify_shared_leaf_certificate(dict(leaf,right_offset=(leaf["right_offset"]+1)%modulus))


def test_mod2187_new_cap4_leaf_and_previous_binding_ports():
    leaf = compile_shared_inverse_leaf(2187,coefficient_cap=4)
    assert leaf["variables"] == 28
    assert metrics(leaf)["maxQ"] == 4
    portfolio = shared_inverse_portfolio(include_adapter_variants=True)[2187]
    assert {29,30,43,44,48} <= {e["variables"] for e in portfolio.values()}
    assert any(e.get("ternary_shifted_series",{}).get("version")==3 for e in portfolio.values())
    assert any(e["variables"]==28 and metrics(e)["maxQ"]==5 for e in portfolio.values())


@pytest.mark.parametrize("exponent",range(5,12))
def test_recycled_midpoint_retains_leading_pairs_and_cancels_terminal_carry(exponent):
    n,m = exponent,3**exponent
    x,y = normal_form(n,version=3)
    for i in range(1,n-1):
        for j in range(i+1,n-i):
            k = key(n,(0,1),(i,1),(j,1))
            assert x[k]==y[k] and x[k] % 3**(i+j+1)==3**(i+j)
            for view in (x,y):
                assert view.get(key(n,(i,2),(j,1)),0)==view.get(key(n,(i,1),(j,2)),0)
    for view in (x,y):
        p = view[key(n,(0,1),(1,1),(n-3,1))]
        w = view[key(n,(0,1),(1,2),(n-3,2))]
        assert (3*p+w)%m==0


def test_original_width10_midpoint_remains_reproducible():
    leaf = construct(10,version=2,complement_word=15770336744831472939)
    assert (leaf["variables"],leaf["auxiliary_bits"]) == (67,0)
    assert (metrics(leaf)["maxQ"],metrics(leaf)["maxh"]) == (18,0)
    proof = verify_shared_leaf_certificate(leaf)
    assert proof["unit_pairs"] == 39366
    assert len(proof["all_zero_words"]) == 52488


def test_width11_is_constructible_beyond_catalog_cutoff():
    leaf = construct(11,version=4,complement_word=9783496403349468938453)
    assert (leaf["variables"],leaf["auxiliary_bits"]) == (76,0)
    assert (metrics(leaf)["maxQ"],metrics(leaf)["maxh"]) == (9,0)
    with pytest.raises(ValueError,match="no unique finite shared leaf"):
        compile_shared_inverse_leaf(177147)


@pytest.mark.parametrize("divisor",(1,3**4))
def test_common_decoder_fold_is_an_affine_identity_even_off_the_leaf_zeros(divisor):
    leaf = scaled_target(construct(8,version=2,complement_word=117498151243),7)
    n,m = leaf["variables"],leaf["modulus"]
    code = tuple(f"c{j}" for j in range(n))
    decoders = {s:(leaf[s+"_offset"],leaf[s+"_weights"]) for s in ("left","right")}
    circuit = _PortedArithmeticBuilder()
    ports,folded = _fold_common_decoder(circuit,code,decoders,m,7,16,divisor=divisor)
    assert len(ports)>n
    # Every coordinate independently, plus complement/overlap patterns.
    words = [0,(1<<n)-1,0x20B3480A91,*[1<<j for j in range(n)]]
    for w in words:
        sample = {k:w>>j&1 for j,k in enumerate(code)}
        _replay_witness_operations(sample,circuit.builder.operations)
        actual = tuple((offset+sum(a*sample[v] for v,a in zip(ports,weights)))%m
                       for offset,weights in folded.values())
        assert actual == residues(leaf,tuple(sample[v] for v in code))


@pytest.mark.parametrize("tail",(None,4))
def test_common_decoder_fold_replays_both_factor_orientations(tail):
    bqm,meta = carry_save_shared_crt_factoring_bqm(
        43*61,6,6,(6561,),coefficient_cap=16,binding="hybrid-carry",shared_decoder_folds=True,
        decoder_fold_tail_trits=tail,
    )
    assert len(meta["leaves"][0]["binding_code"])>40
    for a,b in ((43,61),(61,43)):
        witness = carry_save_shared_crt_witness(meta,a,b)
        assert set(witness)==set(bqm.variables) and bqm.energy(witness)==0
