import pytest
from scripts.generate_qubo_mod_cache import reject_inefficient_entries


def entry(width=44, maxq=6, aux=False):
    return (width-13, 13, (1,)*(width-13), (1,)*13, (), (), [maxq], [{}] if aux else [])


def test_only_finite_8192_frontier_receives_narrow_density_admission():
    reject_inefficient_entries({(8192, 1, False): entry()})
    reject_inefficient_entries({(8192, 1, False): entry(42, maxq=16)})
    reject_inefficient_entries({(8192, 1, False): entry(41, maxq=27)})
    reject_inefficient_entries({(8192, 1, False): entry(40, maxq=34)})
    for key, value in (((8192, 1, False), entry(45)),
                       ((8192, 1, False), entry(maxq=7)),
                       ((8192, 1, False), entry(aux=True)),
                       ((8192, 1, False), entry(43, maxq=16)),
                       ((8192, 1, False), entry(42, maxq=17)),
                       ((8192, 1, False), entry(41, maxq=28)),
                       ((8192, 1, False), entry(40, maxq=35)),
                       ((8192, 2, False), entry()),
                       ((4096, 1, False), entry()),
                       ((8192, -1, True), entry())):
        with pytest.raises(ValueError, match='density'):
            reject_inefficient_entries({key:value})


def test_publisher_requires_reviewed_zero_auxiliary_quality_envelope():
    from scripts.publish_port_saving_root_leaf import reviewed_point
    assert reviewed_point(entry(40,maxq=34))==40
    assert reviewed_point(entry(41,maxq=27))==41
    assert reviewed_point(entry(39,maxq=52))==39
    assert reviewed_point(entry(35,maxq=12),4096)==35
    for value in (entry(38,maxq=2),entry(39,maxq=53),entry(40,maxq=35),entry(41,maxq=28),entry(40,maxq=2,aux=True)):
        with pytest.raises(ValueError,match='reviewed finite'):
            reviewed_point(value)
    for modulus,value in ((4096,entry(35,maxq=13)),(4096,entry(34,maxq=2)),(2048,entry(35,maxq=2))):
        with pytest.raises(ValueError,match='reviewed finite'):reviewed_point(value,modulus)


def test_composed_dyadic_frontiers_have_only_their_proved_finite_quality_envelopes():
    reject_inefficient_entries({(16384,1,False):entry(47,maxq=19)})
    reject_inefficient_entries({(32768,1,False):entry(57,maxq=22)})
    for key,value in(((16384,1,False),entry(48,maxq=19)),((16384,1,False),entry(47,maxq=20)),
                      ((32768,1,False),entry(58,maxq=22)),((32768,1,False),entry(57,maxq=23)),
                      ((16384,2,False),entry(47,maxq=19)),((32768,2,False),entry(57,maxq=22)),
                      ((32768,1,False),entry(57,maxq=2,aux=True)),((65536,1,False),entry(57,maxq=2))):
        with pytest.raises(ValueError,match='density'):reject_inefficient_entries({key:value})
