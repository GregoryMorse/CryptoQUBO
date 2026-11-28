import itertools
import random
import shutil
import pytest
from compiler.compact_four_cell_join import four_cell_join

pytestmark=pytest.mark.skipif(shutil.which('g++') is None,reason='native g++ test runs on research server')


def test_exact_four_code_control_and_memory_guard():
    values=[1<<i for i in range(6)];target=1|2|4|8
    result=four_cell_join(values,target,seconds=2)
    assert result['indices'] and result['hashes_only_screen_full_codes_decide']
    assert result['preallocation_estimate_bytes']<128*2**20
    with pytest.raises(ValueError,match='preallocation'):
        four_cell_join(values,target,maximum_bytes=100)
    with pytest.raises(ValueError,match='lower-order'):
        four_cell_join(values,3)


def test_forced_hash_collisions_match_complete_bruteforce():
    rng=random.Random(1302)
    for trial in range(12):
        values=rng.sample(range(1,1<<19),24)
        possible={a^b^c^d for a,b,c,d in itertools.combinations(values,4)}
        target=next(t for t in (rng.randrange(1,1<<19) for _ in range(10000))
                    if t not in values and all(t^v not in values for v in values))
        if trial%2:
            target=next(t for t in possible if t not in values and all(t^v not in values for v in values))
        result=four_cell_join(values,target,seconds=2,hash_bits=1)
        assert (result['indices'] is not None)==(target in possible)
        assert result['retained_distinct_hash_collisions']>0
        if result['indices'] is None:
            assert result['complete'] and result['pairs_tested']==276
