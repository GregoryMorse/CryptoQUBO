import numpy as np
from scripts.search_any_high_sector_cell import any_sector_case


def test_all_two_way_high_sector_fibres_preserve_validity_and_only_real_ports_are_counted():
    for exponent,expected in ((10,26),(11,30)):
        case=any_sector_case(exponent);k=case['problem']['k'];g=case['bits'].shape[1]
        assert len(case['groups'])==1<<k
        assert g+k+10==expected
        assert len({row for group in case['groups'] for row in group})==2<<k
        assert all(np.all(case['valid'][list(group)]) for group in case['groups'])
        if exponent==10:
            q=np.asarray(case['parent']['coefficients'])
            energy=case['integerF']@q
            assert np.all(energy>=(~case['valid']).astype(np.int64))
            assert all(any(energy[row]==0 for row in group) for group in case['groups'])
