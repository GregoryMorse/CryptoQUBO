from pathlib import Path
import pytest
from scripts.recover_catalog_zero_lattice import profile_case,verify_actual_units
from scripts.profile_catalog_zero_lattice import run as profile
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from sat_qubo.modular_cache import load_modular_cache

D=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'


def test_real_small_catalog_polynomial_has_complete_direct_unit_coverage():
    e=load_modular_cache(D/'round809/catalog_after_port_saving.json')[7,1,False];L,R=e[2:4];n=e[0]+e[1]
    case=dict(modulus=7,width=n,left_offset=0,right_offset=0,
        left_weights=(*L,*([0]*len(R))),right_weights=(*([0]*len(L)),*R))
    bad,audit=HalfCubeOracle(case).scan(e[6],exact=True)
    assert not bad and len(verify_actual_units(case,tuple(e[6]),audit))==6
    audit['all_zero_words']=[]
    with pytest.raises(ValueError,match='omits'):verify_actual_units(case,tuple(e[6]),audit)


def test_prime_profiles_use_actual_disjoint_ports_without_COPY_or_offset_shift():
    p=dict(format='cryptoqubo.catalog-zero-lattice-profile.v1',status='cached_integer_leaf_and_full_rational_zero_kernel_verified',
        modulus=43,auxiliary_bits=0,left_basis=[1,2,4,8,16,32],right_basis=[1,2,4,8,16,32],variables=12,selected_words=[0])
    c,L,R=profile_case(p)
    assert c['left_offset']==c['right_offset']==0 and c['left_weights']==(*L,0,0,0,0,0,0)
    with pytest.raises(ValueError):profile_case(dict(p,auxiliary_bits=1))
