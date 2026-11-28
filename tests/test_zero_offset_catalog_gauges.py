from itertools import product
import pytest
from scripts.polish_zero_offset_catalog_gauges import relabel,legacy_from_flat
from scripts.rechart_square_auxiliary_signs import legacy_to_flat
from scripts.audit_zero_offset_catalog_gauges import energy,rebuild


def test_literal_gauge_identity_survives_legacy_auxiliary_order():
    # Two unit input digits,one output digit,one opaque auxiliary.
    entry=(2,1,(1,1),(1,),(),(),list(range(-5,6)),[set()])
    transformed,q=relabel(entry,(2,1,False),3|8)
    for word in range(16):assert energy(transformed,word)==energy(entry,word^(3|8))
    assert transformed[2]==(1,1)


def test_gauge_that_introduces_an_offset_is_not_silently_published():
    entry=(1,1,(1,),(1,),(),(),[-1,-1,0,2],[])
    with pytest.raises(ValueError):relabel(entry,(2,1,False),1)


def test_flat_legacy_roundtrip_and_auxiliary_witness_rebuild():
    q=list(range(16));assert len(q)==5*6//2+1
    legacy=legacy_from_flat(q,3,2)
    assert legacy_to_flat(legacy,3,2)==tuple(q)
    entry=(1,0,(1,),(),(1,),(),[0]*11,[set(),set()])
    rebuilt=rebuild(entry,(2,-1,True),[0,4,3,15])
    assert rebuilt[5]==((0,0,0),(1,0,1))
    assert rebuilt[7]==[set(),set()]
