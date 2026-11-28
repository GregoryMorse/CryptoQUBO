from itertools import product
from scripts.rechart_collective_release_states import root_form
from scripts.rechart_pair_port_cells import port_hits,port_descriptor
from scripts.rechart_pair_zero_cells import chart_columns,descriptor_record
from scripts.verify_collective_release_rechart import verify_record


def test_signed_majority_relation_is_an_integer_Boolean_parity_root_for_every_literal_phase():
    for flips in product((0,1),repeat=4):
        offset,row=root_form(dict(kind='signed_MAJ3_output',axes=(0,1,2,3),flips=flips),4)
        for bits in product((0,1),repeat=4):
            literals=tuple(a^b for a,b in zip(bits,flips));u=offset+sum(a*b for a,b in zip(row,bits))
            valid=literals[3]==int(sum(literals[:3])>=2)
            assert (u in (0,1))==valid
            if valid:assert u==(sum(literals[:3])%2)
            assert u*(u-1)//2>=0


def test_opt_in_pair_retirement_counts_only_exposed_ports_and_preserves_decoder_identities():
    forms=((0,(1,1,-1)),(0,(1,0,0)))
    case=dict(width=3,modulus=16,left_offset=1,right_offset=1,left_weights=(8,8,0),right_weights=(8,8,0),
        selected=[w for w in range(8) if sum(a*(w>>i&1) for i,a in enumerate(forms[0][1])) in (0,1)])
    old=list(port_hits(case,forms,maximum_counted=12))
    new=list(port_hits(case,forms,maximum_counted=12,allow_retirement=True,required_indices=(0,)))
    assert not old and new
    columns=chart_columns(case,forms)
    for pair,pivots,count in new:
        key,score,d=port_descriptor(case,forms,columns,pair,pivots,allow_retirement=True)
        record=descriptor_record(case,key,score,d)
        assert score==count==12 and record['case']['width']==2
        assert verify_record(case,d['forms'],record)['both_full_residue_interfaces_DP_verified']
