from scripts.mine_weighted_six_release_cells import weighted_bad_mask


def test_weighted_six_bit_counter_matches_all64_integer_root_energies():
    full=(1<<64)-1;columns=[sum(((w>>i)&1)<<w for w in range(64)) for i in range(6)]
    for flips in ((0,0,0,0,0),(1,1,1,0,0),(1,1,1,1,0)):
        units=[columns[i+1]^(full if flip else 0) for i,flip in enumerate(flips)]
        mask=weighted_bad_mask(columns[0],units,full)
        for w in range(64):
            count=2*(w&1)+sum(((w>>(i+1))&1)^flip for i,flip in enumerate(flips))
            energy=(count-3)*(count-4)//2
            assert energy>=0 and bool(mask>>w&1)==(energy>0)
