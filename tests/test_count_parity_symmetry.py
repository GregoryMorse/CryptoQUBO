from compiler.count_parity_symmetry import count_parity,odd_reflection_profile,selfdual_three_state_encoders


def test_all_count_reflections_force_a_threshold_or_an_empty_odd_target():
    profiles=odd_reflection_profile();assert len(profiles)==15
    for row in profiles:
        C=row['complement_sum'];allowed=row['allowed_counts'];separator=row['integer_threshold_separator']
        assert allowed==[s for s in range(8)if 0<=C-s<=7 and count_parity(C-s)^count_parity(s)]
        if separator:
            for s in allowed:
                margin=separator['constant']+separator['slope']*s
                assert margin and int(margin>0)==count_parity(s)
        else:assert not allowed and C==7


def test_eight_two_output_encoder_families_use_an_odd_gauge_and_no_output_swap_pruning():
    tables=selfdual_three_state_encoders();assert len(tables)==8
    for table in tables:
        for word in range(8):
            for gauge in(0,1):
                parity=word.bit_count()%2;u=table>>word&1;v=u^parity^gauge;K=u+2*v
                other=word^7;other_u=table>>other&1;other_v=other_u^(other.bit_count()%2)^(1-gauge)
                assert other_u==1-u and other_v==1-v and other_u+2*other_v==3-K
                assert (u^v)==(parity^gauge)
