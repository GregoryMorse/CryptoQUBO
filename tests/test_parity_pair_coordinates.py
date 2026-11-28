from compiler.parity_pair_coordinates import representatives,encode,PARITY


def test_all_tables_covered_by_only_free_output_permutations_and_complements():
    tables=representatives();assert len(tables)==64
    assert {x for t in tables for x in (t,t^255,t^PARITY,t^PARITY^255)}==set(range(256))
    for table in range(256):
        for old in range(8):
            for phase in (0,1):
                code=encode(table,old,phase)
                assert code.bit_count()%2==old.bit_count()%2
                assert encode(table^255,old,phase)==code^3
                assert encode(table^PARITY,old,phase)==((code&1)<<1)|(code>>1)
