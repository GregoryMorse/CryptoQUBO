from scripts.search_order_two_counter_cell import parity_checks,add_count
from scripts.synthesize_order_two_cell_syndrome import span_basis,reduce_word


def test_sample_checks_are_exact_affine_membership_tests():
    columns=[0b10101,0b01100,0b11111];checks=parity_checks(columns,5);basis=span_basis(columns)
    for word in range(32):
        assert all(not((word&h).bit_count()&1)for h in checks)==(reduce_word(word,basis)[0]==0)


def test_bit_plane_counter_matches_every_seven_input_assignment():
    for word in range(128):
        planes=(0,0,0)
        for i in range(7):planes=add_count(planes,(word>>i)&1)
        assert sum(bit<<i for i,bit in enumerate(planes))==word.bit_count()


def test_two_state_consecutive_root_cell_has_no_wrong_count_bit_zeros():
    for inputs in range(2,8):
        for bit in(1,2):
            if inputs<1<<bit:continue
            aux_weights=[0]if bit==1 and inputs<=3 else[4 if bit==1 else 2]
            for total in range(inputs+1):
                for output in(0,1):
                    energies=[]
                    for aux in(0,1):
                        residual=total-(1<<bit)*output-aux_weights[0]*aux
                        energy=residual*(residual-1)//2
                        assert energy>=0
                        energies.append(energy)
                    assert (min(energies)==0)==(output==((total>>bit)&1))
            coefficients=[1]*inputs+[-(1<<bit)]+[-v for v in aux_weights if v]
            assert max([abs(a*(a-1)//2)for a in coefficients]+[abs(a*b)for i,a in enumerate(coefficients)for b in coefficients[i+1:]])<=10
