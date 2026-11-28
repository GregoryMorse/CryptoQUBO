import itertools

from sat_qubo.copy_shared_qubo import copy_shared_cell_coefficients


def energy(q,bits):
    n=len(bits)
    return q[-1]+sum(v*x for v,x in zip(q[:n],bits))+sum(
        v*bits[i]*bits[j] for v,(i,j) in zip(q[n:-1],itertools.combinations(range(n),2)))


def test_cancelled_copy_port_gives_exact_two_variable_unit_inverse_control():
    # Mod3, X=1+a,Y=1+b: X*Y=1 iff a=b. The right copy of a has
    # weight zero and is removed. No hidden variable and no solver.
    cell=(1,1,-2,0)
    result,proof=copy_shared_cell_coefficients(cell,(0,),(1,))
    assert result==cell and proof['total_variables']==2
    assert proof['cell_nodes']==(0,1) and proof['removed_copy_ports']==(0,)
    for a,b in itertools.product((0,1),repeat=2):
        value=energy(result,(a,b))
        assert value>=0 and (value==0)==((1+a)*(1+b)%3==1)


def test_copy_sharing_is_the_coefficientwise_restriction_of_full_copy_assembly():
    cell=(3,-2,5,7,-4,6,1)  # arbitrary three-port polynomial; not a certificate
    full,original=copy_shared_cell_coefficients(cell,(1,1),(1,))
    shared,proof=copy_shared_cell_coefficients(cell,(0,1),(1,))
    assert original['total_variables']==5 and proof['total_variables']==4
    assert proof['cell_nodes']==(0,2,3)
    for a,b,right_b,state in itertools.product((0,1),repeat=4):
        assert energy(shared,(a,b,right_b,state))==energy(full,(a,b,a,right_b,state))
