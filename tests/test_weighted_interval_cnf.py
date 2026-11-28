import itertools
import pytest
from scripts.weighted_interval_cnf import WeightedCNF


def evaluate(cnf,values):
    assignment=dict(values);assignment[cnf.truth]=True
    def lit(v):return assignment[abs(v)]==(v>0)
    for kind,z,*inputs in cnf.definitions:
        bits=[lit(v)for v in inputs]
        assignment[z]=(bits[0]^bits[1])if kind=='xor'else(all(bits)if kind=='and'else sum(bits)>=2)
    return all(any(lit(v)for v in clause)for clause in cnf.clauses)


@pytest.mark.parametrize('weights',[[1,1,1,1],[2,3,5,7],[31,17,1024,3]])
def test_binary_weight_encoding_matches_every_assignment_and_bound(weights):
    for bound in(-1,0,1,5,sum(weights)//2,sum(weights)-1,sum(weights)):
        cnf=WeightedCNF(4);cnf.weighted_at_most([1,-2,3,-4],weights,bound)
        for bits in itertools.product((False,True),repeat=4):
            expected=sum(w*(bits[i]if i%2==0 else not bits[i])for i,w in enumerate(weights))<=bound
            assert evaluate(cnf,{j+1:b for j,b in enumerate(bits)})==expected


def test_interval_encoding_handles_negative_dependency_weights_exactly():
    cnf=WeightedCNF(4);cut=dict(rows=[0,1,2,3],weights=[7,-3,2,-6],negative_weight_sum=9);cnf.interval([1,2,3,4],cut)
    for bits in itertools.product((False,True),repeat=4):
        assert evaluate(cnf,{j+1:b for j,b in enumerate(bits)})==(2*sum(w*b for w,b in zip(cut['weights'],bits))<=9)


def test_large_weights_do_not_expand_to_unary_size():
    cnf=WeightedCNF(4);weights=[1000000007,900000001,700000003,500000009]
    cnf.weighted_at_most([1,2,3,4],weights,sum(weights)//2)
    assert cnf.top<1000
    for bits in itertools.product((False,True),repeat=4):
        assert evaluate(cnf,{j+1:b for j,b in enumerate(bits)})==(sum(w*b for w,b in zip(weights,bits))<=sum(weights)//2)
