from itertools import product
from scripts.certify_conditional_global_gap import build_gap_cnf
from scripts.profile_conditional_parent_ratio import evaluate


def cnf_value(cnf,bits):
    assignment={j+1:bool(v)for j,v in enumerate(bits)};assignment[cnf.truth]=True
    def lit(v):return assignment[abs(v)]==(v>0)
    for kind,z,*inputs in cnf.definitions:
        values=[lit(v)for v in inputs]
        assignment[z]=(values[0]^values[1])if kind=='xor'else(all(values)if kind=='and'else sum(values)>=2)
    return all(any(lit(v)for v in clause)for clause in cnf.clauses)


def test_gap_cnf_matches_signed_quadratic_inequalities_on_entire_small_cube():
    P=(1,1,0,-2,0,0,0);base=(-3,3,1,0,0,0,0)
    for multiplier in(0,1,3,4,10):
        Q=tuple(multiplier*a+b for a,b in zip(P,base));cnf=build_gap_cnf(P,Q,3)
        for bits in product((0,1),repeat=3):
            word=sum(v<<i for i,v in enumerate(bits))
            assert cnf_value(cnf,bits)==(evaluate(P,word,3)>=1 and evaluate(Q,word,3)<=0)
