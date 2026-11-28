import itertools
import numpy as np
from scripts.search_modular_count_counter import ModularWords,add_range,CounterMaster
from scripts.weighted_interval_cnf import WeightedCNF
from tests.test_retained_geometry_height import evaluate


def read_word(word,assignment):
    return sum(int(assignment[abs(v)]==(v>0))<<bit for bit,v in enumerate(word))


def test_modular_add_multiply_and_balanced_subset_sums_exhaustively():
    for bits in(2,3):
        cnf=WeightedCNF(bits*3);builder=ModularWords(cnf,bits)
        words=[tuple(range(bits*j+1,bits*(j+1)+1))for j in range(3)]
        sums=[builder.subset_sum(words,mask)for mask in range(8)]
        multiples=[builder.multiply(words[0],k)for k in range(-8,9)]
        for values in itertools.product(range(1<<bits),repeat=3):
            inputs={bits*j+k+1:bool(v>>k&1)for j,v in enumerate(values)for k in range(bits)}
            valid,assignment=evaluate(cnf,inputs);assert valid
            assert [read_word(w,assignment)for w in sums]==[sum(v for j,v in enumerate(values)if mask>>j&1)%(1<<bits)for mask in range(8)]
            assert [read_word(w,assignment)for w in multiples]==[(k*values[0])%(1<<bits)for k in range(-8,9)]


def test_signed_count_range_constraints_match_all_word_values():
    cnf=WeightedCNF(6);words=[(1,2,3),(4,5,6)];add_range(cnf,words,[-2,3],7)
    for a,b in itertools.product(range(8),repeat=2):
        inputs={3*j+k+1:bool(v>>k&1)for j,v in enumerate((a,b))for k in range(3)}
        assert evaluate(cnf,inputs)[0]==(0<=-2*a+3*b<=7)


def fixture():
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=3)],dtype=np.int64)
    minor=np.asarray([0,1,2,4]);M=np.rint(np.linalg.inv(A[minor])).astype(np.int64)
    return dict(A=A,parent_inverse=M,parent_minor=minor,Bfull=A,active_columns=np.arange(4),
        count_minor=minor,inverse_numerator=M,denominator=np.asarray(1),C_numerator=A@M,
        old=np.zeros((8,3),dtype=np.int64),carry=(A[:,1]^A[:,2]),teacher_forms=np.zeros((3,4),dtype=np.int64)),dict(retained_teacher_indices=[],removed_mask=7)


def test_minor_word_interpolation_and_phase_elimination_on_every_control_assignment():
    a,meta=fixture();master=CounterMaster(a,meta,3)
    for i in range(8):master.add_phase(i)
    rng=np.random.default_rng(1072)
    for _ in range(80):
        b=rng.integers(0,8,size=4);S=a['C_numerator']@b
        inputs={3*j+k+1:bool(int(v)>>k&1)for j,v in enumerate(b)for k in range(3)}
        valid,assignment=evaluate(master.cnf,inputs)
        for i in range(8):assert read_word(master.residue(i),assignment)==int(S[i])%8
        h=((S>>1)&1)^((S>>2)&1);r=h^a['carry'];phi=a['parent_inverse']@r[a['parent_minor']]%2
        expected=int((a['inverse_numerator']@b)[0])%2==0 and np.array_equal(a['A']@phi%2,r)
        assert valid==expected


def test_coupled_counter_graph_penalty_nonnegative_on_every_boolean_assignment():
    from scripts.search_modular_count_counter import verify_counter
    from scripts.polish_streaming_fixed_leaf import features
    a,meta=fixture();result=verify_counter(a,meta,np.asarray([0,4,2,1]),3)
    assert result['actual_count_values']==list(range(8))and result['outputs']==2
    _,X=features(np.arange(32,dtype=np.uint64),5);energy=X@np.asarray(result['integer_cell']['coefficients'])
    assert np.all(energy>=0)
    for row in a['A']:
        S=int(row@np.asarray([0,4,2,1]));word=sum(int(v)<<j for j,v in enumerate(row[1:]))+((S>>1&1)<<3)+((S>>2&1)<<4)
        assert energy[word]==0
