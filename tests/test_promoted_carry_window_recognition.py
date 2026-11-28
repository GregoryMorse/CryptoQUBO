from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column
from scripts.recognize_promoted_carry_windows import pattern_columns,solve_pattern_parities,recognize


def geometry():
    # Three old independent bits and a new highest input u,interleaved as
    # in the real promoted-orbit chart. Target u*(a XOR b)+a*b*c.
    words=tuple(old+(u << 3) for old in range(8) for u in (0,1))
    cols=tuple(_column(w >> i & 1 for w in words) for i in range(4))
    carry=_column(((w >> 3 & 1)*((w&1)^(w >> 1 & 1)))^int(w&7==7) for w in words)
    span=BinarySpan((65535,*cols))
    return dict(words=words,columns=cols,carry=carry,span=span)


def test_pattern_kernel_describes_every_legal_truth_table_not_one_vertex():
    g=geometry();patterns=pattern_columns(g['columns'],(0,1,2,3),16)
    target=g['span'].reduce(g['carry'])[0];solution=solve_pattern_parities(target,patterns,g['span'])
    assert solution and solution['parity_solution_dimension']==5
    for code in (solution['parity_particular'],*(solution['parity_particular']^k for k in solution['parity_kernel'])):
        f=0
        for i,p in enumerate(patterns):
            if code >> i & 1:f^=p
        assert g['span'].reduce(f^g['carry'])[0]==0


def test_derivative_pruning_is_sound_and_finds_the_actual_support():
    r=recognize(geometry(),minimum_inputs=2,maximum_inputs=4)
    assert r['records'] and r['records'][0]['input_axes']==(0,1,2,3)
    assert all(row['factorizations_found']==0 for row in r['census'][:-1])
    assert sum(row['derivative_rejections'] for row in r['census'])>0
    assert not r['global_leaf_UNSAT_claimed']
