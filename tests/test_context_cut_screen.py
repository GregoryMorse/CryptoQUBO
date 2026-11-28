import pytest
from compiler.local_pair_section_master import prepare,chosen_words
from compiler.context_cut_screen import screen,master


def chart():
    # Decoder-free test wire is bookkeeping here, not a zero-aux catalog claim.
    return dict(modulus=4,target=1,variables=2,auxiliary_bits=1,left_offset=1,right_offset=1,
                left_weights=[2,0],right_weights=[2,0])


def test_paired_context_rules_use_complement_equivalence_without_claiming_ANY():
    p=prepare(chart(),context_axes=[0],paired=True)
    assert p['possible_local_rules']==2
    r=screen(chart(),[0],[],paired=True,model_cap=4)
    assert r['status']=='all_remaining_SAT_rules_enumerated_NOT_QUBOs'
    assert len(r['candidate_models'])==2 and r['QUBO_feasibility_claimed']is False
    for patterns in r['candidate_models']:
        words=chosen_words(p,{p['variables'][v]for v in patterns})
        assert {w^3 for w in words}==set(words)


def test_screen_rebuilds_native_word_cuts_and_keeps_SAT_distinct_from_QUBO():
    _,without,key=master(chart(),[0],[])
    _,with_cut,other=master(chart(),[0],[dict(zero_rows=[0,1])])
    assert key!=other and len(with_cut)==len(without)+1
    r=screen(chart(),[0],[],model_cap=1)
    assert r['status']=='context_rules_survive_cut_bank_NOT_QUBO_feasible'


def test_false_negation_transport_is_not_silently_paired():
    p=chart();p['left_offset']=0
    with pytest.raises(ValueError):prepare(p,context_axes=[0],paired=True)


def test_two_bitparallel_evaluators_match_scalar_clause_truth_on_random_CNF():
    import itertools,random
    from compiler.context_cut_screen import exhaustive_rules
    rng=random.Random(2510)
    for paired in(False,True):
        p=prepare(chart(),context_axes=[0],paired=paired)
        for _ in range(30):
            clauses=[*p['base_CNF'],*[[rng.choice((-1,1))*rng.randint(1,4)for _ in range(rng.randrange(5))]
                                       for _ in range(rng.randrange(9))]]
            count=0
            for choices in itertools.product((0,1),repeat=len(p['edges'])):
                positive={p['variables'][edge[choice]]for edge,choice in zip(p['edges'],choices)}
                count+=all(any((v>0)==(abs(v)in positive)for v in c)for c in clauses)
            r=exhaustive_rules(p,clauses,model_cap=4)
            assert r['surviving_rules_count_exact']==count
