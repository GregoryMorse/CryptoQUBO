import itertools
import numpy as np
from scripts.probe_retained_polarization import quadratic_value, differential_solution


def test_quadratic_differential_identity_and_complete_linear_solution_space():
    rng = np.random.default_rng(1064)
    for _ in range(12):
        n = 4; Q = [[0] * n for _ in range(n)]
        for i, j in itertools.combinations(range(n), 2): Q[i][j] = Q[j][i] = int(rng.integers(0, 32))
        linear = [int(rng.integers(0, 32)) for _ in range(2)]; target = int(rng.integers(0, 32))
        for d in range(1 << n):
            expected = set()
            for a in range(1 << n):
                for g in range(4):
                    value = quadratic_value(Q, a) ^ quadratic_value(Q, a ^ d)
                    for j, column in enumerate(linear):
                        if g >> j & 1: value ^= column
                    if value == target: expected.add(a | g << n)
            result = differential_solution(Q, linear, target, d)
            if result is None:
                assert not expected; continue
            particular, kernel = result; actual = set()
            for subset in range(1 << len(kernel)):
                value = particular
                for j, v in enumerate(kernel):
                    if subset >> j & 1: value ^= v
                actual.add(value)
            assert actual == expected


def test_dual_witnesses_exactly_certify_empty_linear_solution_spaces():
    from scripts.audit_retained_polarization import separator
    rng = np.random.default_rng(1066)
    for _ in range(80):
        columns = list(map(int, rng.integers(0, 64, size=4)))
        rhs = int(rng.integers(0, 64)); span = {0}
        for c in columns: span |= {v ^ c for v in list(span)}
        witness = separator(columns, rhs)
        assert (witness is None) == (rhs in span)
        if witness is not None:
            assert all((witness & v).bit_count() % 2 == 0 for v in columns)
            assert (witness & rhs).bit_count() % 2 == 1


def test_radical_character_cut_is_exact_conditional_differential_obstruction():
    from scripts.search_polarization_radical_master import radical_cut, cut_accepts, encode_cut
    from scripts.weighted_interval_cnf import WeightedCNF
    from tests.test_retained_geometry_height import evaluate
    rng = np.random.default_rng(1067)
    for _ in range(40):
        n = 5; Q = [[0] * n for _ in range(n)]
        for i, j in itertools.combinations(range(n), 2): Q[i][j] = Q[j][i] = int(rng.integers(0, 64))
        w = int(rng.integers(1, 64)); target = int(rng.integers(0, 64))
        cut = radical_cut(Q, [], target, w); cnf = WeightedCNF(n); encode_cut(cnf, list(range(1, n + 1)), cut)
        for d in range(1 << n):
            gradient = []
            for row in Q:
                value = 0
                for j, v in enumerate(row):
                    if d >> j & 1: value ^= v
                gradient.append((w & value).bit_count() & 1)
            expected = any(gradient) or ((w & quadratic_value(Q, d) ^ w & target).bit_count() % 2 == 0)
            assert cut_accepts(cut, d) == expected
            assert evaluate(cnf, {i + 1: bool(d >> i & 1) for i in range(n)})[0] == expected


def test_exact_cut_bank_matches_scalar_replay_with_empty_rows_and_incremental_tail():
    from scripts.search_polarization_radical_master import ExactCutBank, cut_accepts
    rng = np.random.default_rng(1070); cuts = []; bank = ExactCutBank(cuts)
    assert bank.accepts_all(0)
    for i in range(140):
        cuts.append(dict(polar_rows=list(map(int,rng.integers(0,1<<20,size=i%7))),
                         radical_character=int(rng.integers(0,1<<20)),target_character=i%2))
        for d in (0,1,5432,(1<<20)-1):
            assert bank.accepts_all(d) == all(cut_accepts(c,d) for c in cuts)
    cuts.append(dict(polar_rows=[1<<70],radical_character=0,target_character=0))
    assert bank.accepts_all(1<<70) == all(cut_accepts(c,1<<70) for c in cuts)


def test_rank_selected_separators_are_sound_not_minimum_rank_claims():
    from scripts.search_polarization_radical_master import (
        low_rank_separators, differential_columns, radical_cut, cut_accepts, polar_rank)
    rng=np.random.default_rng(1071); checked=0
    for _ in range(30):
        n=4;Q=[[0]*n for _ in range(n)]
        for i,j in itertools.combinations(range(n),2):Q[i][j]=Q[j][i]=int(rng.integers(0,128))
        target=int(rng.integers(0,128));d=int(rng.integers(0,1<<n))
        columns=differential_columns(Q,d);rhs=target^quadratic_value(Q,d)
        if differential_solution(Q,[],target,d)is not None:continue
        witnesses,info=low_rank_separators(columns,rhs,Q,maximum_candidates=64)
        assert witnesses and info['selected_ranks']==[polar_rank(Q,w)for w in witnesses]
        for w in witnesses:
            assert all((w&c).bit_count()%2==0 for c in columns)
            assert (w&rhs).bit_count()%2==1
            assert not cut_accepts(radical_cut(Q,[],target,w),d)
        checked+=1
    assert checked>10


def test_cut_bank_supports_numpy_without_bitwise_count(monkeypatch):
    from scripts.search_polarization_radical_master import ExactCutBank,cut_accepts
    monkeypatch.delattr(np,'bitwise_count',raising=False)
    cuts=[dict(polar_rows=[3,6,9],radical_character=17,target_character=0),
          dict(polar_rows=[],radical_character=7,target_character=1)]
    bank=ExactCutBank(cuts)
    for d in range(64):assert bank.accepts_all(d)==all(cut_accepts(c,d)for c in cuts)


def test_native_parity_master_matches_every_assignment_without_solver_dependency():
    from scripts.search_native_xor_radical_master import NativeParityMaster
    from scripts.search_polarization_radical_master import cut_accepts
    class Recorder:
        def __init__(self):self.clauses=[];self.xors=[]
        def add_clause(self,c):self.clauses.append(c)
        def add_xor_clause(self,variables,rhs):self.xors.append((variables,rhs))
    solver=Recorder();master=NativeParityMaster(solver,5)
    cuts=[dict(polar_rows=[3,9,14],radical_character=17,target_character=0),
          dict(polar_rows=[],radical_character=7,target_character=1)]
    for cut in cuts:master.add_cut(cut)
    for d in range(32):
        assignment={j+1:bool(d>>j&1)for j in range(5)};assignment[master.truth]=True
        for variables,rhs in solver.xors:
            value=bool(rhs)
            for v in variables[:-1]:value^=assignment[v]
            assignment[variables[-1]]=value
        actual=all(any(assignment[abs(v)]==(v>0)for v in c)for c in solver.clauses)
        assert actual==all(cut_accepts(c,d)for c in cuts)
