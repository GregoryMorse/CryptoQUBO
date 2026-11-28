from pathlib import Path
from scripts.probe_corrected_grouped_p23 import copy_split,candidate_bank
from scripts.polish_streaming_fixed_leaf import separate,side_residues
from sat_qubo.modular_cache import load_modular_cache


def test_exact_COPY_split_already_proves_feasibility_before_Q2_search():
    entry=load_modular_cache(Path('sat_qubo/data/qubo_mod_n_eq_k.json'))[23,1,False]
    i=next(i for i,w in enumerate(entry[2])if w>=2);w=entry[2][i]
    j=next(j for j,v in enumerate(entry[3])if v>=2);v=entry[3][j]
    L,R,q,mapping,copies=copy_split(entry,(i,w//2,w-w//2),(j,v//2,v-v//2))
    assert len(L)+len(R)==12 and len(copies)==2
    bad,audit=separate(q,side_residues(L,23),side_residues(R,23),23,1,exact=True)
    assert not bad and audit['status']=='verified'and audit['covered_semantics']==22


def test_split_bank_uses_no_duplicate_radix_pairs_or_hidden_auxiliaries():
    entry=load_modular_cache(Path('sat_qubo/data/qubo_mod_n_eq_k.json'))[23,1,False]
    rows=candidate_bank(entry)
    keys=[min((tuple(sorted(r['L'])),tuple(sorted(r['R']))),(tuple(sorted(r['R'])),tuple(sorted(r['L']))))for r in rows]
    assert len(keys)==len(set(keys))
    assert all(len(r['L'])+len(r['R'])in(11,12)for r in rows)
