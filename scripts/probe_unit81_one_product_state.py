"""Exhaust a tiny structured one-state ternary-product inverse81 family.

The first trit has either sign-conditioned NAE code. The next trit may
choose ANY redundant zero code, separately in every semantic fiber. An
affine F3 decoder plus one Boolean state represents s*t*u. Complete local
facet synthesis tests each actual representative transversal, allowing all
other arithmetic-valid words as don't-cares. No coefficient MILP is used.
"""
from pathlib import Path
from itertools import product,combinations
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from compiler.partial_alias_gauges import best_capped_gauge
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,inverse_leaf_fingerprint,shared_leaf_rank
from scripts.repair_midpoint_ghosts_with_any_cell import embed
from scripts.polish_streaming_fixed_leaf import features,atomic_json


def run(output,seconds=40):
    if output.exists():raise ValueError('fresh one-product-state family scan required')
    began=time.monotonic();deadline=began+seconds;catalog=FiniteRelationCellCatalog()
    affine=np.asarray(list(product(range(3),repeat=6)),dtype=np.int64)
    rawbits=np.asarray([[(w>>i)&1 for i in range(6)]for w in range(64)],dtype=np.int64)
    L=np.asarray([2,78,3,9,9,0]);lo=71;records=[];candidates={};complete=True
    for polarity in(0,1):
        inputs=[w for w in range(32)if len({w&1,(w>>1&1)^polarity,(w>>2&1)^polarity})>1]
        B=np.asarray([[1,*[(w>>i)&1 for i in range(5)]]for w in inputs],dtype=np.int64)
        triples=[(2*(w&1)-1,(w>>2&1)-(w>>1&1),(w>>3&1)+(w>>4&1)-1)for w in inputs]
        groups={}
        for j,semantic in enumerate(triples):groups.setdefault(semantic,[]).append(j)
        if len(groups)!=18:raise ValueError('balanced trit encoder misses a low unit')
        desired=np.asarray([s*t*u%3 for s,t,u in triples]);residual=(desired[None,:]-affine@B.T)%3
        allowed=residual!=2
        ids=np.flatnonzero(np.all(np.column_stack([allowed[:,rows].any(axis=1)for rows in groups.values()]),axis=1))
        record=dict(first_NAE_polarity=polarity,affine_decoders_available=729,
            affine_decoders_covering_all_semantic_fibers=len(ids),transversals_tested=0,
            verified_transversals=0);records.append(record)
        for index in ids:
            if time.monotonic()>=deadline:complete=False;break
            a=affine[int(index)]
            # s*t^2 is affine on the chosen first-trit NAE chart.
            Aconst=-2 if not polarity else 0;Ab=Ac=1 if not polarity else -1
            ro=int((8+9*Aconst+54*a[0])%81)
            R=np.asarray([(20+54*a[1])%81,(30+9*Ab+54*a[2])%81,
                (-30+9*Ac+54*a[3])%81,(-9+54*a[4])%81,(-9+54*a[5])%81,54],dtype=np.int64)
            x=(lo+rawbits@L)%81;y=(ro+rawbits@R)%81
            bad=sum(1<<w for w in range(64)if x[w]*y[w]%81!=1)
            choices=[]
            for rows in groups.values():
                options=[inputs[j]+32*int(residual[int(index),j])for j in rows if allowed[int(index),j]]
                if any(bad>>w&1 for w in options):raise ValueError('inverse series or modular decoder formula failed')
                choices.append(options)
            for representative_words in product(*choices):
                if time.monotonic()>=deadline:complete=False;break
                record['transversals_tested']+=1;zero=sum(1<<int(w)for w in representative_words)
                relation=catalog.synthesize_partial(zero,bad,6)
                if relation['status']!='verified':continue
                record['verified_transversals']+=1
                q=embed(relation['coefficients'],tuple(range(6)),8)
                leaf=dict(modulus=81,target=1,variables=8,auxiliary_bits=0,
                    left_offset=lo,left_weights=tuple(map(int,[*L,27,27])),
                    right_offset=ro,right_weights=tuple(map(int,[*R,54,54])),coefficients=list(map(int,q)),
                    source_variables=17,interface='two_overlapping_linear_residue_decoders',
                    legacy_disjoint_radix_entry=False,first_NAE_polarity=polarity,
                    product_decoder_affine_F3=list(map(int,a)),product_state_weight_F3=1,
                    selected_core_representatives=list(map(int,representative_words)),
                    local_relation_certificate=relation,uniform_linear_recurrence_proved=False,
                    global_minimality_proved=False,construction_type='one_boolean_mod3_product_state_on_ANY_trit_transversal')
                leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
                gauge=best_capped_gauge(leaf,cap=64)['candidate']
                if gauge is not None:leaf=gauge;leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
                candidates[inverse_leaf_fingerprint(leaf)]=leaf
            if not complete:break
        if not complete:break
    best=min(candidates.values(),key=shared_leaf_rank)if candidates else None
    result=dict(format='cryptoqubo.exact-local-one-product-state-unit81-family.v1',
        status='verified_eight_coordinate_leaf_found'if best else'bounded_structured_family_no_verified_eight_coordinate_leaf',
        records=records,candidates=list(candidates.values()),best_certificate=best,
        all_family_cases_complete=complete,global_infeasibility_proved=False,
        negative_family_decisions_depend_on_published_facet_completeness=True,
        all_redundant_second_trit_codes_considered=True,unselected_arithmetic_valid_words_are_dont_cares=True,
        scope='two first-trit NAE charts,all affine F3 encodings of s*t*u with one Boolean state,and all semantic transversals of the second trit',
        production_catalog_mutated=False,uniform_compiler_proved=False,seconds=time.monotonic()-began)
    atomic_json(output,result);print(result['status'],records,len(candidates),None if best is None else shared_leaf_rank(best),result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=40);a=p.parse_args();run(a.output,a.seconds)
