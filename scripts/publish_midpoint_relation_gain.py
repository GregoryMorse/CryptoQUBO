"""Publish the exact finite midpoint81 program after independent replay."""
from pathlib import Path
from fractions import Fraction
import argparse
import copy
import json
import hashlib
import shutil
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,SHARED_MAXQ2_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank,verify_shared_leaf
from sat_qubo.ternary_unit_chart import midpoint_unit81_leaf,UNIT81_MIDPOINT_PROGRAM
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run(source,output):
    if output.exists():raise ValueError('fresh immutable midpoint promotion required')
    r=json.loads(source.read_bytes());shared=json.loads(SHARED_CATALOG.read_bytes())
    previous=next(e for e in shared['entries']if e['modulus']==81)
    if r['source_fingerprint']!=inverse_leaf_fingerprint(previous):raise ValueError('source81 changed before replay')
    candidate=copy.deepcopy(r['best_certificate']);constructor=midpoint_unit81_leaf()
    if inverse_leaf_fingerprint(candidate)!=inverse_leaf_fingerprint(constructor):raise ValueError('solver-free program differs from proposed coefficient vector or decoders')
    scalar,vector=independent_check(candidate)
    rational=r['best_rational_cell_weights'];cells=r['cells']
    if any(w['numerator']<=0 or w['denominator']<=0 for w in rational):raise ValueError('positive exact cell weights required')
    for i,v in enumerate(candidate['coefficients']):
        if sum(Fraction(w['numerator'],w['denominator'])*cells[w['cell_index']]['coefficients'][i]for w in rational)!=v:
            raise ValueError('whole-coefficient rational cell identity failed')
    if not shared_leaf_rank(candidate)<shared_leaf_rank(previous):raise ValueError('not a catalog gain')
    candidate.update(verification=vector,metrics=metrics(candidate),
        midpoint_cells=constructor['midpoint_cells'],midpoint_program_is_on_published_coordinates=True,
        construction_type='finite_solver_free_positive_midpoint81_program',
        source_polynomial_restriction_claimed=False,source_campaign=source.relative_to(ROOT).as_posix(),
        source_campaign_sha256=sha(source),uniform_linear_recurrence_proved=False,
        global_minimality_proved=False,cell_program_is_NOT_a_circuit_DAG_claim=True)
    candidate.pop('selected_complement_gauge_word',None);candidate.pop('cell_chart_is_before_complement',None)
    protected=[SHARED_MAXQ2_CATALOG,SHARED_MAXQ2_CATALOG.with_suffix('.txt'),
        SHARED_CATALOG.with_name('qubo_mod_n_eq_k.json'),SHARED_CATALOG.with_name('qubo_mod_n_eq_k.txt'),
        SHARED_CATALOG.with_name('qubo_mod_n_eq_k_maxQ2.json'),SHARED_CATALOG.with_name('qubo_mod_n_eq_k_valuation_recipes.json')]
    hashes={p.name:sha(p)for p in protected};oldhash=sha(SHARED_CATALOG)
    backup=output.parent/'catalog_before_midpoint_program';backup.mkdir(parents=True,exist_ok=True)
    for p in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):
        target=backup/p.name
        if target.exists():raise ValueError('immutable catalog backup exists')
        shutil.copy2(p,target)
    shared['entries']=[candidate if e['modulus']==81 else e for e in shared['entries']]
    shared.setdefault('subsequent_verified_promotions',[]).append(dict(modulus=81,
        construction='exact_positive_odd_midpoint_program',source_sha256=sha(source),
        old_metrics=metrics(previous),new_metrics=metrics(candidate),
        old_zero_words=len(previous['verification']['all_zero_words']),new_zero_words=len(vector['all_zero_words'])))
    atomic_json(SHARED_CATALOG,shared);write_shared_summary(shared)
    if hashes!={p.name:sha(p)for p in protected}:raise ValueError('protected catalog changed')
    atomic_json(output,dict(status='exact_midpoint81_program_and_smaller_coupling_graph_published',
        old_metrics=metrics(previous),new_metrics=metrics(candidate),variables=9,
        old_zero_words=len(previous['verification']['all_zero_words']),new_zero_words=len(vector['all_zero_words']),
        unit_pairs=vector['unit_pairs'],independent_scalar=scalar,independent_vector=vector,
        exact_positive_cell_coefficient_identity=True,solver_free_finite_constructor_matches=True,
        source_campaign_sha256=sha(source),old_shared_sha256=oldhash,new_shared_sha256=sha(SHARED_CATALOG),
        protected_catalog_hashes_unchanged=hashes,allwidth_compiler_proved=False))
    print('PUBLISHED',metrics(previous),'->',metrics(candidate),'zeroes',len(vector['all_zero_words']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source.resolve(),a.output.resolve())
