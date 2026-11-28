"""Independently publish reviewed primary, explicit-cap and maxQ2 gains.

Legacy disjoint catalogs and valuation recipes are read-only. All selected
new points get fresh scalar+vector full-cube audits. Constructive quotient
lineage is replayed from the exact source parent before publication.
"""
from pathlib import Path
import argparse,copy,json,shutil,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,metrics,shared_leaf_rank,
    inverse_leaf_fingerprint,compile_shared_inverse_leaf)
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.compile_affine_source_quotients import compile_quotient
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def profile_summary(payload):
    lines=['# Verified shared-decoder maxQ2 profile. NOT disjoint radices; adapter costs excluded.']
    for leaf in payload['entries']:
        m=metrics(leaf)
        lines.append(f"n={leaf['modulus']} k=1 shared_vars={leaf['variables']} aux=0 maxQ={m['maxQ']} "
            f"maxh={m['maxh']:g} maxJ={m['maxJ']:g} nnz={m['nnz']} edges={m['quadratic_terms']} "
            f"degree={m['max_degree']} Loffset={leaf['left_offset']} L={tuple(leaf['left_weights'])} "
            f"Roffset={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    return '\n'.join(lines)+'\n'


def run(census,proposals,reports,output):
    census,proposals,output=(p.resolve()for p in(census,proposals,output))
    reports=[p.resolve()for p in reports]
    if output.exists():raise ValueError('fresh immutable affine-quotient publication receipt required')
    oldsha=sha(SHARED_CATALOG);oldq2sha=sha(SHARED_MAXQ2_CATALOG)
    shared=json.loads(SHARED_CATALOG.read_bytes());profile=json.loads(SHARED_MAXQ2_CATALOG.read_bytes())
    source=json.loads(census.read_bytes());grammar=json.loads(proposals.read_bytes())
    if source['source_catalog_sha256']!=oldsha or grammar['source_catalog_sha256']!=oldsha:
        raise ValueError('source catalog changed before reviewed publication')
    before={e['modulus']:e for e in shared['entries']};before2={e['modulus']:e for e in profile['entries']}
    old_variants=shared.get('coefficient_frontier_variants',[])
    pools={m:[e]for m,e in before.items()}
    for leaf in [*old_variants,*profile['entries']]:pools[leaf['modulus']].append(leaf)
    parents={inverse_leaf_fingerprint(r['source_parent']):r['source_parent']for r in source['records']}
    parents.update({inverse_leaf_fingerprint(p):p for p in grammar.get('verified_candidate_parent_portfolio',[])})
    candidates={};sources={}
    for path in reports:
        report=json.loads(path.read_bytes())
        if not report['status'].startswith('finite_'):raise ValueError('terminal candidate report required')
        for record in report['records']:
            if record['candidate']is None:continue
            p=copy.deepcopy(record['candidate']);p['metrics']=metrics(p)
            if p['auxiliary_bits']or p['modulus']not in pools:raise ValueError('unexpected new modulus or hidden auxiliary')
            identity=inverse_leaf_fingerprint(p);pools[p['modulus']].append(p)
            candidates[identity]=p;sources[identity]=(path,record)
    winners={m:min(pool,key=shared_leaf_rank)for m,pool in pools.items()}
    cap2={m:min((e for e in pool if metrics(e)['maxQ']<=2),key=shared_leaf_rank)
        for m,pool in pools.items()if any(metrics(e)['maxQ']<=2 for e in pool)}
    variants={}
    for m,pool in pools.items():
        for cap in sorted({metrics(e)['maxQ']for e in pool}):
            winner=min((e for e in pool if metrics(e)['maxQ']<=cap),key=shared_leaf_rank)
            identity=inverse_leaf_fingerprint(winner)
            if identity==inverse_leaf_fingerprint(winners[m])or(m in cap2 and identity==inverse_leaf_fingerprint(cap2[m])):continue
            variants[identity]=winner
    expected={13:(6,2),17:(8,2),19:(9,3),23:(9,6),243:(13,7)}
    changed={m for m in winners if inverse_leaf_fingerprint(winners[m])!=inverse_leaf_fingerprint(before[m])}
    if changed!=set(expected):raise ValueError('reviewed primary gain set changed')
    for m,wanted in expected.items():
        if(winners[m]['variables'],metrics(winners[m])['maxQ'])!=wanted:raise ValueError('reviewed primary result changed')
    expected2={13:(6,2),17:(8,2),23:(12,2)}
    changed2={m for m in cap2 if m not in before2 or inverse_leaf_fingerprint(cap2[m])!=inverse_leaf_fingerprint(before2[m])}
    if changed2!=set(expected2)or set(cap2)!=set(before2):raise ValueError('reviewed Q2 gain set changed')
    for m,wanted in expected2.items():
        if(cap2[m]['variables'],metrics(cap2[m])['maxQ'])!=wanted:raise ValueError('reviewed Q2 result changed')
    proofs={};verified={}
    selected=[*winners.values(),*cap2.values(),*variants.values()]
    for point in selected:
        identity=inverse_leaf_fingerprint(point)
        if identity in verified:continue
        leaf=copy.deepcopy(point)
        if identity in candidates:
            scalar,vector=independent_check(leaf);path,record=sources[identity]
            parent_identity=leaf['source_coordinate_proposal']['source_fingerprint']
            if parent_identity not in parents:raise ValueError('new point parent missing from verified source portfolio')
            parent=parents[parent_identity]
            raw=record.get('raw_constructor')
            if raw is not None:
                retained=raw['source_coordinate_proposal']['retained_source_coordinates']
                rebuilt=compile_quotient(parent,retained)
                if rebuilt is None or inverse_leaf_fingerprint(rebuilt[1])!=inverse_leaf_fingerprint(raw):
                    raise ValueError('solver-free quotient lineage did not replay')
                independent_check(rebuilt[1])
                leaf['integer_affine_source_parent']=copy.deepcopy(parent)
                leaf['integer_affine_constructor_certificate']=copy.deepcopy(raw['affine_elimination_proof'])
            leaf.update(verification=vector,metrics=metrics(leaf),independent_scalar_audit=scalar,
                source_campaign=path.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(path),
                independent_replay_receipt=output.relative_to(ROOT).as_posix(),
                coordinate_projection_is_NOT_a_quadratic_energy_restriction=True,
                source_polynomial_restriction_claimed=False,global_minimality_proved=False,
                uniform_linear_recurrence_proved=False)
            for field,new in(('mapped_source_zero_words','source_mapped_zero_words_before_final_complement'),
                ('coordinate_canonicalization','source_coordinate_canonicalization_before_final_complement')):
                if field in leaf:leaf[new]=leaf.pop(field)
            proofs[identity]=dict(modulus=leaf['modulus'],variables=leaf['variables'],metrics=metrics(leaf),
                scalar=scalar,vector=vector,integer_affine_constructor_replayed=raw is not None)
        verified[identity]=leaf
    def prepared(point,variant=False):
        leaf=copy.deepcopy(verified[inverse_leaf_fingerprint(point)])
        for field in('coefficient_frontier_variant','selected_by_explicit_coefficient_cap_only'):leaf.pop(field,None)
        if variant:leaf.update(coefficient_frontier_variant=True,selected_by_explicit_coefficient_cap_only=True)
        return leaf
    protected=[SHARED_CATALOG.with_name(n)for n in('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt',
        'qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt')]
    protected_hashes={p.name:sha(p)for p in protected};controllers=copy.deepcopy(shared.get('binary_controller_variants',[]))
    backup=output.parent/'catalog_before_affine_quotient_frontiers';backup.mkdir(parents=True,exist_ok=False)
    for path in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt'),SHARED_MAXQ2_CATALOG,SHARED_MAXQ2_CATALOG.with_suffix('.txt')):
        shutil.copy2(path,backup/path.name)
    if sha(SHARED_CATALOG)!=oldsha or sha(SHARED_MAXQ2_CATALOG)!=oldq2sha:raise ValueError('concurrent source mutation')
    shared['entries']=[prepared(winners[m])for m in sorted(winners)]
    shared['coefficient_frontier_variants']=sorted((prepared(p,True)for p in variants.values()),
        key=lambda p:(p['modulus'],shared_leaf_rank(p)))
    profile['entries']=[prepared(cap2[m])for m in sorted(cap2)]
    history=dict(construction='integer_affine_elimination_and_Boolean_affine_coordinate_dictionaries',
        primary_changed=sorted(changed),maxQ2_changed=sorted(changed2),receipt=output.relative_to(ROOT).as_posix(),
        uniform_linear_recurrence_proved=False)
    shared.setdefault('subsequent_verified_promotions',[]).append(history)
    profile.setdefault('subsequent_verified_promotions',[]).append(history)
    atomic_json(SHARED_CATALOG,shared);write_shared_summary(shared);atomic_json(SHARED_MAXQ2_CATALOG,profile)
    target=SHARED_MAXQ2_CATALOG.with_suffix('.txt');temporary=target.with_suffix('.txt.tmp')
    with temporary.open('w',encoding='utf-8',newline='\n')as f:f.write(profile_summary(profile))
    temporary.replace(target)
    checks=[]
    for m,cap,wanted in[(13,None,(6,2)),(13,2,(6,2)),(17,None,(8,2)),(17,2,(8,2)),
        (19,None,(9,3)),(19,2,(10,2)),(23,None,(9,6)),(23,4,(10,4)),(23,3,(11,3)),(23,2,(12,2)),
        (243,None,(13,7)),(243,6,(14,3)),(729,None,(21,8)),(729,5,(22,5))]:
        leaf=compile_shared_inverse_leaf(m,coefficient_cap=cap);actual=(leaf['variables'],metrics(leaf)['maxQ'])
        if actual!=wanted:raise ValueError('published coefficient frontier API changed unexpectedly')
        checks.append(dict(modulus=m,cap=cap,variables=actual[0],maxQ=actual[1]))
    if shared.get('binary_controller_variants',[])!=controllers or protected_hashes!={p.name:sha(p)for p in protected}:
        raise ValueError('unrelated controllers or protected catalogs changed')
    atomic_json(output,dict(status='five_primary_and_three_maxQ2_frontier_improvements_published',
        primary_changes=[dict(modulus=m,old_rank=shared_leaf_rank(before[m]),new_rank=shared_leaf_rank(winners[m]))for m in sorted(changed)],
        maxQ2_changes=[dict(modulus=m,old_rank=shared_leaf_rank(before2[m]),new_rank=shared_leaf_rank(cap2[m]))for m in sorted(changed2)],
        API_checks=checks,independent_positive_proofs=proofs,old_shared_sha256=oldsha,new_shared_sha256=sha(SHARED_CATALOG),
        old_shared_maxQ2_sha256=oldq2sha,new_shared_maxQ2_sha256=sha(SHARED_MAXQ2_CATALOG),
        protected_catalog_hashes_unchanged=protected_hashes,uniform_linear_recurrence_proved=False))
    print('PUBLISHED primary',expected,'maxQ2',expected2,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('census','proposals','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--reports',type=Path,nargs='+',required=True)
    a=p.parse_args();run(a.census,a.proposals,a.reports,a.output)
