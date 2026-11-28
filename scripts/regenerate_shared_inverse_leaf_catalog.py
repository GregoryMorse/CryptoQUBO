#!/usr/bin/env python3
"""Publish only independently reverified smaller shared-decoder leaf cores.

Only the NEW overlapping-decoder catalog is written. Source radix and
strict-maxQ2 catalogs are read-only. No general asymptotic claim is made.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,SHARED_CATALOG,shared_leaf_rank
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE
from scripts.polish_streaming_fixed_leaf import atomic_json


def regenerate(census,output):
    source=json.loads(Path(census).read_text(encoding='utf-8'));selected=[]
    if source['format']!='cryptoqubo.shared-inverse-leaf-census.v1':raise ValueError('expected independently audited census')
    # A census is not necessarily the newest or complete population. Never
    # replace a better subsequently verified technology/chart point with an
    # older quotient merely because the generator was rerun.
    previous=json.loads(output.read_text(encoding='utf-8')) if output.exists() else None
    if previous is not None and previous.get('format')!='cryptoqubo.shared-inverse-leaf-catalog.v1':
        raise ValueError('refusing to overwrite a different existing artifact')
    previous_hash=hashlib.sha256(output.read_bytes()).hexdigest() if previous is not None else None
    rank=shared_leaf_rank
    best={}
    existing_moduli={e['modulus']for e in previous['entries']}if previous else set()
    for candidate in [*(previous['entries'] if previous else []),*source['entries']]:
        if (candidate['verification']['status']!='verified' or candidate['auxiliary_bits']
                or not 0<=candidate['variables']<=candidate['source_variables']
                or(candidate['variables']==candidate['source_variables']and
                   candidate['modulus']not in existing_moduli and not candidate.get('published_disjoint_compatibility_source'))):continue
        modulus=candidate['modulus']
        if modulus not in best or rank(candidate)<rank(best[modulus]):best[modulus]=candidate
    for candidate in best.values():
        leaf=dict(candidate);leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
        selected.append(leaf)
    selected.sort(key=lambda leaf:leaf['modulus'])
    payload=dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',entries=selected,
        description='Unit inverse leaf cores with two overlapping affine residue decoders. NOT disjoint L/R radix entries; not complete factorization counts.',
        finite_catalog_only=True,uniform_linear_recurrence_proved=False,global_minimality_proved=False,
        binary_modulo_adapter_cost_included=False,annealer_embedding_measured=False,
        source_census_sha256=hashlib.sha256(Path(census).read_bytes()).hexdigest(),
        source_radix_catalog_sha256=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest())
    if previous is not None:
        payload['previous_published_catalog_sha256']=previous_hash
        payload['better_existing_certificates_preserved_and_independently_reverified']=True
        if previous.get('subsequent_verified_promotions'):
            payload['subsequent_verified_promotions']=previous['subsequent_verified_promotions']
        if previous.get('binary_controller_variants'):
            payload['binary_controller_variants']=[]
            for entry in previous['binary_controller_variants']:
                variant=dict(entry);variant['verification']=verify_shared_leaf(variant)
                variant['metrics']=metrics(variant)
                payload['binary_controller_variants'].append(variant)
        if previous.get('coefficient_frontier_variants'):
            payload['coefficient_frontier_variants']=[]
            for entry in previous['coefficient_frontier_variants']:
                variant=dict(entry);variant['verification']=verify_shared_leaf(variant)
                variant['metrics']=metrics(variant)
                payload['coefficient_frontier_variants'].append(variant)
    atomic_json(output,payload)
    lines=['# Verified shared-decoder inverse leaf cores (generated; do not edit)',
        '# NOT the legacy disjoint L/R radix interface. Both linear decoders may use the SAME physical bit.',
        '# Counts exclude binary modulo adapters, factor-range constraints and minor embeddings.',
        '# No uniform linear compiler or global minimum is claimed. unit k can scale the right decoder without changing Q.',
        '# Fields: n k source_vars physical_vars aux maxQ maxh maxJ nnz edges max_degree shared_ports; two offsets and decoder weights.']
    for leaf in selected:
        m=leaf['metrics'];lines.append(
            f"n={leaf['modulus']} k=1 source_vars={leaf['source_variables']} physical_vars={leaf['variables']} aux=0 "
            f"maxQ={m['maxQ']} maxh={m['maxh']:g} maxJ={m['maxJ']:g} nnz={m['nnz']} edges={m['quadratic_terms']} "
            f"max_degree={m['max_degree']} shared_ports={m['shared_decoder_ports']} "
            f"Loffset={leaf['left_offset']} L={tuple(leaf['left_weights'])} "
            f"Roffset={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    for leaf in payload.get('binary_controller_variants',[]):
        m=leaf['metrics'];lines.append(
            f"variant=binary-controller n={leaf['modulus']} k=1 physical_vars={leaf['variables']} aux=0 "
            f"maxQ={m['maxQ']} maxh={m['maxh']:g} maxJ={m['maxJ']:g} nnz={m['nnz']} "
            f"edges={m['quadratic_terms']} max_degree={m['max_degree']} "
            f"Loffset={leaf['left_offset']} L={tuple(leaf['left_weights'])} "
            f"Roffset={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    for leaf in payload.get('coefficient_frontier_variants',[]):
        m=leaf['metrics'];lines.append(
            f"variant=coefficient-frontier n={leaf['modulus']} k=1 physical_vars={leaf['variables']} aux=0 "
            f"maxQ={m['maxQ']} maxh={m['maxh']:g} maxJ={m['maxJ']:g} nnz={m['nnz']} "
            f"edges={m['quadratic_terms']} max_degree={m['max_degree']} "
            f"Loffset={leaf['left_offset']} L={tuple(leaf['left_weights'])} "
            f"Roffset={leaf['right_offset']} R={tuple(leaf['right_weights'])}")
    summary=output.with_suffix('.txt');temporary=summary.with_suffix('.txt.tmp')
    with temporary.open('w',encoding='utf-8',newline='\n') as stream:stream.write('\n'.join(lines)+'\n')
    temporary.replace(summary)
    print({'verified_entries':len(selected),'legacy_catalog_mutated':False,'output':str(output)},flush=True)
    return payload


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--census',type=Path,required=True)
    p.add_argument('--output',type=Path,default=SHARED_CATALOG)
    a=p.parse_args();regenerate(a.census,a.output)
