#!/usr/bin/env python3
"""Refresh selected tree incumbents from the current independently audited cache.

This never invents root ancestry or upgrades a partial tree to complete.
Selected widths are capped and audited by streaming integer separation.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from scripts.promote_streaming_leaf import verified_streaming_entry
from scripts.construct_minimum_modular_feasibility_tree import node_from_certificate
from scripts.generate_modular_feasibility_tree import normalize_tree,atomic_text,summary


def checkpoint_audit(data,record,cache_sha256):
    for key in('status','mode','modulus','target','auxiliary_bits'):
        if data.get(key)!=record[key]:raise ValueError('saved audit belongs to a different problem')
    if(data.get('source_cache_sha256')!=cache_sha256 or not data.get('exact_full_new_cube_audited')
       or any(tuple(data.get(k,()))!=tuple(record[k])for k in('left_basis','right_basis','coefficients'))):
        raise ValueError('saved audit is not bound to the exact current catalog entry')
    audit=data['verification'];p=record['modulus']
    phi=sum(math.gcd(a,p)==1 for a in range(1,p))
    if(audit.get('status')!='verified'or audit.get('minimum_energy')!=0
       or audit.get('minimum_invalid_energy',0)<1 or audit.get('covered_semantics')!=phi
       or audit.get('missing_semantics')!=0 or data.get('expected_raw_zero_words')!=audit.get('all_zero_words')
       or not audit.get('all_zero_words')):
        raise ValueError('saved exact audit is incomplete or inconsistent')
    return audit


def refresh(source_path,output,moduli,cache=DEFAULT_MODULAR_CACHE,*,leaf_output_directory=None,resume_leaf_directory=None):
    source=json.loads(source_path.read_text(encoding='utf-8'));entries=load_modular_cache(cache)
    nodes=list(source['nodes']);audits={};resumed={};cache_sha=hashlib.sha256(cache.read_bytes()).hexdigest()
    for p in moduli:
        entry=entries[p,1,False]
        if entry[7] or len(entry[2])+len(entry[3])>20:
            raise ValueError('explicit zero-auxiliary twenty-variable streamed refresh budget required')
        record=dict(status='sat',mode='product',modulus=p,target=1,auxiliary_bits=0,
                    left_basis=entry[2],right_basis=entry[3],coefficients=entry[6])
        saved=resume_leaf_directory/f'mod{p}_k1.json'if resume_leaf_directory is not None else None
        if saved is not None and saved.exists():
            audit=checkpoint_audit(json.loads(saved.read_text()),record,cache_sha)
            resumed[str(p)]=dict(path=saved.as_posix(),sha256=hashlib.sha256(saved.read_bytes()).hexdigest())
        else:_,_,audit=verified_streaming_entry(record)
        if leaf_output_directory is not None:
            exported=dict(record,verification=audit,exact_full_new_cube_audited=True,
                          variables=len(entry[2])+len(entry[3]),
                          expected_raw_zero_words=audit['all_zero_words'],
                          source_cache_sha256=cache_sha,
                          resumed_from=resumed.get(str(p)))
            atomic_text(leaf_output_directory/f'mod{p}_k1.json',json.dumps(exported,indent=2)+'\n')
        node=node_from_certificate(record,{})
        node.update(parent=None,depth=0,provenance='verified-known-catalog-supplement',
                    method='independent-streamed-current-catalog-refresh',
                    verification=audit,uniform_width_recurrence_proved=False)
        nodes.append(node);audits[str(p)]={key:value for key,value in audit.items()
                                       if key not in ('all_zero_words','witnesses')}
    source['nodes']=nodes
    source['scope']['current_catalog_refresh']=dict(moduli=list(moduli),
        source_sha256=hashlib.sha256(cache.read_bytes()).hexdigest(),
        resumed_exact_source_bound_audit_checkpoints=resumed,
        independent_integer_streamed_audits=audits,
        root_ancestry_invented=False,chart_population_completeness_proved=False)
    payload=normalize_tree(source,str(source_path))
    atomic_text(output,json.dumps(payload,indent=2)+'\n')
    atomic_text(output.with_suffix('.txt'),summary(payload))
    return dict(nodes=payload['node_count'],status=payload['status'],
                selected_moduli=list(moduli),all_root_linked=payload['scope']['all_nodes_linked_to_root'])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('--output',type=Path,default=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_feasibility_tree.json')
    parser.add_argument('--moduli',type=int,nargs='+',required=True)
    parser.add_argument('--cache',type=Path,default=DEFAULT_MODULAR_CACHE)
    parser.add_argument('--export-leaves',type=Path,help='optionally export the exact audited flat source certificates for subsequent probes')
    parser.add_argument('--resume-leaves',type=Path,help='reuse only exact source-bound completed audit exports;never infer live status from these files')
    args=parser.parse_args();print(json.dumps(refresh(args.source,args.output,args.moduli,args.cache,
        leaf_output_directory=args.export_leaves,resume_leaf_directory=args.resume_leaves),indent=2))
