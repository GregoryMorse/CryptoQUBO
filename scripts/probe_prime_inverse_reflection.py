"""Enumerate all bounded maximal reflection sections of current unit leaves."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.prime_inverse_reflection import compile_reflection_section, maximal_masks, prime_required, reflection_geometry
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(path):
    if path.exists():raise ValueError('fresh reflection census required')
    raw=SHARED_CATALOG.read_bytes();source=json.loads(raw);report=[];winning={};targets={}
    for leaf in source['entries']:
        targets[leaf['modulus']]=leaf
    for leaf in (*source['entries'],*source.get('coefficient_frontier_variants',())):
        p,n=leaf['modulus'],leaf['variables']
        if not 3<=p<=67 or n>18:continue
        try:prime_required(p)
        except ValueError:continue
        parent=verify_shared_leaf(leaf);zeros=parent['all_zero_words']
        compare=targets[p];incumbent=shared_leaf_rank(compare)
        seen=set();rows=[];skipped=[];gains=[];rank_by_cap=Counter()
        for c in range(1,p):
            groups,changed=reflection_geometry(leaf,zeros,c)
            try:masks=maximal_masks(zeros,list(groups.values()),n)
            except OverflowError:skipped.append(c);continue
            for mask,bits in masks:
                if (c,mask,bits) in seen:continue
                seen.add((c,mask,bits));pinned=mask.bit_count()
                active=len(groups)<p-1
                width=n-pinned+(1+(changed&~mask).bit_count() if active else 0)
                rows.append((width,c,mask,bits))
                rank_by_cap[width]+=1
                if width>incumbent[0]:continue
                child=compile_reflection_section(leaf,zeros,c,mask,bits)
                if child['variables']!=width:raise ValueError('reflection width accounting differs')
                if shared_leaf_rank(child)>=incumbent:continue
                child['verification'],child['independent_scalar_audit']=audit(child)
                if p not in winning or shared_leaf_rank(child)<shared_leaf_rank(winning[p]):winning[p]=child
                gains.append(dict(width=width,parameter=c,pin_mask=mask,pin_bits=bits,metrics=metrics(child)))
        best=min(rows) if rows else None
        report.append(dict(modulus=p,source_variables=n,source_sha256=inverse_leaf_fingerprint(leaf),
            incumbent_variables=incumbent[0],reflection_parameters_complete=p-1-len(skipped),unsearched_parameters=skipped,
            maximal_pin_patterns=len(seen),best_routed_width=None if best is None else best[0],
            best_reflection=None if best is None else list(best[1:]),width_histogram=dict(rank_by_cap),gains=gains))
        print('REFLECTION',p,n,len(seen),None if best is None else best[0],len(gains),flush=True)
    candidates=[]
    for p,leaf in sorted(winning.items()):
        name=f'verified_reflection_m{p}.json';atomic_json(path.with_name(name),leaf)
        candidates.append(dict(modulus=p,path=name,metrics=metrics(leaf)))
    if raw!=SHARED_CATALOG.read_bytes():raise ValueError('source catalog changed during census')
    atomic_json(path,dict(status='finite_reflection_census',source_sha256=hashlib.sha256(raw).hexdigest(),
                          records=report,verified_candidates=candidates,global_lower_bound=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
