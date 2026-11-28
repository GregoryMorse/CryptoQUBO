"""Read-only bridge from legacy unit leaves to verified shared experiments.

These are research parents, not new catalog discoveries. Literal disjoint
parents and any verified forced-alias quotient are retained with provenance.
No legacy data is modified; hidden-auxiliary sources are forbidden.
"""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from sat_qubo.shared_inverse_leaf import (
    quotient_candidate,verify_shared_leaf,metrics,inverse_leaf_fingerprint)
from scripts.polish_streaming_fixed_leaf import atomic_json


def literal_parent(modulus,entry):
    if entry[7]:raise ValueError('zero-hidden-auxiliary legacy source required')
    L=list(entry[2]);R=list(entry[3]);n=len(L)+len(R)
    leaf=dict(modulus=modulus,target=1,variables=n,auxiliary_bits=0,
        left_offset=0,left_weights=[int(w)%modulus for w in L]+[0]*len(R),
        right_offset=0,right_weights=[0]*len(L)+[int(w)%modulus for w in R],
        coefficients=list(map(int,entry[6])),source_variables=n,
        published_disjoint_compatibility_source=True,
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type='literal_read_only_legacy_disjoint_parent_for_coordinate_research',
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf


def run(output,moduli):
    if output.exists():raise ValueError('fresh immutable legacy parent report required')
    cache=load_modular_cache();records=[];seen=set();skipped=[]
    for modulus in moduli:
        key=(modulus,1,False)
        if key not in cache:skipped.append(dict(modulus=modulus,reason='not_in_legacy_catalog'));continue
        entry=cache[key]
        if entry[7]:skipped.append(dict(modulus=modulus,reason='source_has_hidden_auxiliaries'));continue
        parent=literal_parent(modulus,entry)
        choices=[parent]
        folded=quotient_candidate(modulus,entry)
        if not folded['auxiliary_bits']and folded['variables']<parent['variables']:
            try:folded['verification']=verify_shared_leaf(folded)
            except ValueError:pass
            else:
                folded['metrics']=metrics(folded);choices.append(folded)
        for point in choices:
            identity=inverse_leaf_fingerprint(point)
            if identity in seen:continue
            seen.add(identity)
            point['legacy_source_catalog_sha256']=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest()
            records.append(dict(modulus=modulus,candidate=point,source_variables=parent['variables']))
            print(modulus,point['variables'],point['metrics']['maxQ'],flush=True)
    report=dict(status='verified_legacy_inverse_parent_seed_report_complete',records=records,skipped=skipped,
        source_legacy_sha256=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest(),
        parents_are_NOT_new_catalog_entries=True,public_catalog_mutated=False)
    atomic_json(output,report);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--moduli',type=int,nargs='+',required=True)
    a=p.parse_args();run(a.output,a.moduli)
