"""Retain the original legacy gauge as an explicit low-Q shared option.

The alias quotient can choose a worse raw-Q complement gauge. It must not
erase the original disjoint certificate's smaller coefficient option.
"""
from pathlib import Path
import copy
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.admit_real_coordinate_gains import audit,frontier,PROTECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.promote_round244_1024 import shared_summary
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,metrics,inverse_leaf_fingerprint,compile_shared_inverse_leaf

EXPECTED='b933c761f774f6fcd2cbde69b75bec6d61946ecb7825bc0675abf36c570c4e22'


def disjoint_point(modulus,entry):
    if entry[7]:raise ValueError('zero-auxiliary legacy source required')
    L,R=map(list,(entry[2],entry[3]));n=len(L)+len(R)
    return dict(modulus=modulus,target=1,variables=n,auxiliary_bits=0,
        left_offset=0,left_weights=L+[0]*len(R),right_offset=0,right_weights=[0]*len(L)+R,
        coefficients=list(entry[6]),source_variables=n,interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=True,source_campaign=DEFAULT_MODULAR_CACHE.relative_to(ROOT).as_posix(),
        source_campaign_sha256=sha(DEFAULT_MODULAR_CACHE),construction_type='unchanged legacy disjoint polynomial and gauge',
        source_polynomial_restriction_claimed=False,global_minimality_proved=False,
        global_coefficient_minimality_proved=False,uniform_linear_recurrence_proved=False)


def run():
    directory=ROOT/'research_results/compact_campaign_20261001/round2442'
    output=directory/'publication.json'
    if output.exists() or sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('fresh pinned post-admission epoch required')
    payload=json.loads(SHARED_CATALOG.read_bytes());prior=copy.deepcopy(payload)
    protected={name:sha(SHARED_CATALOG.with_name(name))for name in PROTECTED}
    point=disjoint_point(59,load_modular_cache()[59,1,False])
    point['verification'],point['independent_scalar_audit']=audit(point);point['metrics']=metrics(point)
    if(point['variables'],metrics(point)['maxQ'])!=(18,98):raise ValueError('explicit original18/Q98 option required')
    primary=next(p for p in payload['entries']if p['modulus']==59)
    old=[p for p in payload.get('coefficient_frontier_variants',[])if p['modulus']==59]
    options=frontier([primary,*old,point]);keep=[p for p in payload.get('coefficient_frontier_variants',[])if p['modulus']!=59]
    for p in options:
        if inverse_leaf_fingerprint(p)==inverse_leaf_fingerprint(primary):continue
        p=copy.deepcopy(p);p.update(coefficient_frontier_variant=True,selected_by_explicit_coefficient_cap_only=True);keep.append(p)
    payload['coefficient_frontier_variants']=keep
    if payload['entries']!=prior['entries']:raise ValueError('low-Q preservation changed a default')
    staged=directory/'staged'/SHARED_CATALOG.name;staged.parent.mkdir(parents=True,exist_ok=False)
    atomic_json(staged,payload);atomic_text(staged.with_suffix('.txt'),shared_summary(payload))
    default=compile_shared_inverse_leaf(59,path=staged);capped=compile_shared_inverse_leaf(59,path=staged,coefficient_cap=98)
    if inverse_leaf_fingerprint(default)!=inverse_leaf_fingerprint(primary) or inverse_leaf_fingerprint(capped)!=inverse_leaf_fingerprint(point):
        raise ValueError('default/low-Q API selection changed')
    for suffix in('.json','.txt'):
        import shutil
        shutil.copy2(SHARED_CATALOG.with_suffix(suffix),directory/('catalog_before'+suffix))
        target=SHARED_CATALOG.with_suffix(suffix);temporary=target.with_suffix(suffix+'.lowQ.tmp')
        shutil.copyfile(staged.with_suffix(suffix),temporary);temporary.replace(target)
    if protected!={name:sha(SHARED_CATALOG.with_name(name))for name in PROTECTED}:raise ValueError('protected catalog changed')
    atomic_json(output,dict(status='independent_original_lowQ_option_preserved',old_JSON_sha256=EXPECTED,
        JSON_sha256=sha(SHARED_CATALOG),TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        unchanged_primary59_fingerprint=inverse_leaf_fingerprint(primary),legacy_option_fingerprint=inverse_leaf_fingerprint(point),
        legacy_option_metrics=metrics(point),full_native_assignments=1 << point['variables'],
        full_scalar_assignments=point['independent_scalar_audit']['assignments'],protected_catalog_hashes_unchanged=protected))
    print('LEGACY_Q98_OPTION_PRESERVED',sha(SHARED_CATALOG),flush=True)


if __name__=='__main__':run()
